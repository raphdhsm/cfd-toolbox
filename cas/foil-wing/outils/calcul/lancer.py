#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Etape 3 : lance une polaire OpenFOAM 13 (ou 14) sur le maillage SALOME.

    python3 outils/calcul/lancer.py --incidences 0 2 4 6 --coeurs 6

- une seule copie du maillage, un dossier par incidence (calculs/<config>/calcul/a+2.00,
  ou a+2.00_V5 si la vitesse n'est pas celle du tableur) ;
- l'incidence se regle en tournant l'eau, pas le foil : pas besoin de remailler ;
- chaque incidence repart du champ de la plus proche deja calculee ;
- le calcul s'arrete seul quand portance et trainee sont stables ;
- interrompu (veille, coupure, Ctrl+C), relancer la meme commande : ce qui est deja
  calcule sur ce maillage est garde, et l'incidence en cours reprend ou elle en etait ;
- les efforts de chaque piece vont dans donnees/efforts_foil.csv.

Bibliotheque standard de Python uniquement.
"""
import argparse
import csv
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import time

RACINE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))        # dossier de l'etude
MODELE = os.path.join(RACINE, "modele")
PIECES = ("aile", "stab", "fuselage", "mat")
NU, RHO = 1.1e-6, 1000.0
# relaxation de la pression, de la vitesse et de la turbulence : le champ potentiel de depart
# est brutal pres des parois, on avance donc doucement pendant les premieres iterations
DOUX, NORMAL, N_DOUX = (0.3, 0.6, 0.5), (0.7, 0.8, 0.7), 60


def environnement():
    """Renvoie l'environnement OpenFOAM (celui du terminal, sinon /opt/openfoam13 ou 14)."""
    if shutil.which("foamRun"):
        return dict(os.environ)
    for rc in (os.environ.get("FOIL_OPENFOAM", ""), "/opt/openfoam13/etc/bashrc", "/opt/openfoam14/etc/bashrc"):
        if rc and os.path.exists(rc):
            s = subprocess.run(["bash", "-c", "source %s >/dev/null 2>&1; env -0" % rc], stdout=subprocess.PIPE).stdout
            env = dict(l.split("=", 1) for l in s.decode("utf-8", "ignore").split("\0") if "=" in l)
            if shutil.which("foamRun", path=env.get("PATH")):
                return env
    sys.exit("foamRun introuvable : charger OpenFOAM (source /opt/openfoam13/etc/bashrc) puis relancer.")


def commande(cas, *mots, journal=None, env=None):
    journal = journal or "log." + os.path.basename(mots[0])
    with open(os.path.join(cas, journal), "w") as f:
        r = subprocess.run(list(mots), cwd=cas, stdout=f, stderr=subprocess.STDOUT, env=env)
    if r.returncode:
        fin = "".join(open(os.path.join(cas, journal), errors="replace").readlines()[-25:])
        sys.exit("ERREUR dans %s (voir %s) :\n%s" % (mots[0], os.path.join(cas, journal), fin))


NOMBRE = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def lire_efforts(cas):
    """{piece: [(iteration, Fx, Fy, Fz, Mx, My, Mz, Fx_pression, Fx_frottement)]} pour le demi-foil"""
    d = {}
    for p in PIECES:
        base = os.path.join(cas, "postProcessing", "forces_" + p)
        lignes = {}
        if os.path.isdir(base):
            for t in sorted(os.listdir(base), key=lambda s: float(s)):
                f = os.path.join(base, t, "forces.dat")
                if os.path.exists(f):
                    for l in open(f):
                        if l.startswith("#"):
                            continue
                        v = [float(x) for x in NOMBRE.findall(l)]
                        if len(v) >= 13:
                            lignes[v[0]] = (v[0], v[1] + v[4], v[2] + v[5], v[3] + v[6], v[7] + v[10], v[8] + v[11], v[9] + v[12], v[1], v[4])
        d[p] = [lignes[k] for k in sorted(lignes)]
    return d


def repere_eau(ligne, a):
    """portance et trainee dans le repere de l'eau, moment de tangage ; foil complet (x2)"""
    c, s = math.cos(a), math.sin(a)
    fx, fz = 2 * ligne[1], 2 * ligne[3]
    return fz * c - fx * s, fx * c + fz * s, 2 * ligne[5]


def bilan(efforts, a, fenetre):
    """moyenne et dispersion sur les dernieres iterations"""
    r = {}
    n = min(len(v) for v in efforts.values())
    if n == 0:
        return None
    tot = []
    for i in range(max(0, n - fenetre), n):
        x = [repere_eau(efforts[p][i], a) for p in PIECES]
        tot.append([sum(q[j] for q in x) for j in range(3)])
    r["L"], r["D"], r["My"] = [statistics.fmean(c) for c in zip(*tot)]
    r["dL"] = max(t[0] for t in tot) - min(t[0] for t in tot)
    r["dD"] = max(t[1] for t in tot) - min(t[1] for t in tot)
    for p in PIECES:
        x = [repere_eau(l, a) for l in efforts[p][max(0, n - fenetre):n]]
        r["L_" + p], r["D_" + p], r["My_" + p] = [statistics.fmean(c) for c in zip(*x)]
    r["iterations"] = efforts[PIECES[0]][n - 1][0]
    r["points"] = n
    return r


def dernier_temps(cas):
    t = [d for d in os.listdir(cas) if re.fullmatch(r"\d+(\.\d+)?", d) and d != "0"]
    return max(t, key=float) if t else None


def nombre_mailles(maillage):
    """lu dans l'en-tete du fichier owner"""
    with open(os.path.join(maillage, "owner"), "rb") as f:
        m = re.search(rb"nCells:\s*(\d+)", f.read(3000))
    return int(m.group(1)) if m else None


def voisins(dossier, cas, alpha, suffixe):
    """calculs deja faits a la meme vitesse, du plus proche au plus lointain en incidence"""
    v = []
    for d in os.listdir(dossier) if os.path.isdir(dossier) else []:
        m = re.fullmatch(r"a([+-]\d+\.\d+)" + re.escape(suffixe), d)
        c = os.path.join(dossier, d)
        if m and c != cas and dernier_temps(c):
            v.append((abs(float(m.group(1)) - alpha), c))
    return [c for _, c in sorted(v)]


def reprendre(source, cas):
    """Initialise 0/ avec le champ interne d'un calcul voisin, en gardant les conditions aux limites du modele."""
    t = dernier_temps(source)
    n = nombre_mailles(os.path.join(cas, "constant", "polyMesh"))
    if not t or not n:
        return False
    for f in ("U", "p", "k", "omega", "nut"):               # un champ d'un ancien maillage ne convient pas
        src = os.path.join(source, t, f)
        if not os.path.exists(src):
            return False
        with open(src, "rb") as g:
            m = re.search(rb"internalField\s+nonuniform\s+List<\w+>\s*(\d+)", g.read(4000))
        if not m or int(m.group(1)) != n:
            return False
    for f in ("U", "p", "k", "omega", "nut"):
        brut = open(os.path.join(source, t, f), "rb").read()
        i, j = brut.find(b"internalField"), brut.rfind(b"\nboundaryField")
        mod = open(os.path.join(MODELE, "0", f), "rb").read()
        k = mod.find(b"internalField"); m = mod.find(b";", k) + 1
        tete = mod[:k].replace(b"format      ascii", b"format      binary")
        open(os.path.join(cas, "0", f), "wb").write(tete + brut[i:j] + b"\n" + mod[m:])
    return True


def relaxer(cas, valeurs):
    """change les facteurs de relaxation (p, U, k et omega) ; OpenFOAM relit fvSolution pendant le calcul"""
    p = os.path.join(cas, "system", "fvSolution")
    s = open(p).read()
    tete, bloc = s.split("relaxationFactors", 1)
    for nom, v in zip((r"p", r"U", r'"\(k\|omega\)"'), valeurs):
        bloc = re.sub(r"(?m)^(\s*%s\s+)[\d.]+;" % nom, r"\g<1>%g;" % v, bloc, count=1)
    open(p, "w").write(tete + "relaxationFactors" + bloc)


def adapter(cas, bassin):
    """aile seule : retire les pieces absentes des sorties ; bassin d'essais : fond et murs glissants"""
    f = os.path.join(cas, "system", "functions")
    s = open(f).read()
    for p in ("aile", "stab", "fuselage", "mat"):
        if p not in PIECES:
            s = re.sub(r"(?ms)^forces_%s\n\{.*?^\}\n" % p, "", s)
            s = re.sub(r"(?m)^\s+%s\s+\{ type patch;.*\n" % p, "", s)
    open(f, "w").write(s)
    for champ in ("U", "p", "k", "omega", "nut") if bassin else ():
        f = os.path.join(cas, "0", champ)
        s = open(f).read().replace("|lointain", "")
        i = s.index("boundaryField\n{") + len("boundaryField\n{")
        open(f, "w").write(s[:i] + "\n    lointain                    // fond et murs du bassin\n    {\n        type            slip;\n    }" + s[i:])


def preparer(cas, maillage, U, alpha, iterations, coeurs, bassin=False):
    if os.path.exists(cas):
        shutil.rmtree(cas)
    shutil.copytree(MODELE, cas)
    if len(PIECES) < 4 or bassin:
        adapter(cas, bassin)
    os.symlink(os.path.relpath(maillage, os.path.join(cas, "constant")), os.path.join(cas, "constant", "polyMesh"))
    a = math.radians(alpha)
    k = 1.5 * (0.005 * U) ** 2
    with open(os.path.join(cas, "system", "parametres"), "w") as f:
        f.write("// Écrit par calcul/lancer.py. SEUL fichier qui change d'un calcul à l'autre.\n"
                "Uinf            %g;\nincidence       %g;\nvecU            (%.8g 0 %.8g);\n"
                "kinf            %.6g;\nomegainf        %.6g;\nnuEau           %g;\nUmax            %g;\nnIterations     %d;\n"
                % (U, alpha, U * math.cos(a), U * math.sin(a), k, k / (3 * NU), NU, 3 * U, iterations))
    d = os.path.join(cas, "system", "decomposeParDict")
    s = open(d).read()
    open(d, "w").write(re.sub(r"numberOfSubdomains\s+\d+", "numberOfSubdomains  %d" % coeurs, s))


def stable(b, seuil):
    """portance et trainee bougent-elles de moins de "seuil" sur la fenetre de controle ?"""
    return float(b["dL"]) < seuil * max(abs(float(b["L"])), 50.0) and float(b["dD"]) < seuil * abs(float(b["D"]))


def deja_fait(cas, maillage, resultats, args, alpha, U):
    """calcul termine, sur ce maillage et avec le modele actuel, et present dans le tableau de resultats ?"""
    journal = os.path.join(cas, "log.foamRun")
    if not os.path.exists(journal) or not dernier_temps(cas) or any(d.startswith("processor") for d in os.listdir(cas)):
        return False
    sources = [os.path.join(maillage, "owner")] + [os.path.join(d, f) for d, _, ff in os.walk(MODELE) for f in ff]
    if os.path.getmtime(journal) < max(os.path.getmtime(f) for f in sources) or not os.path.exists(resultats):
        return False
    with open(resultats) as f:
        ligne = [l for l in csv.DictReader(f) if l["config"] == args.config and float(l["alpha"]) == alpha and float(l["vitesse"]) == U]
    # un calcul arrete avant d'etre stable est refait si on lui accorde plus d'iterations
    return bool(ligne) and (stable(ligne[0], args.seuil) or float(ligne[0]["iterations"]) >= args.iterations)


def interrompu(cas, maillage, coeurs):
    """le dossier contient-il un calcul arrete en route, sur le meme maillage et avec autant de coeurs ?"""
    p = [os.path.join(cas, d) for d in os.listdir(cas) if re.fullmatch(r"processor\d+", d)] if os.path.isdir(cas) else []
    temps = {dernier_temps(d) for d in p}
    if coeurs < 2 or len(p) != coeurs or len(temps) != 1 or None in temps:
        return False
    morceau = os.path.join(p[0], "constant", "polyMesh")
    return os.path.isdir(morceau) and os.path.getmtime(morceau) > os.path.getmtime(os.path.join(maillage, "owner"))


def calculer(cas, a, args, env, reprise=False, doux=False):
    """foamRun + surveillance des efforts ; arret propre quand ils sont stables"""
    para = args.coeurs > 1
    if doux:
        relaxer(cas, DOUX)
    if reprise:
        c = os.path.join(cas, "system", "controlDict")
        s = open(c).read()
        open(c, "w").write(re.sub(r"stopAt\s+writeNow", "stopAt          endTime", s))
    elif para:
        commande(cas, "decomposePar", "-force", env=env)
    mots = (["mpirun", "-np", str(args.coeurs)] + args.mpi.split() + ["foamRun", "-parallel"]) if para else ["foamRun"]
    t0 = time.time()
    with open(os.path.join(cas, "log.foamRun"), "w") as f:
        proc = subprocess.Popen(mots, cwd=cas, stdout=f, stderr=subprocess.STDOUT, env=env)
        demande = False
        dernier_affichage = 0
        while proc.poll() is None:
            time.sleep(2)
            e = lire_efforts(cas)
            if not all(e[p] for p in PIECES):
                continue
            b = bilan(e, a, args.fenetre // 5)
            if doux and b["iterations"] >= N_DOUX:
                relaxer(cas, NORMAL); doux = False
            if time.time() - dernier_affichage > 60:
                dernier_affichage = time.time()
                print("      iteration %4d : portance %7.1f N, traînée %6.2f N" % (b["iterations"], b["L"], b["D"])); sys.stdout.flush()
            fini = b["iterations"] >= args.mini and b["points"] >= args.fenetre // 5 and stable(b, args.seuil)
            if fini and not demande:
                c = os.path.join(cas, "system", "controlDict")
                s = open(c).read()
                open(c, "w").write(re.sub(r"stopAt\s+endTime", "stopAt          writeNow", s))
                demande = True
    if proc.returncode:
        fin = "".join(open(os.path.join(cas, "log.foamRun"), errors="replace").readlines()[-30:])
        sys.exit("ERREUR dans foamRun (%s) :\n%s" % (cas, fin))
    if para:
        commande(cas, "reconstructPar", "-latestTime", env=env)
        for d in os.listdir(cas):
            if d.startswith("processor"):
                shutil.rmtree(os.path.join(cas, d))
    return time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--incidences", type=float, nargs="+", default=[0, 2, 4, 6])
    ap.add_argument("--vitesse", type=float, default=None, help="m/s (defaut : celle du tableur FreeCAD)")
    ap.add_argument("--config", default="foil_moyen", help="configuration : sous-dossier de calculs/")
    ap.add_argument("--coeurs", type=int, default=6)
    ap.add_argument("--iterations", type=int, default=800, help="maximum par incidence (arrondi a la centaine)")
    ap.add_argument("--mini", type=int, default=200, help="iterations minimales avant arret automatique")
    ap.add_argument("--fenetre", type=int, default=100, help="fenetre de stabilite [iterations]")
    ap.add_argument("--seuil", type=float, default=0.002, help="variation max sur la fenetre")
    ap.add_argument("--mpi", default="", help="options de mpirun")
    ap.add_argument("--eau-libre", action="store_true", help="aile d'essai : ignore le fond et les murs du bassin")
    ap.add_argument("--depart", default="", help="calcul terminé, sur un autre maillage, dont le champ sert de point de départ")
    ap.add_argument("--suffixe", default="", help="ajoute au nom du dossier de calcul")
    ap.add_argument("--calculs", default=os.path.join(RACINE, "calculs"))
    ap.add_argument("--resultats", default=os.path.join(RACINE, "donnees", "efforts_foil.csv"))
    args = ap.parse_args()
    args.iterations = 100 * math.ceil(args.iterations / 100)            # OpenFOAM ecrit toutes les 100 iterations

    global NU, PIECES
    base = os.path.join(args.calculs, args.config)
    P = json.load(open(os.path.join(base, "cao", "parametres.json")))
    NU = P.get("nu", NU)
    PIECES = tuple(p for p in PIECES if os.path.exists(os.path.join(base, "cao", p + ".step")))
    U = args.vitesse or P["vitesse"]
    env = environnement()
    dossier = os.path.join(base, "calcul")
    maillage = os.path.join(base, "maillage", "constant", "polyMesh")
    if not any(os.path.exists(os.path.join(maillage, "faces" + e)) for e in ("", ".gz")):
        sys.exit("Pas de maillage dans %s : lancer d'abord l'étape maillage." % maillage)

    q = 0.5 * RHO * U ** 2 * P["aile_S"] * 1e-4
    cma = P["aile_cma"] / 1000
    resultats = args.resultats
    suffixe = ("" if U == P["vitesse"] else "_V%g" % U) + args.suffixe
    for alpha in args.incidences:
        cas = os.path.join(dossier, "a%+.2f" % alpha + suffixe)
        print("--- %s | incidence %+.2f° | %g m/s" % (args.config, alpha, U)); sys.stdout.flush()
        if deja_fait(cas, maillage, resultats, args, alpha, U):
            print("      déjà calculé sur ce maillage (pour le refaire, efface %s)" % os.path.relpath(cas))
            continue
        a = math.radians(alpha)
        reprise, depart = interrompu(cas, maillage, args.coeurs), None
        if reprise:
            print("      reprise du calcul interrompu à l'itération %s" % dernier_temps(os.path.join(cas, "processor0")))
        else:
            preparer(cas, maillage, U, alpha, args.iterations, args.coeurs, bool(P.get("bassin")) and not args.eau_libre)
            depart = None if args.depart else next((v for v in voisins(dossier, cas, alpha, suffixe) if reprendre(v, cas)), None)
            if depart:
                print("      départ : champ de %s" % os.path.basename(depart))
            elif args.depart and os.path.isdir(args.depart) and dernier_temps(args.depart):
                depart = args.depart
                if not reprendre(depart, cas):                          # autre maillage : on interpole le champ
                    commande(cas, "mapFields", os.path.abspath(depart), "-consistent", "-sourceTime", "latestTime", env=env)
                print("      départ : champ de %s" % os.path.relpath(depart, RACINE))
            else:
                commande(cas, "potentialFoam", "-initialiseUBCs", env=env)
        duree = calculer(cas, a, args, env, reprise, doux=not reprise and not depart)
        b = bilan(lire_efforts(cas), a, args.fenetre // 5)
        b.update(config=args.config, stab_calage=P["stab_calage"], alpha=alpha, vitesse=U, duree_s=round(duree),
                 CL=b["L"] / q, CD=b["D"] / q, CM=b["My"] / (q * cma), finesse=b["L"] / b["D"])
        print("      portance %.1f N | traînée %.2f N | finesse %.1f | CL %.4f | CD %.5f | CM %.4f | %d iterations, %.0f s"
              % (b["L"], b["D"], b["finesse"], b["CL"], b["CD"], b["CM"], b["iterations"], duree)); sys.stdout.flush()
        if not stable(b, args.seuil):
            print("      ATTENTION : pas encore stable. Relancer avec OPTIONS_CALCUL=\"--iterations %d\"" % (2 * args.iterations))
        cles = ["config", "stab_calage", "alpha", "vitesse", "CL", "CD", "CM", "finesse", "L", "D", "My", "dL", "dD"] + \
               [c + "_" + p for p in PIECES for c in ("L", "D", "My")] + ["iterations", "duree_s"]
        lignes = []
        if os.path.exists(resultats):
            lignes = [l for l in csv.DictReader(open(resultats)) if not (l["config"] == args.config and float(l["alpha"]) == alpha and float(l["vitesse"]) == U)]
        lignes.append({k: ("%.6g" % b[k] if isinstance(b[k], float) else b[k]) for k in cles})
        with open(resultats, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cles); w.writeheader(); w.writerows(lignes)
    print("Résultats :", resultats)


if __name__ == "__main__":
    main()
