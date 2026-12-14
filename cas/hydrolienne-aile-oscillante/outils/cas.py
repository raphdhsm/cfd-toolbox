#!/usr/bin/env python3
"""
cas.py -- fabrique et lance un calcul d'aile oscillante (Kinsey & Dumas 2008).

    python3 cas.py creer <nom> --fstar 0.14 --theta0 76.33 [--scale 1] [--R 40]
                     [--nsteps 2000] [--ncycles 8] [--snap 0] [--nouter 1]
    python3 cas.py lancer <nom> [--np 1]

Grandeurs adimensionnées : c = 1 m, U = 1 m/s, nu = 1/Re, H0 en cordes.
Cinématique (dynamicMeshDict) : h = H0 sin(wt + pi/2) - H0, theta = theta0 sin(wt).
Les instantanés (--snap N) sont écrits N fois par cycle pendant le DERNIER cycle
uniquement (calcul en deux passes).
"""
import argparse
import json
import os
import shutil
import subprocess
import sys

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(ICI)
MODELE = os.path.join(RACINE, "modele")
CALCULS = os.path.join(RACINE, "calculs")
MAILLAGES = os.path.join(CALCULS, "_maillages")
FOAM = "source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; "


def maillage(scale, R):
    tag = f"s{scale:.4f}_R{R:g}"
    d = os.path.join(MAILLAGES, tag)
    if not os.path.isfile(os.path.join(d, "constant", "polyMesh", "owner")):
        os.makedirs(d, exist_ok=True)
        subprocess.run([sys.executable, os.path.join(ICI, "maillage_ogrid.py"), d,
                        "--scale", str(scale), "--R", str(R)], check=True,
                       stdout=subprocess.DEVNULL)
    return d


def poser(chemin, cle, valeur):
    """Remplace « cle valeur; » dans un dictionnaire sans toucher au reste
    (foamDictionary -set réécrit tout le fichier avec 6 chiffres significatifs)."""
    import re
    with open(chemin) as fh:
        txt = fh.read()
    txt, n = re.subn(rf"(?m)^{cle}\s+[^;]*;", f"{cle:<16s}{valeur};", txt)
    if n != 1:
        raise SystemExit(f"{cle} introuvable dans {chemin}")
    with open(chemin, "w") as fh:
        fh.write(txt)


def substituer(chemin, table):
    with open(chemin) as fh:
        txt = fh.read()
    for k, v in table.items():
        txt = txt.replace(f"@{k}@", str(v))
    with open(chemin, "w") as fh:
        fh.write(txt)


def _isfloat(x):
    try:
        float(x)
        return True
    except ValueError:
        return False


def creer(a):
    case = os.path.join(CALCULS, a.nom)
    if os.path.exists(case):
        shutil.rmtree(case)
    shutil.copytree(MODELE, case)
    m = maillage(a.scale, a.R)
    shutil.copytree(os.path.join(m, "constant", "polyMesh"),
                    os.path.join(case, "constant", "polyMesh"))
    shutil.copy(os.path.join(m, "constant", "ogrid.npz"), os.path.join(case, "constant"))
    f = a.fstar                      # U = c = 1
    T = 1.0/f
    dt = T/a.nsteps
    n_end = a.ncycles*a.nsteps
    # passe 1 : on n'écrit qu'en fin de passe (n_end - nsteps pas si instantanés)
    table = dict(
        NU=f"{1.0/a.Re:.12g}",
        H0=f"{a.H0:.12g}", MH0=f"{-a.H0:.12g}",
        FREQ=f"{f:.12g}", TSTART=f"{-T/4:.12g}",
        THETA0=f"{a.theta0:.12g}",
        DT=f"{dt:.15g}",
        ENDTIME=f"{(n_end - (a.nsteps if a.snap else 0))*dt:.15g}",
        WRITESTEPS=str(a.nsteps),          # écriture à chaque fin de cycle
        NOUTER=str(a.nouter),
        NPROC="1",
    )
    for root, _, files in os.walk(case):
        if "polyMesh" in root:
            continue
        for fn in files:
            if fn.endswith(".npz"):
                continue
            substituer(os.path.join(root, fn), table)
    if a.depuis:
        # initialisation par interpolation d'un calcul existant à t = K T
        src = os.path.join(CALCULS, a.depuis)
        tK = a.cycle*T
        tdirs = [d for d in os.listdir(src) if _isfloat(d)]
        ts = min(tdirs, key=lambda d: abs(float(d) - tK))
        if abs(float(ts) - tK) > 1e-6:
            raise SystemExit(f"pas d'instant {tK} dans {src} (plus proche : {ts})")
        cd = os.path.join(case, "system", "controlDict")
        poser(cd, "startFrom", "startTime")
        poser(cd, "startTime", ts)
        subprocess.run(["bash", "-c", FOAM + f"cd '{case}' && "
                        f"mapFields '{src}' -sourceTime {ts} -consistent > log.mapFields 2>&1"],
                       check=True)
        poser(cd, "startFrom", "latestTime")
        cibles = [d for d in os.listdir(case) if _isfloat(d) and abs(float(d) - tK) < 1e-6]
        if len(cibles) != 1:
            raise SystemExit(f"mapFields : instant cible introuvable dans {case}")
        for fn in os.listdir(os.path.join(case, cibles[0])):
            if fn.startswith(("phi", "U_0", "meshPhi")):
                os.remove(os.path.join(case, cibles[0], fn))
        print(f"   initialisé depuis {a.depuis} à t = {ts} ({a.cycle} cycles)")
    meta = dict(vars(a))
    meta.update(T=T, dt=dt, f=f)
    with open(os.path.join(case, "parametres.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"{a.nom}: f*={a.fstar} theta0={a.theta0} H0={a.H0} scale={a.scale} R={a.R} "
          f"nsteps={a.nsteps} ncycles={a.ncycles} dt={dt:.6g}")


def lancer(a):
    case = os.path.join(CALCULS, a.nom)
    with open(os.path.join(case, "parametres.json")) as fh:
        p = json.load(fh)
    cmds = []
    if a.np > 1:
        substituer(os.path.join(case, "system", "decomposeParDict"), {})
        subprocess.run(["sed", "-i", f"s/numberOfSubdomains .*/numberOfSubdomains {a.np};/",
                        os.path.join(case, "system", "decomposeParDict")], check=True)
        run = f"decomposePar -force > log.decomposePar 2>&1; mpirun -np {a.np} foamRun -parallel"
    else:
        run = "foamRun"
    cmds.append(f"{run} > log.foamRun 2>&1")
    if p["snap"]:
        # passe 2 : dernier cycle avec instantanés
        n_end = p["ncycles"]*p["nsteps"]
        w = max(1, p["nsteps"]//p["snap"])
        cmds.append(
            f"sed -i 's/^endTime .*/endTime         {n_end*p['dt']:.15g};/' system/controlDict && "
            f"sed -i 's/^writeInterval .*/writeInterval   {w};/' system/controlDict")
        cmds.append(f"{run} > log.foamRun2 2>&1")
    if a.np > 1:
        cmds.append("reconstructPar > log.reconstructPar 2>&1")
    script = FOAM + f"cd '{case}' && " + " && ".join(cmds)
    r = subprocess.run(["bash", "-c", script])
    sys.exit(r.returncode)


def prolonger(a):
    """Prolonge un calcul série terminé jusqu'à a.ncycles cycles (reprise au
    dernier instant écrit) ; option --snap : instantanés sur le dernier cycle."""
    case = os.path.join(CALCULS, a.nom)
    pj = os.path.join(case, "parametres.json")
    with open(pj) as fh:
        p = json.load(fh)
    T, n = p["T"], p["nsteps"]
    ctrl = os.path.join(case, "system", "controlDict")
    k = 2
    while os.path.exists(os.path.join(case, f"log.foamRun{k}")):
        k += 1
    cmds = []
    if a.np > 1:
        subprocess.run(["sed", "-i", f"s/numberOfSubdomains .*/numberOfSubdomains {a.np};/",
                        os.path.join(case, "system", "decomposeParDict")], check=True)
        run = (f"decomposePar -force -latestTime > log.decomposePar{k} 2>&1; "
               f"mpirun -np {a.np} foamRun -parallel")
    else:
        run = "foamRun"
    fin_sans = a.ncycles - (1 if a.snap else 0)
    poser(ctrl, "startFrom", "latestTime")
    if fin_sans > p["ncycles"] - (1 if p.get("snap") else 0):
        poser(ctrl, "endTime", f"{fin_sans*T:.15g}")
        poser(ctrl, "writeInterval", str(n))
        cmds.append(f"{run} > log.foamRun{k} 2>&1")
        k += 1
    if a.snap:
        w = max(1, n//a.snap)
        cmds.append(f"sed -i 's/^endTime .*/endTime         {a.ncycles*T:.15g};/' system/controlDict && "
                    f"sed -i 's/^writeInterval .*/writeInterval   {w};/' system/controlDict")
        cmds.append(f"{run} > log.foamRun{k} 2>&1")
    if a.np > 1:
        cmds.append(f"reconstructPar -newTimes > log.reconstructPar{k} 2>&1")
    p["ncycles"] = a.ncycles
    p["snap"] = a.snap or p.get("snap", 0)
    p.setdefault("prolongements", []).append(a.ncycles)
    with open(pj, "w") as fh:
        json.dump(p, fh, indent=1)
    script = FOAM + f"cd '{case}' && " + " && ".join(cmds)
    r = subprocess.run(["bash", "-c", script])
    sys.exit(r.returncode)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("creer")
    c.add_argument("nom")
    c.add_argument("--fstar", type=float, default=0.14)
    c.add_argument("--theta0", type=float, default=76.33)
    c.add_argument("--H0", type=float, default=1.0)
    c.add_argument("--Re", type=float, default=1100.0)
    c.add_argument("--scale", type=float, default=1.0)
    c.add_argument("--R", type=float, default=40.0)
    c.add_argument("--nsteps", type=int, default=2000)
    c.add_argument("--ncycles", type=int, default=8)
    c.add_argument("--snap", type=int, default=0)
    c.add_argument("--nouter", type=int, default=1)
    c.add_argument("--depuis", default=None, help="calcul source pour l'initialisation")
    c.add_argument("--cycle", type=int, default=3, help="cycle source (t = K T)")
    l = sp.add_parser("lancer")
    l.add_argument("nom")
    l.add_argument("--np", type=int, default=1)
    pr = sp.add_parser("prolonger")
    pr.add_argument("nom")
    pr.add_argument("--ncycles", type=int, required=True, help="nombre total de cycles visé")
    pr.add_argument("--snap", type=int, default=0, help="instantanés sur le dernier cycle")
    pr.add_argument("--np", type=int, default=1, help="processus MPI (décomposition du dernier instant)")
    a = ap.parse_args()
    {"creer": creer, "lancer": lancer, "prolonger": prolonger}[a.cmd](a)


if __name__ == "__main__":
    main()
