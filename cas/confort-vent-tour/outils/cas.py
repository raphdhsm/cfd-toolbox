#!/usr/bin/env python3
"""
cas.py -- crée et lance un calcul OpenFOAM 13 de l'étude.

    python3 cas.py creer <nom> '<json>'
    python3 cas.py lancer <nom> [--np 2]
    python3 cas.py prolonger <nom> --niter 3000 [--np 2]

Paramètres (json), avec leurs valeurs par défaut :
    geom    "ilot" | "isolee" (AIJ cas A) | "fetch" (canal vide 2D)
    config  "vide" | "immeuble" | "tour" | "tour30" | "auvent" | "socle" | "ecrans" | "terrain"
    N       mailles par côté d'immeuble (8, 12, 16, 24) ou de tour isolée (12, 18, 27)
    angle   0 | 22.5 | 45 : le vent souffle vers (cos, sin) ; demi-domaine symétrique à 0°
    modele  kEpsilon | RNGkEpsilon | realizableKE | kOmegaSST
    niter, nmoy   itérations, et début de la moyenne finale
    init    nom d'un calcul terminé servant d'initialisation (interpolation)
    sol     "rugueux" partout | "lisse" dans l'îlot | "lisse_partout" (sol lisse jusqu'à l'entrée : essai de sensibilité)
    fact_k, fact_eps  facteurs sur k et epsilon à l'entrée (calage, sensibilité)
    z0      rugosité du sol (m) ; 1,2 mm, calée dans le canal vide pour conserver le profil
    schema  "ordre2" (linearUpwind, limitedLinear) | "ordre1" (upwind partout : sensibilité)
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(ICI)
MODELE, CALCULS = os.path.join(RACINE, "modele"), os.path.join(RACINE, "calculs")
sys.path.insert(0, ICI)
import maillage as mg                       # noqa: E402
from profil import CMU, Profil, lire        # noqa: E402
from suivi import sondes                    # noqa: E402

FOAM = "source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; "
DEFAUT = dict(geom="ilot", config="tour", N=12, angle=0.0, modele="kEpsilon", niter=1000, nmoy=700,
              init=None, sol="rugueux", fact_k=1.0, fact_eps=1.0, relaxU=0.9, relaxT=0.8, resP=1e-6, resU=1e-7,
              domaine=None, z0=1.2e-3, schema="ordre2")
DIM = {"U": "[0 1 -1 0 0 0 0]", "p": "[0 2 -2 0 0 0 0]", "k": "[0 2 -2 0 0 0 0]",
       "epsilon": "[0 2 -3 0 0 0 0]", "omega": "[0 0 -1 0 0 0 0]", "nut": "[0 2 -1 0 0 0 0]"}


def liste(a):
    """Liste binaire OpenFOAM (scalaires ou vecteurs)."""
    ty = "vector" if a.ndim == 2 else "scalar"
    return f"nonuniform List<{ty}> \n{len(a)}\n(".encode() + a.astype("<f8").tobytes() + b")"


def ecrire_champ(chemin, nom, interne, patchs):
    cl = "volVectorField" if nom == "U" else "volScalarField"
    with open(chemin, "wb") as fh:
        fh.write((f"FoamFile\n{{\n    version     2.0;\n    format      binary;\n    arch        "
                  f"\"LSB;label=32;scalar=64\";\n    class       {cl};\n    location    \"0\";\n"
                  f"    object      {nom};\n}}\n\ndimensions      {DIM[nom]};\n\ninternalField   ").encode())
        fh.write(interne if isinstance(interne, bytes) else str(interne).encode())
        fh.write(b";\n\nboundaryField\n{\n")
        for p, d in patchs.items():
            fh.write(f"    {p}\n    {{\n".encode())
            for c, v in d.items():
                fh.write(f"        {c:<16s}".encode() + (v if isinstance(v, bytes) else str(v).encode()) + b";\n")
            fh.write(b"    }\n")
        fh.write(b"}\n")


def construire_maillage(p):
    if p["geom"] == "isolee":
        return mg.maillage_tour_isolee(p["N"])
    if p["geom"] == "fetch":
        return mg.maillage_fetch(p["N"])
    kw = p["domaine"] or {}
    return mg.maillage_ilot(p["config"], p["N"], demi=(p["angle"] == 0), **kw)


def centres(m):
    """Centres des mailles actives, dans l'ordre de numérotation."""
    i, j, k = np.nonzero(m["cid"] >= 0)
    o = np.argsort(m["cid"][i, j, k])
    xc, yc, zc = (0.5*(m[a][1:] + m[a][:-1]) for a in "xyz")
    return np.stack([xc[i[o]], yc[j[o]], zc[k[o]]], 1)


def creer(nom, params):
    p = dict(DEFAUT)
    inconnus = set(params) - set(p)
    if inconnus:
        raise SystemExit(f"paramètres inconnus : {inconnus}")
    p.update(params)
    case = os.path.join(CALCULS, nom)
    if os.path.exists(case):
        shutil.rmtree(case)
    shutil.copytree(MODELE, case)
    m = construire_maillage(p)
    mg.ecrire(m, case)
    prof = Profil("A" if p["geom"] == "isolee" else "C", p["fact_k"], p["fact_eps"])
    z0 = prof.z0 if p["geom"] == "isolee" and "z0" not in params else p["z0"]
    a = np.deg2rad(p["angle"])
    dir_ = np.array([np.cos(a), np.sin(a), 0.0])
    turb = "omega" if "Omega" in p["modele"] else "epsilon"

    # conditions d'entrée, face par face
    patchs = {q["nom"]: q for q in m["patchs"]}
    entrees = ["ouest"] + (["sud"] if p["angle"] > 0 else [])
    sorties = ["est"] + (["nord"] if p["angle"] > 0 else [])
    def zfaces(nom):
        q = patchs[nom]
        f = m["faces"][q["debut"]:q["debut"] + q["n"]]
        return m["points"][f][:, :, 2].mean(1)
    P0 = {}
    for e in entrees:
        z = zfaces(e)
        P0[e] = dict(U=prof.U(z)[:, None]*dir_, k=prof.k(z), epsilon=prof.eps(z), omega=prof.omega(z))

    # champ initial : profil d'approche partout, ou solution interpolée d'un autre calcul
    C = centres(m)
    if p["init"]:
        from champs import Solution
        s = Solution(p["init"])
        ini = {q: s.interpoler(q, C) for q in ("U", "k", turb, "p")}
        ini["k"] = np.maximum(ini["k"], 1e-6)
        ini[turb] = np.maximum(ini[turb], 1e-6)
    else:
        z = C[:, 2]
        ini = dict(U=prof.U(z)[:, None]*dir_, k=prof.k(z), epsilon=prof.eps(z), omega=prof.omega(z),
                   p=np.zeros(len(z)))
    nut = CMU*ini["k"]**2/ini[turb] if turb == "epsilon" else ini["k"]/ini[turb]

    parois = [q for q in patchs if patchs[q]["type"] == "wall"]
    vides = [q for q in patchs if patchs[q]["type"] == "empty"]
    cl = {c: {} for c in ("U", "p", "k", turb, "nut")}
    for q in patchs:
        if q in vides:
            for c in cl:
                cl[c][q] = dict(type="empty")
        elif q in entrees:
            cl["U"][q] = dict(type="fixedValue", value=liste(P0[q]["U"]))
            cl["p"][q] = dict(type="zeroGradient")
            cl["k"][q] = dict(type="fixedValue", value=liste(P0[q]["k"]))
            cl[turb][q] = dict(type="fixedValue", value=liste(P0[q][turb]))
            cl["nut"][q] = dict(type="calculated", value="uniform 0")
        elif q in sorties:
            cl["U"][q] = dict(type="inletOutlet", inletValue="uniform (0 0 0)", value="uniform (0 0 0)")
            cl["p"][q] = dict(type="fixedValue", value="uniform 0")
            kr, er = float(prof.k(0.2)), float((prof.omega if turb == "omega" else prof.eps)(0.2))
            cl["k"][q] = dict(type="inletOutlet", inletValue=f"uniform {kr:.6g}", value=f"uniform {kr:.6g}")
            cl[turb][q] = dict(type="inletOutlet", inletValue=f"uniform {er:.6g}", value=f"uniform {er:.6g}")
            cl["nut"][q] = dict(type="calculated", value="uniform 0")
        elif q in parois:
            cl["U"][q] = dict(type="noSlip")
            cl["p"][q] = dict(type="zeroGradient")
            cl["k"][q] = dict(type="kqRWallFunction", value="uniform 0.1")
            cl[turb][q] = dict(type=f"{turb}WallFunction", value="uniform 1")
            rugueux = p["sol"] != "lisse_partout" and (q == "sol_approche" or (q == "sol_ilot" and p["sol"] == "rugueux"))
            cl["nut"][q] = dict(type="nutkAtmRoughWallFunction", z0=f"uniform {z0:.6g}", value="uniform 0") \
                if rugueux else dict(type="nutkWallFunction", value="uniform 0")
        else:                               # haut, côtés à 0°, plan de symétrie
            for c in cl:
                cl[c][q] = dict(type="slip") if c == "U" else dict(type="zeroGradient") if c != "nut" \
                    else dict(type="calculated", value="uniform 0")
    os.makedirs(os.path.join(case, "0"), exist_ok=True)
    for c in cl:
        val = liste(nut) if c == "nut" else liste(ini[c])
        ecrire_champ(os.path.join(case, "0", c), c, val, cl[c])

    # sondes : points de mesure (ou verticales du canal vide)
    if p["geom"] == "ilot":
        M = points_mesure_ilot()
        if p["angle"] == 0:
            M = M[M[:, 1] >= -1e-9]
        M = M + [1e-5, 1e-5, 0]             # les points sont sur des lignes de grille
    elif p["geom"] == "isolee":
        R = lire("RS-caseA.csv")
        M = R[:, 1:4].copy()
        M[:, 1] = np.abs(M[:, 1]) + 1e-5
    else:
        M = np.array([[x, 0.5*m["y"][1], z] for x in (0.01, 1, 2, 3, 4, 5, 5.9) for z in (0.02, 0.2, 0.4)])
    with open(os.path.join(case, "system", "points_sondes"), "w") as fh:
        fh.write("probeLocations\n(\n" + "\n".join(f"    ({a:.6g} {b:.6g} {c:.6g})" for a, b, c in M) + "\n);\n")

    table = dict(NITER=p["niter"], NMOY=p["nmoy"], RESP=p["resP"], RESU=p["resU"], RELAXU=p["relaxU"],
                 RELAXT=p["relaxT"], NPROC=1, MODELE=p["modele"])
    for d in ("system", "constant"):
        for fn in os.listdir(os.path.join(case, d)):
            f = os.path.join(case, d, fn)
            if os.path.isfile(f) and not fn.endswith((".npz", ".json")):
                txt = open(f).read()
                for c, v in table.items():
                    txt = txt.replace(f"@{c}@", str(v))
                open(f, "w").write(txt)
    if p["schema"] == "ordre1":
        f = os.path.join(case, "system", "fvSchemes")
        txt = open(f).read().replace("bounded Gauss linearUpwind grad(U)", "bounded Gauss upwind")
        open(f, "w").write(txt.replace("bounded Gauss limitedLinear 1", "bounded Gauss upwind"))
    p.update(ncell=m["ncell"], z0=z0)
    json.dump(p, open(os.path.join(case, "parametres.json"), "w"), indent=1)
    print(f"{nom} : {p['geom']} {p['config']} N={p['N']} {p['angle']}° {p['modele']}, {m['ncell']} mailles")


def points_mesure_ilot():
    """Les 120 points (m) de l'AIJ, cas C, triés par numéro ; z = 0,02 m."""
    import csv
    vu = {}
    with open(os.path.join(RACINE, "donnees", "aij", "RS_caseC.csv"), encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            vu[int(r["No."])] = (float(r["x (m)"]), float(r["y (m)"]), float(r["z (m)"]))
    return np.array([vu[k] for k in sorted(vu)])


def regler(case, cle, val):
    import re
    f = os.path.join(case, "system", "controlDict" if cle != "numberOfSubdomains" else "decomposeParDict")
    txt, n = re.subn(rf"(?m)^(\s*){cle}\s+[^;]*;", rf"\g<1>{cle:<16s}{val};", open(f).read(), count=1)
    assert n == 1, cle
    open(f, "w").write(txt)


def executer(case, np_, log, tol=1e-3, itmin=None, fen=100):
    """Lance foamRun et l'arrête dès que le rapport de vitesse aux points de mesure ne varie
    plus : moins de `tol` (RMS) et 5 tol (maximum) sur `fen` itérations. Le critère porte sur la
    grandeur d'intérêt, pas sur les résidus. Sans point fixe, le calcul va au bout (moyenne finale).
    Au moins 250 itérations depuis le profil d'approche, 150 depuis une solution plus grossière."""
    par = json.load(open(os.path.join(case, "parametres.json")))
    itmin = itmin or (150 if par["init"] else 250)
    if np_ > 1:
        regler(case, "numberOfSubdomains", np_)
        cmd = (f"decomposePar -force -latestTime > log.decomposePar 2>&1 && "
               f"mpirun -np {np_} foamRun -parallel > {log} 2>&1 && "
               f"reconstructPar -latestTime > log.reconstructPar 2>&1 && rm -rf processor*")
    else:
        cmd = f"foamRun > {log} 2>&1"
    proc = subprocess.Popen(["bash", "-c", FOAM + f"cd '{case}' && {cmd}"])
    surveiller(case, proc.poll, par["geom"] == "fetch", tol, itmin, fen)
    return proc.returncode


def converge(case, tol=1e-3, itmin=150, fen=100):
    """Itération atteinte si le critère d'arrêt est rempli, sinon None. Les sondes qui ne tombent
    dans aucune maille (bord du socle : 11 points de mesure sur 120) sont aberrantes : elles sont écartées."""
    it, U = sondes(case, "U")
    if it[-1] < itmin:
        return None
    with np.errstate(over="ignore", invalid="ignore"):
        R = np.linalg.norm(U, axis=2)/2.434
    ok = np.isfinite(R).all(0) & (np.abs(R) < 100).all(0)
    d = np.abs(R[it >= it[-1] - fen][:, ok] - R[-1][ok])
    return it[-1] if np.sqrt((d**2).mean(1)).max() < tol and d.max() < 5*tol else None


def surveiller(case, en_cours, arrete=False, tol=1e-3, itmin=150, fen=100):
    """Arrête le calcul (stopAt writeNow) dès que le critère est rempli ; en_cours() -> None tant qu'il tourne."""
    while en_cours() is None:
        time.sleep(2)
        if arrete:
            continue
        try:
            it = converge(case, tol, itmin, fen)
            if it is not None:
                regler(case, "stopAt", "writeNow")
                arrete = True
                print(f"convergé à l'itération {it:.0f}", flush=True)
        except (OSError, ValueError, IndexError):
            pass                            # fichier en cours d'écriture


def lancer(nom, np_):
    sys.exit(executer(os.path.join(CALCULS, nom), np_, "log.foamRun"))


def prolonger(nom, niter, np_, nmoy=None):
    case = os.path.join(CALCULS, nom)
    p = json.load(open(os.path.join(case, "parametres.json")))
    nmoy = nmoy or niter - 200
    regler(case, "stopAt", "endTime")
    regler(case, "endTime", niter)
    regler(case, "writeInterval", niter)
    txt = open(os.path.join(case, "system", "controlDict")).read()
    import re
    txt = re.sub(r"(type\s+fieldAverage;.*?startTime\s+)\d+;", rf"\g<1>{nmoy};", txt, flags=re.S)
    open(os.path.join(case, "system", "controlDict"), "w").write(txt)
    p.update(niter=niter, nmoy=nmoy)
    json.dump(p, open(os.path.join(case, "parametres.json"), "w"), indent=1)
    k = 2
    while os.path.exists(os.path.join(case, f"log.foamRun{k}")):
        k += 1
    sys.exit(executer(case, np_, f"log.foamRun{k}"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("creer")
    c.add_argument("nom")
    c.add_argument("params", nargs="?", default="{}")
    l = sp.add_parser("lancer")
    l.add_argument("nom")
    l.add_argument("--np", type=int, default=1)
    r = sp.add_parser("prolonger")
    r.add_argument("nom")
    r.add_argument("--niter", type=int, required=True)
    r.add_argument("--np", type=int, default=1)
    a = ap.parse_args()
    if a.cmd == "creer":
        creer(a.nom, json.loads(a.params))
    elif a.cmd == "lancer":
        lancer(a.nom, a.np)
    else:
        prolonger(a.nom, a.niter, a.np)
