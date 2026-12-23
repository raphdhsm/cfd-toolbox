#!/usr/bin/env python3
"""
cas.py -- crée et lance un calcul de diaphragme avec OpenFOAM 13.

    python3 cas.py creer <nom> '{"Re": 1e5, ...}'
    python3 cas.py lancer <nom>

Incompressible, en variables réduites : D = 1, V = 1 (vitesse débitante), rho = 1, nu = 1/Re_D.
Le profil d'entrée est celui de l'écoulement établi en conduite lisse, calculé à part avec le même
modèle de turbulence et les mêmes mailles radiales (conduite périodique d'une maille de long).
Le calcul s'arrête quand la pression différentielle et la perte de charge ne bougent plus.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(ICI)
CALC = os.environ.get("DIAPH_CALC", os.path.join(RACINE, "calculs"))
sys.path.insert(0, ICI)
import maillage as M                                                  # noqa: E402

DEFAUT = dict(solveur="incompressible", beta=0.49468, e=0.02, Re=1e5, modele="kOmegaSST", f=1.0, Lam=4.0, Lav=25.0,
              angle=5.0, schema="linearUpwind", nmax=5000, nmin=600)
FOAM = ". /opt/openfoam13/etc/bashrc >/dev/null 2>&1; "
KE = ("kEpsilon", "RNGkEpsilon", "realizableKE", "LaunderSharmaKE")
KW = ("kOmegaSST", "kOmega2006", "kOmega")
BAS_RE = ("kOmegaSST", "kOmega2006", "kOmega", "LaunderSharmaKE", "SpalartAllmaras", "v2f")


def tete(classe, objet, lieu):
    return (f"FoamFile\n{{\n    format      ascii;\n    class       {classe};\n    location    \"{lieu}\";\n"
            f"    object      {objet};\n}}\n\n")


def ecrire(chemin, texte):
    os.makedirs(os.path.dirname(chemin), exist_ok=True)
    with open(chemin, "w") as fh:
        fh.write(texte)


def liste(v):
    v = np.asarray(v, float)
    if v.ndim == 1:
        return f"nonuniform List<scalar> {len(v)}\n(\n" + "\n".join("%.10g" % x for x in v) + "\n)"
    typ = {3: "vector", 6: "symmTensor"}[v.shape[1]]
    return (f"nonuniform List<{typ}> {len(v)}\n(\n" + "\n".join("(" + " ".join("%.10g" % x for x in w) + ")" for w in v) + "\n)")


DIM = dict(U="[0 1 -1 0 0 0 0]", p="[0 2 -2 0 0 0 0]", k="[0 2 -2 0 0 0 0]", omega="[0 0 -1 0 0 0 0]", epsilon="[0 2 -3 0 0 0 0]",
           nut="[0 2 -1 0 0 0 0]", nuTilda="[0 2 -1 0 0 0 0]", v2="[0 2 -2 0 0 0 0]", f="[0 0 -1 0 0 0 0]", R="[0 2 -2 0 0 0 0]",
           T="[0 0 0 1 0 0 0]", alphat="[1 -1 -1 0 0 0 0]")
CLASSE = dict(U="volVectorField", R="volSymmTensorField")


def champ(cas, nom, interne, bords, dim=None):
    t = tete(CLASSE.get(nom, "volScalarField"), nom, "0") + f"dimensions      {dim or DIM[nom]};\n\ninternalField   {interne};\n\nboundaryField\n{{\n"
    for patch, b in bords.items():
        t += f"    {patch}\n    {{\n" + "".join(f"        {c:<16}{v};\n" for c, v in b.items()) + "    }\n"
    ecrire(os.path.join(cas, "0", nom), t + "}\n")


def variables(modele):
    if modele == "laminaire":
        return []
    if modele in KW:
        return ["k", "omega", "nut"]
    if modele in KE:
        return ["k", "epsilon", "nut"]
    if modele == "SpalartAllmaras":
        return ["nuTilda", "nut"]
    if modele == "v2f":
        return ["k", "epsilon", "v2", "f", "nut"]
    if modele in ("SSG", "LRR"):
        return ["R", "k", "epsilon", "nut"]
    raise SystemExit(f"modèle inconnu : {modele}")


def paroi(var, modele, val, loi):
    """Condition de paroi d'une grandeur turbulente ; loi = maillage à lois de paroi."""
    if var == "nut":
        return dict(type="nutkWallFunction" if loi else "nutLowReWallFunction", value="uniform 0")
    if var == "k":
        return dict(type="kqRWallFunction", value=val) if loi else dict(type="fixedValue", value="uniform 1e-14")
    if var == "R":
        return dict(type="kqRWallFunction", value=val)
    if var == "omega":
        return dict(type="omegaWallFunction", value=val)
    if var == "epsilon":
        if modele == "LaunderSharmaKE":
            return dict(type="fixedValue", value="uniform 1e-14")
        return dict(type="epsilonWallFunction", value=val)
    if var == "nuTilda":
        return dict(type="fixedValue", value="uniform 0")
    if var == "v2":
        return dict(type="v2WallFunction", value="uniform 1e-14")
    if var == "f":
        return dict(type="fWallFunction", value="uniform 1e-14")


SCHEMAS = {"linearUpwind": ("bounded Gauss linearUpwind grad(U)", "bounded Gauss limitedLinear 1"),
           "linearUpwindT": ("bounded Gauss linearUpwind grad(U)", "bounded Gauss linearUpwind default"),
           "limitedLinear": ("bounded Gauss limitedLinearV 1", "bounded Gauss limitedLinear 1"),
           "upwindT": ("bounded Gauss linearUpwind grad(U)", "bounded Gauss upwind"),
           "lineaire": ("bounded Gauss linear", "bounded Gauss limitedLinear 1")}


def systeme(cas, p, nfin, sondes=None, periodique=False, transitoire=None):
    su, st = SCHEMAS[p["schema"]]
    if transitoire:
        su, st = su.replace("bounded ", ""), st.replace("bounded ", "")
    ecrire(os.path.join(cas, "system", "fvSchemes"), tete("dictionary", "fvSchemes", "system") + f"""ddtSchemes {{ default {'backward' if transitoire else 'steadyState'}; }}
gradSchemes {{ default Gauss linear; }}
divSchemes
{{
    default         none;
    div(phi,U)      {su};
    "div\\(phi,(k|omega|epsilon|nuTilda|v2|f|R)\\)" {st};
    div(R)          Gauss linear;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
    div((nu*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default corrected; }}
wallDist {{ method meshWave; }}
""")
    ru, rt = p.get("relaxU", 0.9), p.get("relaxT", 0.8)
    algo = "PIMPLE" if transitoire else "SIMPLE"
    boucle = f"    nOuterCorrectors 2;\n    nCorrectors {transitoire.get('ncorr', 1)};\n" if transitoire else f"    consistent {p.get('simplec', 'yes')};\n"
    ecrire(os.path.join(cas, "system", "fvSolution"), tete("dictionary", "fvSolution", "system") + f"""solvers
{{
    p {{ solver GAMG; smoother DICGaussSeidel; tolerance 1e-12; relTol {0.01 if transitoire else p.get('relTolp', 0.05)}; }}
    "(U|k|omega|epsilon|nuTilda|v2|f|R)" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0.1; }}
    pFinal {{ $p; relTol {0.001 if transitoire else 0}; }}
    "(U|k|omega|epsilon|nuTilda|v2|f|R)Final" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0.001; }}
}}
{algo}
{{
{boucle}    nNonOrthogonalCorrectors {p.get('ncorr', 0)};
    pRefCell 0; pRefValue 0;
}}
relaxationFactors
{{
    fields {{ p {1 if transitoire else p.get('relaxp', 1)}; }}
    equations {{ U {1 if transitoire else ru}; ".*" {1 if transitoire else rt}; }}
}}
""")
    fct = ""
    if sondes is not None:
        pts = "\n".join("            (%.9g 0 %.9g)" % (r, z) for z, r in sondes)
        fct = f"""    sondes
    {{
        type            probes;
        libs            ("libsampling.so");
        writeControl    timeStep;
        writeInterval   {transitoire['nsonde'] if transitoire else 10};
        fields          (p);
        probeLocations
        (
{pts}
        );
    }}
"""
    dt = transitoire["dt"] if transitoire else 1
    pas = ""                                                           # pas de temps adapté au nombre de Courant (dt sert alors de plafond)
    if transitoire and transitoire.get("maxCo"):
        pas = f"adjustTimeStep  yes;\nmaxCo           {transitoire['maxCo']:g};\nmaxDeltaT       {dt:g};\n"; dt = min(dt, 1e-4)
    ecrire(os.path.join(cas, "system", "controlDict"), tete("dictionary", "controlDict", "system") + f"""application     foamRun;
solver          incompressibleFluid;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {nfin};
deltaT          {dt};
{pas}writeControl    {('adjustableRunTime' if pas else 'runTime') if transitoire else 'timeStep'};
writeInterval   {transitoire['decrire'] if transitoire else nfin};
purgeWrite      0;
writeFormat     ascii;
writePrecision  10;
timeFormat      general;
timePrecision   10;
runTimeModifiable yes;
functions
{{
{fct}}}
""")
    if periodique:
        ecrire(os.path.join(cas, "system", "fvConstraints"), tete("dictionary", "fvConstraints", "system") + """debit
{
    type        meanVelocityForce;
    cellZone    all;
    Ubar        (0 0 1);
    relaxation  0.9;
}
""")


def proprietes(cas, p):
    ecrire(os.path.join(cas, "constant", "physicalProperties"), tete("dictionary", "physicalProperties", "constant")
           + f"viscosityModel  constant;\nnu              [0 2 -1 0 0 0 0] {1/p['Re']:.12g};\n")
    m = p["modele"]
    txt = "simulationType  laminar;\n" if m == "laminaire" else (
        f"simulationType  RAS;\nRAS\n{{\n    model           {m};\n    turbulence      on;\n    printCoeffs     on;\n"
        f"{p.get('coeffs', '')}}}\n")
    ecrire(os.path.join(cas, "constant", "momentumTransport"), tete("dictionary", "momentumTransport", "constant") + txt)


def lire_interne(fichier, n):
    """Champ interne d'un fichier ascii."""
    b = open(fichier).read(); i = b.index("internalField")
    m = re.compile(r"internalField\s+uniform\s+(\([^)]*\)|\S+?);").match(b, i)
    if m:
        v = np.array(m.group(1).strip("()").split(), float)
        return np.tile(v, (n, 1)) if len(v) > 1 else np.full(n, v[0])
    m = re.compile(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(").search(b, i); fin = b.index("\n)", m.end())
    a = np.array(b[m.end():fin].replace("(", " ").replace(")", " ").split(), float)
    return a.reshape(int(m.group(1)), -1).squeeze()


def dernier(cas):
    t = [d for d in os.listdir(cas) if re.fullmatch(r"\d+(\.\d+)?(e-?\d+)?", d)]
    return max(t, key=float)


def foam(cas, cmd="foamRun", log="log.foamRun"):
    return subprocess.run(["bash", "-c", FOAM + f"exec {cmd} > {log} 2>&1"], cwd=cas).returncode


# ---------------------------------------------------------------------------
#  écoulement établi en conduite (profil d'entrée)
# ---------------------------------------------------------------------------
CHAMP = {"f": "champ_f"}                                               # nom de rangement d'un champ dont le nom est déjà pris


def conduite(p, r):
    """
    Profil établi aux centres des mailles radiales de noeuds r : {U, k, omega...} et frottement f.
    Il est calculé une fois par modèle et par Reynolds, sur un maillage radial propre (y+ = 0,2, sans
    resserrement au rayon de l'orifice, qui ralentirait beaucoup la convergence), puis interpolé.
    """
    ra, rb = r[:-1], r[1:]; rc = 2/3*(ra**2 + ra*rb + rb**2)/(ra + rb); A = (rb**2 - ra**2)*4
    if p["modele"] == "laminaire":
        u = 2*(1 - 2*(ra**2 + rb**2))                                  # moyenne exacte de 2(1 - 4 r^2) sur l'anneau
        if p.get("profil") == "plat":
            u = np.ones_like(rc)
        return dict(U=u/(u*A).sum(), r=rc, f=64/p["Re"])
    d = etabli(p); y, Y = 0.5 - rc, 0.5 - d["r"]; out = dict(r=rc, f=d["f"])
    from scipy.interpolate import PchipInterpolator
    o = np.argsort(Y); ly = np.log(np.maximum(y, 1e-12))
    for v in ["U"] + variables(p["modele"]):
        cle = CHAMP.get(v, v); w = d[cle][o]                          # le champ f du modèle v2f est rangé sous « champ_f » (f = frottement)
        if v == "U":
            u = PchipInterpolator(np.r_[0, Y[o], 0.5], np.r_[0, w, w[-1]])(y); out[cle] = u/(u*A).sum()
        elif w.ndim == 1 and (w > 0).all():
            out[cle] = np.exp(np.interp(ly, np.log(Y[o]), np.log(w)))
        else:
            out[cle] = np.stack([np.interp(ly, np.log(Y[o]), c) for c in w.reshape(len(w), -1).T], -1).squeeze()
    return out


def etabli(p):
    """Conduite périodique d'une maille de long ; résultat gardé dans calculs/_conduites."""
    m, loi, Re = p["modele"], bool(p.get("loi_paroi")), p["Re"]
    fr = 0.316*Re**-0.25 if Re < 1e5 else 0.184*Re**-0.2; ut = np.sqrt(fr/8)
    dw = (80 if loi else 0.4)/(Re*ut)
    r, _ = M.repartir(0, 0.5, lambda x: np.minimum(dw + 0.07*(0.5 - x), 0.008))
    ra, rb = r[:-1], r[1:]; rc = 2/3*(ra**2 + ra*rb + rb**2)/(ra + rb); A = (rb**2 - ra**2)*4; n = len(rc)
    nom = f"{m}_Re{Re:.6g}" + ("_loi" if loi else "") + (("_" + hashlib.md5(p["coeffs"].encode()).hexdigest()[:6]) if p.get("coeffs") else "")
    cas = os.path.join(CALC, "_conduites", nom); res = os.path.join(cas, "profil.json")
    if not os.path.exists(res):
        shutil.rmtree(cas, ignore_errors=True)
        P = np.stack(np.meshgrid(np.array([0.0, 0.05]), r, indexing="ij"), -1)
        M.ecrire(cas, dict(P=P, fluide=np.ones((1, n), bool), ni=1, nj=n, i0=0, i1=0, j0=n), 5.0, cyclique=True)
        y = np.maximum(0.5 - rc, 1e-9); yp = y*ut*Re
        nut0 = ut*0.41*y*(1 - y)*(1 - np.exp(-yp/26))**2 + 1e-4/Re
        k0 = 3.3*ut**2*(1 - 0.7*2*y)*(1 - np.exp(-yp/12))**2 + 1e-12
        u0 = np.r_[0, np.cumsum((ut**2*(1 - 2*y[::-1])/(nut0[::-1] + 1/Re))[:-1]*np.diff(y[::-1]))][::-1] + ut*min(yp[-1], 11)*(yp[-1] > 11)
        u0 = np.maximum(u0, 1e-6); u0 /= (u0*A).sum()
        init = dict(k=k0, omega=k0/nut0, epsilon=0.09*k0**2/nut0, nut=nut0, nuTilda=nut0, v2=0.4*k0, f=np.full(n, 0.1),
                    R=np.c_[0.67*k0, 0*k0, 0*k0, 0.67*k0, 0*k0, 0.67*k0])
        cyc = dict(entree=dict(type="cyclic"), sortie=dict(type="cyclic"), avant=dict(type="wedge"), arriere=dict(type="wedge"))
        champ(cas, "U", liste(np.c_[0*u0, 0*u0, u0]), {**cyc, "paroi": dict(type="noSlip")})
        champ(cas, "p", "uniform 0", {**cyc, "paroi": dict(type="zeroGradient")})
        for v in variables(m):
            champ(cas, v, liste(init[v]), {**cyc, "paroi": paroi(v, m, "uniform 1e-3" if v != "R" else "uniform (1e-3 0 0 1e-3 0 1e-3)", loi)})
        ru, rt = p.get("relax_conduite", (0.95, 0.9))
        proprietes(cas, p); systeme(cas, {**p, "relaxU": ru, "relaxT": rt, "schema": "linearUpwind"}, p.get("niter_conduite", 5000), periodique=True)
        if foam(cas):
            raise SystemExit(f"échec de la conduite {cas}")
        d = os.path.join(cas, dernier(cas)); out = {}
        for v in ["U"] + variables(m):
            a = lire_interne(os.path.join(d, v), n); out[CHAMP.get(v, v)] = a[:, 2].tolist() if v == "U" else a.tolist()
        g = [float(x) for x in re.findall(r"pressure gradient = (\S+)", open(os.path.join(cas, "log.foamRun")).read())]
        out.update(r=rc.tolist(), f=2*g[-1], f_derive=abs(g[-1]/g[-min(2000, len(g))] - 1), Re=Re, modele=m, f_hist=[2*g[i - 1] for i in (500, 1000, 2000, 4000, 8000, 12000, 16000) if i <= len(g)])
        if not (out["f"] > 0 and out["f_derive"] < 1e-3):               # profil non convergé : jamais utilisé comme entrée
            raise SystemExit(f"conduite non convergée {cas} : f = {out['f']:.4g}, dérive {out['f_derive']:.2g}")
        json.dump(out, open(res, "w"))
    d = json.load(open(res))
    return {k: (np.array(v) if isinstance(v, list) else v) for k, v in d.items()}


# ---------------------------------------------------------------------------
#  création et lancement d'un calcul
# ---------------------------------------------------------------------------
def prises(p, tr):
    """Abscisses des sondes de suivi : D et D/2, bride (25,4 mm sur 102,67 mm), -3D, +6D, +20D."""
    E = p.get("E", p["e"]); b = 25.4/102.6668
    r = 0.5*np.cos(np.radians(p["angle"]/2)) - 0.4*(tr["r"][-1] - tr["r"][-2])
    return [(z, r) for z in (-1.0, 0.5, -b, E + b, -3.0, 6.0, 0.8*p["Lav"])]


def transferer(source, tr, var):
    """Champ du calcul source porté sur le treillis tr : interpolation bilinéaire en indices, bloc par bloc."""
    from scipy.ndimage import map_coordinates
    q = os.path.join(CALC, source); ps = json.load(open(os.path.join(q, "parametres.json"))); ts = M.treillis(ps)
    a = lire_interne(os.path.join(q, dernier(q), var), int(ts["fluide"].sum()))
    a = a.reshape(len(a), -1); S = np.zeros(ts["fluide"].shape + (a.shape[1],)); S[ts["fluide"]] = a
    F = np.zeros(tr["fluide"].shape + (a.shape[1],))
    seg = lambda t: ([0, t["i0"], t["i1"], t["ni"]], [0, t["j0"], t["nj"]])
    (Is, Js), (Id, Jd) = seg(ts), seg(tr)
    for i in range(3):
        for j in range(2):
            if i == 1 and j == 1:
                continue
            ns, ms = Is[i + 1] - Is[i], Js[j + 1] - Js[j]; nd, md = Id[i + 1] - Id[i], Jd[j + 1] - Jd[j]
            ui = (np.arange(nd) + 0.5)*ns/nd - 0.5
            if i != 1:                                                 # hors de la plaque : à distance égale de celle-ci
                ds, dd = (np.abs(0.5*(t["x"][1:] + t["x"][:-1]) - t["x"][t["i0" if i == 0 else "i1"]]) for t in (ts, tr))
                ds, dd = ds[Is[i]:Is[i + 1]], dd[Id[i]:Id[i + 1]]; s = 1 if i else -1
                ui = np.interp(dd[::s], ds[::s], np.arange(ns)[::s].astype(float))[::s]
            u = np.meshgrid(ui, (np.arange(md) + 0.5)*ms/md - 0.5, indexing="ij")
            for c in range(a.shape[1]):
                B = S[Is[i]:Is[i + 1], Js[j]:Js[j + 1], c]
                F[Id[i]:Id[i + 1], Jd[j]:Jd[j + 1], c] = map_coordinates(B, u, order=1, mode="nearest")
    v = F[tr["fluide"]]
    return v if v.shape[1] > 1 else v[:, 0]


def initial(source, tr, v):
    """
    Champ v du calcul source porté sur tr. Si la source, calculée avec un autre modèle, n'a pas ce champ : tenseur de
    Reynolds isotrope R = 2k/3 I, omega = epsilon/(0,09 k) ou epsilon = 0,09 k omega.
    """
    q = os.path.join(CALC, source); a = lambda w: os.path.exists(os.path.join(q, dernier(q), w))
    if a(v):
        return transferer(source, tr, v)
    k = transferer(source, tr, "k")
    if v == "R":
        return np.c_[2*k/3, 0*k, 0*k, 2*k/3, 0*k, 2*k/3]
    if v == "omega" and a("epsilon"):
        return transferer(source, tr, "epsilon")/(0.09*np.maximum(k, 1e-12))
    if v == "epsilon" and a("omega"):
        return 0.09*k*transferer(source, tr, "omega")
    raise SystemExit(f"{source} : pas de champ {v} pour initialiser")


def creer(nom, params):
    p = {**DEFAUT, **params}; cas = os.path.join(CALC, nom)
    if p["solveur"] == "compressible":
        import compressible
        return compressible.creer(nom, p)
    shutil.rmtree(cas, ignore_errors=True)
    tr = M.treillis(p); nc = M.ecrire(cas, tr, p["angle"])
    pr = conduite(p, tr["P"][0, :, 1])
    fl, nj, j0 = tr["fluide"], tr["nj"], tr["j0"]
    J = np.meshgrid(np.arange(tr["ni"]), np.arange(nj), indexing="ij")[1][fl]
    m, loi = p["modele"], bool(p.get("loi_paroi"))
    plaque = '"(paroi|face_amont|alesage|face_aval)"'
    cale = dict(avant=dict(type="wedge"), arriere=dict(type="wedge"))
    ini = (lambda v: initial(p["init"], tr, v)) if p.get("init") else None    # champs d'un calcul voisin ou plus grossier
    U = np.c_[0*pr["U"], 0*pr["U"], pr["U"]]
    champ(cas, "U", liste(ini("U") if ini else U[J]), {**cale, "entree": dict(type="fixedValue", value=liste(U)),
          "sortie": dict(type="inletOutlet", inletValue="uniform (0 0 0)", value="uniform (0 0 1)"), plaque: dict(type="noSlip")})
    champ(cas, "p", liste(ini("p")) if ini else "uniform 0", {**cale, "entree": dict(type="zeroGradient"),
          "sortie": dict(type="fixedValue", value="uniform 0"), plaque: dict(type="zeroGradient")})
    for v in variables(m):
        ref = "uniform (1e-3 0 0 1e-3 0 1e-3)" if v == "R" else "uniform 1e-3"
        pv = pr[CHAMP.get(v, v)]
        ent = dict(type="calculated", value=liste(pv)) if v == "nut" else dict(type="fixedValue", value=liste(pv))
        sor = dict(type="calculated", value="uniform 0") if v == "nut" else dict(type="zeroGradient")
        champ(cas, v, liste(ini(v) if ini else pv[J]), {**cale, "entree": ent, "sortie": sor, plaque: paroi(v, m, ref, loi)})
    proprietes(cas, p)
    tra = p.get("transitoire")
    systeme(cas, p, tra["tfin"] if tra else p["nmax"], sondes=prises(p, tr), transitoire=tra)
    p.update(ncell=nc, ni=tr["ni"], nj=nj, i0=tr["i0"], i1=tr["i1"], j0=j0, base=tr["base"], de=tr["de"], dw=tr["dw"], dp=tr["dp"], f_conduite=pr["f"])
    json.dump(p, open(os.path.join(cas, "parametres.json"), "w"), indent=1)
    open(os.path.join(cas, "cas.foam"), "w").close()


def suivi(cas):
    """Historique des sondes : (itération, pressions)."""
    d = os.path.join(cas, "postProcessing", "sondes"); L = []
    if not os.path.isdir(d):
        return np.zeros((0, 8))
    for t in sorted(os.listdir(d), key=float):
        with open(os.path.join(d, t, "p")) as fh:
            L += [l.split() for l in fh if l[0] != "#"]
    n = max(map(len, L)) if L else 0
    return np.array([l for l in L if len(l) == n], float).reshape(-1, max(n, 1))


def stable(h, tol=(1e-4, 5e-4), fenetre=400):
    """
    Vrai si la pression différentielle (D-D/2, bride) et la perte (-3D à +6D) ne bougent plus sur la fenêtre,
    ou si elles décrivent un petit cycle (moins de 0,1 % sur dp) dont les moyennes, elles, ne bougent plus.
    """
    if len(h) < 20 or h[-1, 0] < h[0, 0] + fenetre:
        return False
    G = lambda w: [w[:, 1] - w[:, 2], w[:, 3] - w[:, 4], w[:, 5] - w[:, 6]]
    w = G(h[h[:, 0] > h[-1, 0] - fenetre]); T = (tol[0], tol[0], tol[1])
    if all(np.ptp(v) < t*abs(v.mean()) for v, t in zip(w, T)):
        return True
    if h[-1, 0] < h[0, 0] + 3*fenetre:
        return False
    k = (h[:, 0] > h[-1, 0] - 2*fenetre) & (h[:, 0] <= h[-1, 0] - fenetre); w0 = G(h[k])
    if all(abs(v.mean()/u.mean() - 1) < 0.5*t and np.ptp(v) < m*abs(v.mean()) for v, u, t, m in zip(w, w0, T, (1e-3, 1e-3, 1e-2))):
        return True
    # battement entretenu de la couche de cisaillement sur les maillages les plus fins : moyennes sur 800 itérations
    if h[-1, 0] < h[0, 0] + 6*fenetre:
        return False
    w = G(h[h[:, 0] > h[-1, 0] - 2*fenetre]); k = (h[:, 0] > h[-1, 0] - 4*fenetre) & (h[:, 0] <= h[-1, 0] - 2*fenetre); w0 = G(h[k])
    return all(abs(v.mean()/u.mean() - 1) < 4*t and np.ptp(v) < m*abs(v.mean()) for v, u, t, m in zip(w, w0, T, (3e-2, 3e-2, 1e-1)))


def lancer(nom):
    cas = os.path.join(CALC, nom); p = json.load(open(os.path.join(cas, "parametres.json"))); t0 = time.time()
    proc = subprocess.Popen(["bash", "-c", FOAM + "exec foamRun > log.foamRun 2>&1"], cwd=cas)
    ctl = os.path.join(cas, "system", "controlDict"); arret = False
    while proc.poll() is None:
        time.sleep(2)
        if arret or p.get("transitoire"):
            continue
        try:
            h = suivi(cas)
        except (OSError, ValueError):
            continue
        if len(h) and h[-1, 0] >= p["nmin"] and stable(h):
            t = open(ctl).read(); ecrire(ctl, t.replace("stopAt          endTime;", "stopAt          writeNow;")); arret = True
    if proc.returncode:
        return proc.returncode
    if p["solveur"] == "compressible":
        import compressible as depouille
    else:
        import depouille
    r = depouille.depouiller(nom); r["converge"] = bool(arret or stable(suivi(cas))); r["duree_s"] = round(time.time() - t0, 1)
    if p.get("transitoire"):
        r = depouille.moyenner(nom, r)
    json.dump(r, open(os.path.join(cas, "resultats.json"), "w"), indent=1)
    print(json.dumps({k: r[k] for k in ("C_DD2", "Ceps_DD2", "dpp1_DD2", "C_bride", "C_coin", "K", "iterations", "converge", "duree_s") if k in r}))
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["creer", "lancer"]); ap.add_argument("nom"); ap.add_argument("params", nargs="?", default="{}")
    ap.add_argument("--np", type=int, default=1)
    a = ap.parse_args()
    if a.action == "creer":
        creer(a.nom, json.loads(a.params))
    else:
        sys.exit(lancer(a.nom))
