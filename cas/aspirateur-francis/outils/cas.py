#!/usr/bin/env python3
"""
cas.py -- fabrique et lance les calculs OpenFOAM 13 de l'étude (module incompressibleFluid).

    python3 cas.py creer  <nom> '<json des paramètres>'
    python3 cas.py lancer <nom> [--np 1]
    python3 cas.py prolonger <nom> --tours 68 [--np 4]      reprend un calcul 3D terminé

Paramètres (json) :
  type     "ercoftac" | "cone" | "flindt2d" | "flindt3d"
  modele   kEpsilon, realizableKE, RNGkEpsilon, kOmegaSST, LRR, SSG, kOmegaSSTSAS, kOmegaSSTDES
  f        facteur de raffinement ; d1 : première maille (m pour ercoftac, rayons de col sinon)
  ...      voir les fonctions creer_*
Chaque calcul est décrit par calculs/<nom>/parametres.json.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import entrees as E                                                   # noqa: E402
import maillage as M                                                  # noqa: E402

RACINE = os.path.dirname(ICI)
MODELE, CALCULS = os.path.join(RACINE, "modele"), os.path.join(RACINE, "calculs")
# Le tas est conservé d'un champ temporaire à l'autre : 10 à 20 % de temps système en moins, mêmes résultats.
TAS = "export MALLOC_MMAP_THRESHOLD_=1073741824 MALLOC_TRIM_THRESHOLD_=4294967296 MALLOC_TOP_PAD_=67108864; "
FOAM = "source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; " + TAS
EPS = ("kEpsilon", "realizableKE", "RNGkEpsilon", "LRR", "SSG")
LES = ("kOmegaSSTDES",)
RSM = ("LRR", "SSG")
DIM = dict(U="0 1 -1 0 0 0 0", p="0 2 -2 0 0 0 0", k="0 2 -2 0 0 0 0", epsilon="0 2 -3 0 0 0 0",
           omega="0 0 -1 0 0 0 0", nut="0 2 -1 0 0 0 0", R="0 2 -2 0 0 0 0")


# ---------------------------------------------------------------------------
def substituer(chemin, table):
    t = open(chemin).read()
    for k, v in table.items():
        t = t.replace(f"@{k}@", str(v))
    reste = re.findall(r"@[A-Z0-9_]+@", t)
    if reste:
        raise SystemExit(f"{chemin} : clés non renseignées {set(reste)}")
    open(chemin, "w").write(t)


def poser(chemin, cle, valeur):
    t = open(chemin).read()
    t, n = re.subn(rf"(?m)^(\s*){cle}\s+[^;]*;", rf"\g<1>{cle:<15s} {valeur};", t, count=1)
    if n != 1:
        raise SystemExit(f"{cle} introuvable dans {chemin}")
    open(chemin, "w").write(t)


def liste(a):
    a = np.asarray(a)
    if a.ndim == 1:
        return f"nonuniform List<scalar> \n{len(a)}\n(\n" + "\n".join("%.10g" % v for v in a) + "\n)"
    typ = {3: "vector", 6: "symmTensor"}[a.shape[1]]
    return (f"nonuniform List<{typ}> \n{len(a)}\n(\n"
            + "\n".join("(" + " ".join("%.10g" % x for x in v) + ")" for v in a) + "\n)")


def uni(v):
    """valeur uniforme (texte) ou champ (tableau)"""
    return liste(v) if isinstance(v, np.ndarray) else f"uniform {v}"


def champ(cas, nom, interne, bords):
    classe = {"U": "volVectorField", "R": "volSymmTensorField"}.get(nom, "volScalarField")
    t = (f"FoamFile\n{{\n    format      ascii;\n    class       {classe};\n    location    \"0\";\n"
         f"    object      {nom};\n}}\n\ndimensions      [{DIM[nom]}];\n\ninternalField   {uni(interne)};\n\n"
         "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n\n")
    for p, d in bords.items():
        t += f"    {p}\n    {{\n" + "".join(f"        {k:<16s}{v};\n" for k, v in d.items()) + "    }\n"
    open(os.path.join(cas, "0", nom), "w").write(t + "}\n")


def ecrire_champs(cas, modele, entree, sorties, parois, kref, nutref, uref, basRe=False, init=None, loi=None):
    """
    entree : dict U (N,3), k (N), nut (N), et R (N,6) facultatif ;
    sorties : {patch: "moyenne" | "nulle" | "ambiance"} ; parois : liste ; buse : voir creer_flindt.
    """
    os.makedirs(os.path.join(cas, "0"), exist_ok=True)
    U, p, k, nut, eps, om, R = ({} for _ in range(7))
    Cmu = 0.09
    for pe, e in entree.items():
        U[pe] = dict(type="fixedValue", value=liste(e["U"]))
        p[pe] = dict(type="zeroGradient")
        k[pe] = dict(type="fixedValue", value=liste(e["k"]))
        eps[pe] = dict(type="fixedValue", value=liste(Cmu*e["k"]**2/e["nut"]))
        om[pe] = dict(type="fixedValue", value=liste(e["k"]/e["nut"]))
        nut[pe] = dict(type="calculated", value="uniform 0")
        Rk = e.get("R")
        if Rk is None:
            Rk = np.zeros((len(e["k"]), 6)); Rk[:, [0, 3, 5]] = (2/3*e["k"])[:, None]
        R[pe] = dict(type="fixedValue", value=liste(Rk))
    io = lambda v: dict(type="inletOutlet", inletValue=f"uniform {v}", value=f"uniform {v}")
    for ps, genre in sorties.items():
        if genre == "ambiance":
            U[ps] = dict(type="pressureInletOutletVelocity", value="uniform (0 0 0)")
            p[ps] = dict(type="entrainmentPressure", p0="uniform 0")
        else:
            U[ps] = dict(type="inletOutlet", inletValue="uniform (0 0 0)", value="uniform (0 0 0)")
            p[ps] = (dict(type="fixedMean", meanValue="0", value="uniform 0") if genre == "moyenne"
                     else dict(type="fixedValue", value="uniform 0"))
        k[ps], eps[ps], om[ps] = io("%.6g" % kref), io("%.6g" % (Cmu*kref**2/nutref)), io("%.6g" % (kref/nutref))
        nut[ps] = dict(type="calculated", value="uniform 0")
        r = "%.6g" % (2/3*kref)
        R[ps] = io(f"({r} 0 0 {r} 0 {r})")
    for pw in parois:
        U[pw] = dict(type="noSlip")
        p[pw] = dict(type="zeroGradient")
        k[pw] = (dict(type="kLowReWallFunction", value="uniform 1e-10") if basRe
                 else dict(type="kqRWallFunction", value="uniform %.6g" % kref))
        eps[pw] = dict(type="epsilonWallFunction", value="uniform %.6g" % (Cmu*kref**2/nutref))
        om[pw] = dict(type="omegaWallFunction", value="uniform %.6g" % (kref/nutref))
        nut[pw] = dict(type="nutkWallFunction", value="uniform 0")
        if loi == "spalding":                   # loi continue de la sous-couche à la zone logarithmique
            nut[pw] = dict(type="nutUSpaldingWallFunction", value="uniform 0")
            om[pw] = dict(om[pw], blended="true")
        r = "%.6g" % (2/3*kref)
        R[pw] = dict(type="kqRWallFunction", value=f"uniform ({r} 0 0 {r} 0 {r})")
    i = init or {}
    champ(cas, "U", i.get("U", "(%.6g %.6g %.6g)" % tuple(uref)), U)
    champ(cas, "p", i.get("p", "0"), p)
    champ(cas, "nut", i.get("nut", "%.6g" % nutref), nut)
    champ(cas, "k", i.get("k", "%.6g" % kref), k)
    if modele in EPS:
        champ(cas, "epsilon", i.get("epsilon", "%.6g" % (Cmu*kref**2/nutref)), eps)
    else:
        champ(cas, "omega", i.get("omega", "%.6g" % (kref/nutref)), om)
    if modele in RSM:
        r = "%.6g" % (2/3*kref)
        champ(cas, "R", f"({r} 0 0 {r} 0 {r})", R)


def transport(modele, opts=""):
    """dictionnaire constant/momentumTransport"""
    if modele == "laminar":
        return "simulationType laminar;\n"
    if modele in LES:
        return ("simulationType LES;\n\nLES\n{\n    model           %s;\n    turbulence      on;\n"
                "    delta           cubeRootVol;\n    cubeRootVolCoeffs\n    {\n        deltaCoeff      1;\n    }\n%s}\n"
                % (modele, opts))
    sas = ("    delta           cubeRootVol;\n    cubeRootVolCoeffs\n    {\n        deltaCoeff      1;\n    }\n"
           if modele == "kOmegaSSTSAS" else "")
    return f"simulationType RAS;\n\nRAS\n{{\n    model           {modele};\n    turbulence      on;\n{sas}{opts}}}\n"


def preparer(nom, gabarit, table, modele, opts=""):
    cas = os.path.join(CALCULS, nom)
    shutil.rmtree(cas, ignore_errors=True)
    shutil.copytree(os.path.join(MODELE, gabarit), cas)
    for racine, _, fichiers in os.walk(cas):
        for f in fichiers:
            substituer(os.path.join(racine, f), table)
    with open(os.path.join(cas, "constant", "momentumTransport"), "w") as fh:
        fh.write("FoamFile\n{\n    format      ascii;\n    class       dictionary;\n"
                 "    object      momentumTransport;\n}\n\n" + transport(modele, opts))
    return cas


# ---------------------------------------------------------------------------
#  fabriques
# ---------------------------------------------------------------------------
def init_copie(nom2d):
    """Dernier état d'un calcul 2D fait sur le même maillage (départ d'un autre modèle de turbulence)."""
    import foam as F
    cas = os.path.join(CALCULS, nom2d); d = os.path.join(cas, F.instants(cas)[-1]); n = F.params(nom2d)["mailles"]
    ch = {c: np.array(F.lire(os.path.join(d, c), n=n)) for c in ("U", "p", "k", "nut")}
    ch["nut"] = np.maximum(ch["nut"], 1e-7)
    ch["omega"], ch["epsilon"] = ch["k"]/ch["nut"], 0.09*ch["k"]**2/ch["nut"]
    return ch


def creer_ercoftac(nom, modele="kOmegaSST", f=1.0, d1=1.6e-3, rejet=True, nr=None, rnut=14.5, niter=4000,
                   relax=0.7, swirl=1.0, depuis=None, loi=None, coeffs=None):
    """
    coeffs : coefficients du modèle de turbulence à modifier, par exemple {"b1": 0} pour le SST.

    Ils sont écrits directement dans RAS, et pas dans <modele>Coeffs : dans OpenFOAM 13, le SST lit ses
    coefficients dans le constructeur de sa classe de base (kOmegaSSTBase), où type() vaut encore "RAS". Le bloc
    kOmegaSSTCoeffs est donc ignoré sans message, et les valeurs par défaut s'appliquent.
    """
    e = E.ErcoftacEntree(rnut)
    opts = "".join("    %-15s %g;\n" % kv for kv in coeffs.items()) if coeffs else ""
    cas = preparer(nom, "stationnaire", dict(NU="%.8g" % e.NU, NITER=niter, RELAXU=relax, RELAXT=relax,
                                             PATCHES="entree", NPROC=1, RESU="3e-5", REST="5e-5"), modele, opts)
    info = M.ercoftac(cas, f=f, d1=d1, rejet=rejet, nr=nr)
    r = info["bords"]["entree"]["centres"][:, 0]
    U, W = e.vitesse(r); k, nut = e.turbulence(r); W = W*swirl
    ent = dict(U=np.c_[0*U, W, U], k=k, nut=nut)
    if modele in RSM:                                       # contraintes de Boussinesq cohérentes
        h = 1e-5
        dU = (e.vitesse(r + h)[0] - e.vitesse(r - h)[0])/(2*h)
        w = lambda x: swirl*e.vitesse(x)[1]/np.maximum(x, 1e-9)
        dW = r*(w(r + h) - w(r - h))/(2*h)
        Rk = np.zeros((len(r), 6)); Rk[:, [0, 3, 5]] = (2/3*k)[:, None]
        Rk[:, 1], Rk[:, 2] = -nut*dW, -nut*dU               # xy = r-theta, xz = r-z
        ent["R"] = Rk
    basRe = d1 < 2e-4
    s = dict(sortie="nulle", ambiance="ambiance") if rejet else dict(sortie="moyenne")
    ecrire_champs(cas, modele, dict(entree=ent), s, ["paroi"], 0.05, 14.5*e.NU, (0, 0, 8.0 if not rejet else 0.5), basRe,
                  init=init_copie(depuis) if depuis else None, loi=loi)
    return cas, dict(mailles=info["n"], nr=info["nr"], nz=info["nz"], xs=info["xs"], Rs=info["Rs"])


def creer_cone(nom, phi=0.37, modele="kOmegaSST", f=1.0, d1=0.004, aval="flindt", demi_angle=8.5, L=M.ZCONE - M.ZS1,
               swirl=1.0, point=None, niter=5000, relax=0.7, Laval=4.0):
    e = E.TroisTourbillons(phi, point=point, swirl=swirl)
    cas = preparer(nom, "stationnaire", dict(NU="%.8g" % E.NU_EAU, NITER=niter, RELAXU=relax, RELAXT=relax,
                                             PATCHES="entree", NPROC=1, RESU="3e-5", REST="5e-5"), modele)
    info = M.cone(cas, demi_angle=demi_angle, L=L, f=f, d1=d1, aval=aval, Laval=Laval)
    r = info["bords"]["entree"]["centres"][:, 0]
    vz, _, vt = e.vitesse(r); k, nut = e.turbulence(r)
    vr = vz*r/info["R1"]*np.tan(np.radians(8.5 if aval == "flindt" else demi_angle))     # écoulement conique à l'entrée
    ecrire_champs(cas, modele, dict(entree=dict(U=np.c_[vr, vt, vz], k=k, nut=nut)), dict(sortie="moyenne"), ["paroi"],
                  float(np.mean(k)), 110*E.NU_EAU, (0, 0, float(vz.mean())*0.8), basRe=d1 < 1e-3)
    np.savez(os.path.join(cas, "constant", "nappe.npz"), z=info["z"], R=info["R"])
    return cas, dict(mailles=info["n"], S=e.swirl(), phi=e.phi)


def _entree_roue(info, dim, n=E.N_PL, phi=None):
    e = E.SortieRoue(phi)
    c = info["bords"]["entree"]["centres"]
    r = np.hypot(c[:, 0], c[:, 1]); a = info["bords"]["entree"]["aires"]
    vz, vr, vt = e.vitesse(r, n); k, nut = e.turbulence(r, n)
    ct, st = c[:, 0]/r, c[:, 1]/r
    U = np.c_[vr*ct - vt*st, vr*st + vt*ct, vz]
    # recalage du débit discret (facettes planes d'une surface courbe)
    Q = -np.einsum("ij,ij->", U, a)*(72 if dim == 2 else 1)
    Qc = e.phi*2*np.pi*n*E.RCOL*np.pi*E.RCOL**2
    vm = np.c_[vr*ct, vr*st, vz]*(Qc/Q)
    return dict(U=vm + np.c_[-vt*st, vt*ct, 0*vt], k=k, nut=nut), Qc/Q, e


BUSE = """
// Pression à la buse du moyeu : charge nécessaire au jet
pBuse
{
    $pEntree;
    patch           buse;
}
"""


def init_2d(nom2d, centres, eps=0.04):
    """
    Solution axisymétrique nom2d étendue à 3D. L'axe du tourbillon est décalé de eps rayons de
    col suivant une hélice : amorce de l'instabilité, qui partirait sinon du seul bruit d'arrondi.
    """
    import exploitation as X
    c = X.Flindt2D(nom2d); R = E.RCOL
    z = centres[:, 2]/R
    amp = eps*np.clip((z - M.C_[0])/0.5, 0, 1)*np.exp(-np.maximum(z - 2.7, 0))
    x, y = centres[:, 0]/R - amp*np.cos(2.0*z), centres[:, 1]/R - amp*np.sin(2.0*z)
    r = np.hypot(x, y)
    from scipy.spatial import cKDTree
    d, i = cKDTree(c.c).query(np.c_[z, r], k=4)
    w = 1/np.maximum(d, 1e-6)**2; w /= w.sum(1)[:, None]
    g = lambda F_: (F_[i]*w).sum(1)
    uz, ur, ut, k, nut = g(c.Uz), g(c.Ur), g(c.Ut), g(c.k), g(c.nut)
    rr = np.maximum(r, 1e-9); s = np.minimum(r/0.02, 1)              # régularité sur l'axe
    cx, cy = x/rr, y/rr
    k, nut = np.maximum(k, 1e-6), np.maximum(nut, 1e-7)
    return dict(U=np.c_[s*(ur*cx - ut*cy), s*(ur*cy + ut*cx), uz], p=g(c.P), k=k, nut=nut, omega=k/nut, epsilon=0.09*k**2/nut)


def init_3d(nom3d, centres):
    """Dernier instant d'un calcul 3D, recopié (même maillage) ou interpolé (6 plus proches mailles)."""
    import foam as F
    cas = os.path.join(CALCULS, nom3d); d = os.path.join(cas, F.instants(cas)[-1])
    src = np.load(os.path.join(cas, "constant", "centres.npy")); n = len(src)
    ch = {c: np.array(F.lire(os.path.join(d, c), n=n)) for c in ("U", "p", "k", "nut")}
    for c in ("omega", "epsilon"):
        if os.path.exists(os.path.join(d, c)):
            ch[c] = np.array(F.lire(os.path.join(d, c), n=n))
    if "omega" not in ch:
        ch["omega"] = ch["epsilon"]/(0.09*ch["k"])
    if "epsilon" not in ch:
        ch["epsilon"] = 0.09*ch["k"]*ch["omega"]
    if n == len(centres) and np.allclose(src, centres, atol=1e-9):
        return ch
    from scipy.spatial import cKDTree
    e, i = cKDTree(src).query(centres, k=6, workers=4)
    w = 1/np.maximum(e, 1e-9)**2; w /= w.sum(1)[:, None]
    return {c: np.einsum("ij...,ij->i...", a[i], w) for c, a in ch.items()}


def creer_flindt(nom, dim, modele="kOmegaSST", f=1.0, d1=0.004, jet=0.0, rjet=None, niter=8000, relax=0.7,
                 tours=60.0, pas_deg=4.0, depuis=None, depuis2d=None, t_moy=None, phi=None, ncoeurs=4, nouter=1, schemaU=None,
                 images=48, opts=""):
    """
    jet : débit injecté par la buse du moyeu, en fraction du débit de la turbine ; rjet : son rayon (rayons de col).
    3D : tours = durée en tours de roue, pas_deg = pas de temps en degrés de rotation de la roue.
    depuis : reprise du dernier instant d'un calcul 3D ; depuis2d : départ de la solution axisymétrique.
    """
    Tn = 1/E.N_PL
    if dim == 2:
        cas = preparer(nom, "stationnaire", dict(NU="%.8g" % E.NU_EAU, NITER=niter, RELAXU=relax, RELAXT=relax,
                                                 PATCHES="entree", NPROC=1, RESU="1e-5", REST="2e-5"), modele, opts)
    else:
        dt = pas_deg/360*Tn
        n = round(tours*Tn/dt)
        t_moy = 0.4*tours if t_moy is None else t_moy
        R = E.RCOL
        rp = M.paroi_flindt()
        pts = lambda z, e=0.0: "\n".join("                (%.6f %.6f %.6f)" % ((rp(z) - e)*R*np.cos(a), (rp(z) - e)*R*np.sin(a), z*R)
                                         for a in np.radians((1.5, 91.5, 181.5, 271.5)))
        axe = "\n".join("                (%.6f 0.0005 %.6f)" % (x*R, z*R) for z, x in
                        ((0.8, 0.0), (M.ZS1, 0.0), (M.ZS1, 0.35), (M.ZS2, 0.0), (M.ZS2, 0.5), (2.7, 0.6)))
        cas = preparer(nom, "instationnaire", dict(
            NU="%.8g" % E.NU_EAU, DT="%.10g" % dt, FIN="%.10g" % (n*dt), NPROC=ncoeurs, NOUTER=nouter,
            TMOY="%.10g" % (t_moy*Tn), NIMG=max(1, round(Tn/0.30/dt/images)), SONDES_HAUT=pts(1.50, 0.004), SONDES_BAS=pts(2.42, 0.004),
            SONDES_AXE=axe, ZS1="%.6f" % (M.ZS1*R), ZS2="%.6f" % (M.ZS2*R), ZC="%.6f" % (M.ZCONE*R),
            T3D="%.10g" % ((n - round(1.02*Tn/0.30/dt))*dt), N3D=max(1, round(Tn/0.30/dt/24)),
            BUSE=BUSE if rjet else "",
            SCHEMAU=schemaU or "Gauss LUST grad(U)"), modele, opts)
    info = M.flindt(cas, dim=dim, f=f, d1=d1, rjet=rjet)
    ent, rap, e = _entree_roue(info, dim, phi=phi)
    entrees = dict(entree=ent)
    parois = ["paroi", "moyeu"]
    Q = e.phi*2*np.pi*E.N_PL*E.RCOL*np.pi*E.RCOL**2
    vjet = 0.0
    if rjet:
        b = info["bords"]["buse"]; A = np.linalg.norm(b["aires"], axis=1).sum()*(72 if dim == 2 else 1)
        vjet = jet*Q/A
        nb = len(b["centres"]); kb = 1.5*(0.05*max(vjet, 0.5))**2
        entrees["buse"] = dict(U=np.tile([0, 0, vjet], (nb, 1)), k=np.full(nb, kb), nut=np.full(nb, 110*E.NU_EAU))
    ini = init_3d(depuis, info["centres"]) if depuis else init_2d(depuis2d, info["centres"]) if depuis2d else None
    ecrire_champs(cas, modele, entrees, dict(sortie="moyenne"), parois, float(ent["k"].mean()), 110*E.NU_EAU, (0, 0, 2.5), init=ini)
    meta = dict(mailles=info["n"], recalage_debit=rap, Q=Q, vjet=vjet, Tn=Tn)
    if dim == 3:
        meta.update(dt=dt, npas=n, t_moy_tours=t_moy)
        np.save(os.path.join(cas, "constant", "centres.npy"), info["centres"])
    return cas, meta


def creer(nom, p):
    q = dict(p); t = q.pop("type")
    if t == "ercoftac":
        cas, m = creer_ercoftac(nom, **q)
    elif t == "cone":
        cas, m = creer_cone(nom, **q)
    elif t in ("flindt2d", "flindt3d"):
        cas, m = creer_flindt(nom, 2 if t == "flindt2d" else 3, **q)
    else:
        raise SystemExit(f"type inconnu : {t}")
    p = dict(p, nom=nom, **{k: v for k, v in m.items() if k not in p})
    json.dump(p, open(os.path.join(cas, "parametres.json"), "w"), indent=1, ensure_ascii=False,
              default=lambda x: float(x))
    print(nom, "créé :", m)
    return cas


def lancer(nom, np_=1):
    cas = os.path.join(CALCULS, nom)
    if np_ > 1:
        poser(os.path.join(cas, "system", "decomposeParDict"), "numberOfSubdomains", np_)
        cmd = (f"decomposePar -force > log.decomposePar 2>&1 && nice -n 10 mpirun -np {np_} --bind-to none foamRun -parallel "
               "> log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1")
    else:
        cmd = "nice -n 10 foamRun > log.foamRun 2>&1"
    return subprocess.run(["bash", "-c", FOAM + f"cd '{cas}' && {cmd}"]).returncode


def prolonger(nom, tours, np_):
    """Reprend un calcul 3D terminé, depuis son dernier instant, jusqu'à `tours` tours : journal, sondes et coupes s'ajoutent."""
    cas = os.path.join(CALCULS, nom); f = os.path.join(cas, "parametres.json"); p = json.load(open(f))
    if not termine(nom) or tours <= p["tours"]:
        raise SystemExit(f"{nom} : rien à prolonger (fini : {termine(nom)}, {p['tours']} tours)")
    fin = "%.10g" % (tours*p["Tn"])
    for k in ("endTime", "writeInterval"):                             # un seul instant complet écrit, à la fin
        poser(os.path.join(cas, "system", "controlDict"), k, fin)
    g = os.path.join(cas, "system", "fonctions"); s = open(g).read()   # pression 3D : seulement la dernière période
    s, n = re.subn(r"(writeObjects;.*?startTime\s+)[^;]*;", lambda m: m.group(1) + "%.6g;" % (float(fin) - 0.272), s, count=1, flags=re.S)
    if n != 1:
        raise SystemExit(f"writeObjects introuvable dans {g}")
    open(g, "w").write(s)
    cmd = (f"nice -n 10 mpirun -np {np_} --bind-to none foamRun -parallel >> log.foamRun 2>&1 && "
           "reconstructPar -latestTime >> log.reconstructPar 2>&1")
    r = subprocess.run(["bash", "-c", FOAM + f"cd '{cas}' && {cmd}"]).returncode
    if r == 0 and termine(nom):
        p["tours"], p["npas"] = tours, round(tours*p["Tn"]/p["dt"]); json.dump(p, open(f, "w"), indent=1)
    return r


def termine(nom, params=None):
    cas = os.path.join(CALCULS, nom)
    try:
        if "\nEnd" not in open(os.path.join(cas, "log.foamRun")).read()[-3000:]:
            return False
        if params is not None:
            d = json.load(open(os.path.join(cas, "parametres.json")))
            return all(d.get(k) == v for k, v in params.items())
        return True
    except OSError:
        return False


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["creer", "lancer", "prolonger"]); ap.add_argument("nom"); ap.add_argument("params", nargs="?")
    ap.add_argument("--np", type=int, default=1); ap.add_argument("--tours", type=float)
    a = ap.parse_args()
    if a.action == "creer":
        creer(a.nom, json.loads(a.params))
    elif a.action == "prolonger":
        sys.exit(prolonger(a.nom, a.tours, a.np))
    else:
        sys.exit(lancer(a.nom, a.np))
