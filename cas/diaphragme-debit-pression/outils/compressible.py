#!/usr/bin/env python3
"""
compressible.py -- diaphragme parcouru par de l'air (gaz parfait), même treillis que l'incompressible.

La géométrie reste en variables réduites (D = 1) : on garde la vitesse, la pression et la température
réelles et on multiplie la viscosité par 1/D_reel, ce qui conserve à la fois Reynolds et Mach.
Le débit est déduit de la détente visée par l'ISO 5167-2 ; il suffit qu'il soit approché, puisque le
facteur de détente est calculé avec le débit et la pression différentielle réellement obtenus.
"""
import json
import os
import shutil
import sys

import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import cas as K                                                       # noqa: E402
import maillage as M                                                  # noqa: E402
import reference as R                                                 # noqa: E402

CP, W, PR, MU = 1004.5, 28.9647, 0.71, 1.82e-5
RG = 8314.462/W; KAPPA = CP/(CP - RG)
P1, T1 = 101325.0, 293.15


def point(beta, dpp1, D=R.D_NIST):
    """Point de fonctionnement approché : (V en conduite, Re_D, pression de sortie visée)."""
    dp = dpp1*P1; rho = P1/(RG*T1); C = 0.605
    for _ in range(30):
        V = C*R.detente(beta, dpp1, KAPPA)*beta**2/np.sqrt(1 - beta**4)*np.sqrt(2*dp/rho); Re = rho*V*D/MU
        C = float(R.rhg(beta, Re, "DD2"))
    return float(V), float(Re), float(P1 - dp*R.perte_iso(beta, C)[0])


def creer(nom, p):
    cas = os.path.join(K.CALC, nom); shutil.rmtree(cas, ignore_errors=True)
    V, Re, pout = point(p["beta"], p["dpp1"]); p["Re"] = Re
    tr = M.treillis(p); nc = M.ecrire(cas, tr, p["angle"]); pr = K.conduite(p, tr["P"][0, :, 1])
    rho = P1/(RG*T1); plaque = '"(paroi|face_amont|alesage|face_aval)"'
    cale = dict(avant=dict(type="wedge"), arriere=dict(type="wedge")); T = lambda v: K.transferer(p["init"], tr, v)
    U = np.c_[0*pr["U"], 0*pr["U"], pr["U"]]*V
    ps = json.load(open(os.path.join(K.CALC, p["init"], "parametres.json"))); comp = ps.get("solveur") == "compressible"
    if comp:                                                           # reprise d'un point compressible voisin
        s = V/ps["V"]; Ui, ki, oi, Ti = T("U")*s, T("k")*s**2, T("omega")*s, T("T"); pi = pout + (T("p") - ps["pout"])*p["dpp1"]/ps["dpp1"]
    else:                                                              # reprise du calcul incompressible
        Ui, ki, oi, Ti = T("U")*V, T("k")*V**2, T("omega")*V, np.full(nc, T1); pi = pout + rho*V**2*T("p")
    pi = np.maximum(pi, 0.35*P1); nut = ki/np.maximum(oi, 1e-9)
    K.DIM["p"] = "[1 -1 -2 0 0 0 0]"
    K.champ(cas, "p", K.liste(pi), {**cale, "entree": dict(type="zeroGradient"), "sortie": dict(type="fixedValue", value=f"uniform {pout:.8g}"), plaque: dict(type="zeroGradient")})
    K.DIM["p"] = "[0 2 -2 0 0 0 0]"
    K.champ(cas, "T", K.liste(Ti), {**cale, "entree": dict(type="fixedValue", value=f"uniform {T1}"),
            "sortie": dict(type="inletOutlet", inletValue=f"uniform {T1}", value=f"uniform {T1}"), plaque: dict(type="zeroGradient")})
    entree = dict(type="fixedValue", value=K.liste(U))
    if p.get("debit_impose"):                                          # débit massique imposé, même profil : sans quoi le débit entrant croît
        r = tr["P"][0, :, 1]; ra, rb = r[:-1], r[1:]                   # avec la pression amont, et la plus grande plaque oscille sans converger
        rc = 2/3*(ra**2 + ra*rb + rb**2)/(ra + rb); A = 0.5*np.sin(np.radians(p["angle"]))*(rb**2 - ra**2); y = (0.5 - rc)/(0.5 - rc.min()); o = np.argsort(y)
        tab = " ".join(f"({a:.8g} {b:.8g})" for a, b in zip(np.r_[0.0, y[o]], np.r_[0.0, pr["U"][o]]))
        entree = dict(type="flowRateInletVelocity", massFlowRate=f"{rho*V*float(np.sum(pr['U']*A)):.10g}", profile=f"table ({tab})", rho="rho", rhoInlet=f"{rho:.8g}", value=K.liste(U))
    K.champ(cas, "U", K.liste(Ui), {**cale, "entree": entree,
            "sortie": dict(type="inletOutlet", inletValue="uniform (0 0 0)", value=f"uniform (0 0 {V:.8g})"), plaque: dict(type="noSlip")})
    K.champ(cas, "k", K.liste(ki), {**cale, "entree": dict(type="fixedValue", value=K.liste(pr["k"]*V**2)), "sortie": dict(type="zeroGradient"),
            plaque: dict(type="fixedValue", value="uniform 1e-12")})
    K.champ(cas, "omega", K.liste(oi), {**cale, "entree": dict(type="fixedValue", value=K.liste(pr["omega"]*V)), "sortie": dict(type="zeroGradient"),
            plaque: dict(type="omegaWallFunction", value="uniform 1")})
    K.champ(cas, "nut", K.liste(nut), {**cale, "entree": dict(type="calculated", value=K.liste(pr["nut"]*V)), "sortie": dict(type="calculated", value="uniform 0"),
            plaque: dict(type="nutLowReWallFunction", value="uniform 0")})
    K.champ(cas, "alphat", "uniform 0", {**cale, "entree": dict(type="calculated", value="uniform 0"), "sortie": dict(type="calculated", value="uniform 0"),
            plaque: dict(type="calculated", value="uniform 0")})
    mu = MU/R.D_NIST                                                   # viscosité remise à l'échelle D = 1
    K.ecrire(os.path.join(cas, "constant", "physicalProperties"), K.tete("dictionary", "physicalProperties", "constant") + f"""thermoType
{{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie {{ molWeight {W}; }}
    thermodynamics {{ Cp {CP}; hf 0; }}
    transport {{ mu {mu:.10g}; Pr {PR}; }}
}}
""")
    K.ecrire(os.path.join(cas, "constant", "momentumTransport"), K.tete("dictionary", "momentumTransport", "constant")
             + f"simulationType  RAS;\nRAS\n{{\n    model           {p['modele']};\n    turbulence      on;\n}}\n")
    K.systeme(cas, p, p["nmax"], sondes=K.prises(p, tr))
    f = os.path.join(cas, "system", "controlDict"); s = open(f).read().replace("incompressibleFluid", "fluid"); K.ecrire(f, s)
    f = os.path.join(cas, "system", "fvSchemes"); s = open(f).read()
    s = s.replace("    div(R)          Gauss linear;\n", "    div(phi,h)      Gauss linearUpwind default;\n    div(phi,K)      Gauss linearUpwind default;\n"
                  "    div(phid,p)     Gauss limitedLinear 1;\n    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n")
    s = s.replace("default steadyState", "default localEuler").replace("bounded Gauss", "Gauss"); K.ecrire(f, s)
    # Marche en pas de temps local. L'algorithme stationnaire transsonique ne convient pas ici : il relaxe la matrice
    # de pression même avec un facteur 1, et perd alors de la masse dans les mailles minces de paroi.
    K.ecrire(os.path.join(cas, "system", "fvSolution"), K.tete("dictionary", "fvSolution", "system") + """solvers
{
    "p.*" { solver GAMG; smoother DILUGaussSeidel; tolerance 1e-10; relTol 0.05; }
    "(U|k|omega|h).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0.1; minIter 1; }
    "rho.*" { solver diagonal; }
}
PIMPLE
{
    nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0;
    transonic TRANSSONIQUE; consistent yes;
    maxCo 10; maxDeltaT 1; rDeltaTSmoothingCoeff 0.1; rDeltaTDampingCoeff 1;
}
relaxationFactors
{
    equations { U 0.7; h 0.7; p 1; "(k|omega)" 0.7; }
}
""".replace("TRANSSONIQUE", "yes" if p.get("transsonique", True) else "no")
       .replace("smoother DILUGaussSeidel", "smoother DILUGaussSeidel" if p.get("transsonique", True) else "smoother DICGaussSeidel").replace("maxCo 10;", f"maxCo {p.get('maxCo', 10):g};").replace("U 0.7; h 0.7;", f"U {p.get('relax', 0.7):g}; h {p.get('relax', 0.7):g};")
       .replace('"(k|omega)" 0.7;', f'"(k|omega)" {p.get("relax", 0.7):g};'))   # réglages plus prudents possibles (grand trou)
    p.update(V=V, pout=pout, ncell=nc, ni=tr["ni"], nj=tr["nj"], i0=tr["i0"], i1=tr["i1"], j0=tr["j0"], base=tr["base"], de=tr["de"], dw=tr["dw"], dp=tr["dp"], f_conduite=pr["f"])
    json.dump(p, open(os.path.join(cas, "parametres.json"), "w"), indent=1); open(os.path.join(cas, "cas.foam"), "w").close()


def depouiller(nom):
    """C.eps aux trois jeux de prises ; débit = flux massique d'entrée, rho1 à la prise amont."""
    import depouille as Dp
    c = Dp.Champs(nom); p, tr = c.p, c.tr; b = p["beta"]; E = p.get("E", p["e"]); i0, i1 = tr["i0"], tr["i1"]
    P, T = c.lire("p"), c.lire("T"); W, Vr = c.vitesse(); xw = c.x[:, -1]
    pa = lambda x: float(np.interp(x, xw[:i0], P[:i0, -1])); pv = lambda x: float(np.interp(x, xw[i1:], P[i1:, -1]))
    rho = P/(RG*T); rn = 0.5*(tr["P"][:-1, :, 1] + tr["P"][1:, :, 1]); A = np.pi*(rn[:, 1:]**2 - rn[:, :-1]**2)
    G = np.nansum(rho*W*A, axis=1)/(np.pi/4); G0 = float(np.interp(-2.5, c.x[:, 0], G))
    out = dict(nom=nom, Re=G0*R.D_NIST/MU, beta=b, modele=p["modele"], ncell=p["ncell"], V=p["V"], G=G0,
               ecart_debit=float(np.nanmax(np.abs(G/G0 - 1))), p1=pa(-1.0), Mach_max=float(np.nanmax(np.hypot(W, Vr)/np.sqrt(KAPPA*RG*T))))
    for k, (x1, x2) in dict(DD2=(-1.0, 0.5), bride=(-Dp.BRIDE, E + Dp.BRIDE), coin=(-1e-9, E + 1e-9)).items():
        p1, p2 = pa(x1), pv(x2); t1 = float(np.interp(x1, xw[:i0], T[:i0, -1])); r1 = p1/(RG*t1)
        out["dp_" + k], out["dpp1_" + k], out["Ceps_" + k] = p1 - p2, 1 - p2/p1, G0*np.sqrt(1 - b**4)/(b**2*np.sqrt(2*r1*(p1 - p2)))
    h = K.suivi(c.cas)
    if p.get("debit_impose") and len(h) > 200:                         # oscillation de pseudo-temps entretenue : moyenne des sondes sur
        w = h[h[:, 0] > 0.5*h[-1, 0]]                                  # la seconde moitié du calcul (plusieurs cycles)
        for k, (i, j) in dict(DD2=(1, 2), bride=(3, 4)).items():
            v = w[:, i] - w[:, j]; p1 = float(w[:, i].mean()); r1 = p1/(RG*float(np.interp(-1.0 if k == "DD2" else -Dp.BRIDE, xw[:i0], T[:i0, -1])))
            q0 = float(v.mean())/out["dp_" + k]; out["cycle_" + k] = float(np.ptp(v)/v.mean()); out["dp_" + k], out["dpp1_" + k] = float(v.mean()), float(v.mean())/p1
            out["Ceps_" + k] = G0*np.sqrt(1 - b**4)/(b**2*np.sqrt(2*r1*float(v.mean())))
            if k == "bride":                                           # l'angle suit la bride
                out["dp_coin"] *= q0; out["Ceps_coin"] /= np.sqrt(q0); out["dpp1_coin"] *= q0
        out["moyenne_sondes"] = [float(w[0, 0]), float(w[-1, 0])]
    f = p["f_conduite"]; xf = 0.8*p["Lav"]; q = G0**2/2
    out["perte"] = pa(-2.5) - pv(xf)
    n, tcpu, res = Dp.iterations(c.cas); out.update(iterations=n, cpu_s=tcpu, residus=res)
    return out


if __name__ == "__main__":
    for x in (0.01, 0.05, 0.1, 0.2, 0.3, 0.4):
        print(x, "V %.2f m/s  Re %.3g  pout %.0f" % point(0.49468, x))
