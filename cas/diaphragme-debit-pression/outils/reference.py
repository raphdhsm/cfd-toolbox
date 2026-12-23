#!/usr/bin/env python3
"""
reference.py -- références de comparaison : ISO 5167-2 (Reader-Harris/Gallagher), mesures NIST TN 1264,
limite rampante de Sampson, perte de charge d'Idelchik.
"""
import os
import numpy as np

DONNEES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "donnees")
POUCE, LIVRE, PSI = 0.0254, 0.45359237, 6894.757
D_NIST = 4.0420*POUCE
PRISES = dict(coin=(0.0, 0.0), DD2=(1.0, 0.47), bride=(25.4e-3/D_NIST, 25.4e-3/D_NIST))


def rhg(beta, Re, prise="DD2", D=D_NIST):
    """Coefficient de décharge de l'ISO 5167-2 (équation de Reader-Harris/Gallagher, 1998). D en mètres."""
    b, Re = np.asarray(beta, float), np.asarray(Re, float)
    L1, L2 = PRISES[prise] if isinstance(prise, str) else prise
    A = (19000*b/Re)**0.8; M2 = 2*L2/(1 - b)
    C = (0.5961 + 0.0261*b**2 - 0.216*b**8 + 0.000521*(1e6*b/Re)**0.7 + (0.0188 + 0.0063*A)*b**3.5*(1e6/Re)**0.3
         + (0.043 + 0.080*np.exp(-10*L1) - 0.123*np.exp(-7*L1))*(1 - 0.11*A)*b**4/(1 - b**4)
         - 0.031*(M2 - 0.8*M2**1.1)*b**1.3)
    if D < 0.07112:
        C = C + 0.011*(0.75 - b)*(2.8 - D/0.0254)
    return C


def u_iso(beta, Re):
    """Incertitude relative élargie (95 %) sur C, en %, d'après l'ISO 5167-2."""
    b = np.asarray(beta, float)
    u = np.where(b < 0.2, 0.7 - b, np.where(b <= 0.6, 0.5, 1.667*b - 0.5))
    return np.where((b > 0.5) & (np.asarray(Re) < 1e4), u + 0.5, u)


def re_min_iso(beta):
    return np.where(np.asarray(beta) <= 0.56, 5000.0, 16000*np.asarray(beta)**2)


def detente(beta, dp_p1, kappa=1.4):
    """Facteur de détente de l'ISO 5167-2 (p2/p1 >= 0,75)."""
    b = np.asarray(beta, float)
    return 1 - (0.351 + 0.256*b**4 + 0.93*b**8)*(1 - (1 - np.asarray(dp_p1))**(1/kappa))


def perte_iso(beta, C):
    """(perte / pression différentielle, K rapporté à la vitesse en conduite) de l'ISO 5167-2."""
    b = np.asarray(beta, float); a = np.sqrt(1 - b**4*(1 - C**2))
    return (a - C*b**2)/(a + C*b**2), (a/(C*b**2) - 1)**2


def idelchik(beta):
    """Diaphragme mince à arête vive, haut Reynolds (Idel'cik) : K rapporté à la vitesse en conduite."""
    b2 = np.asarray(beta, float)**2
    return ((1 + 0.707*np.sqrt(1 - b2) - b2)/b2)**2


def dp_reduit(beta, C):
    """Pression différentielle réduite dp/(rho V^2)."""
    b = np.asarray(beta, float)
    return (1 - b**4)/(2*C**2*b**4)


def eau(T):
    """(masse volumique, viscosité dynamique) de l'eau à la température T (degC), 1 bar : Kell (1975), Kestin et al. (1978)."""
    T = np.asarray(T, float)
    rho = (999.83952 + 16.945176*T - 7.9870401e-3*T**2 - 46.170461e-6*T**3 + 105.56302e-9*T**4 - 280.54253e-12*T**5)/(1 + 16.879850e-3*T)
    mu20 = 1.002e-3; d = 20 - T
    mu = mu20*10**(d/(T + 96)*(1.2364 - 1.37e-3*d + 5.7e-6*d**2))
    return rho, mu


def nist():
    """Mesures NIST : tableau structuré avec les grandeurs SI et les grandeurs recalculées."""
    L = [l.strip().split(",") for l in open(os.path.join(DONNEES, "nist_tn1264_PE5.csv")) if l[0] != "#"]
    pl = np.array([l[0] for l in L]); a = np.array([[float(x) for x in l[1:]] for l in L])
    d, T, q, dph, dpb, Ch, Cb, Re = a[:, 0]*POUCE, a[:, 2], a[:, 3]*LIVRE, a[:, 4]*PSI, a[:, 5]*PSI, a[:, 6], a[:, 7], a[:, 8]
    b = d/D_NIST; rho, mu = eau(T); dp = 0.5*(dph + dpb)
    Cc = q*np.sqrt(1 - b**4)/(np.pi/4*d**2*np.sqrt(2*rho*dp)); Rc = 4*q/(np.pi*D_NIST*mu)
    return dict(plaque=pl, beta=b, T=T, qm=q, dp=dp, C=0.5*(Ch + Cb), Re=Re, rho=rho, mu=mu, C_recalcule=Cc, Re_recalcule=Rc)


if __name__ == "__main__":
    n = nist(); eC, eR = 100*(n["C_recalcule"]/n["C"] - 1), 100*(n["Re_recalcule"]/n["Re"] - 1)
    print(f"{len(n['C'])} essais ; C recalculé/lu : max {np.abs(eC).max():.3f} %, moyen {eC.mean():+.3f} % ; Re : max {np.abs(eR).max():.2f} %")
    for i in np.flatnonzero((np.abs(eC) > 0.12) | (np.abs(eR) > 0.5)):
        print("  à revoir :", n["plaque"][i], n["Re"][i], f"{eC[i]:+.3f} % {eR[i]:+.2f} %")
    e = 100*(n["C"]/rhg(n["beta"], n["Re"], "bride") - 1)
    for p in np.unique(n["plaque"]):
        k = n["plaque"] == p; print(p, f"beta {n['beta'][k][0]:.5f}  Re {n['Re'][k].min():.0f} à {n['Re'][k].max():.0f}  NIST/ISO : {e[k].mean():+.2f} % (min {e[k].min():+.2f}, max {e[k].max():+.2f})")
    print("contrôle à la main : C(0,5 ; 5e4 ; D-D/2) =", round(float(rhg(0.5, 5e4, 'DD2', 0.1)), 5))
