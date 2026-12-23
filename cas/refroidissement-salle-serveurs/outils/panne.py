#!/usr/bin/env python3
"""
panne.py -- perte de l'eau glacée : modèle à deux zones et dépouillement des calculs.

Modèle : une zone froide (devant les baies), une zone chaude (derrière et au-dessus), la masse des serveurs et
celle des batteries d'eau des climatiseurs. Les ventilateurs tournent toujours ; les batteries, privées d'eau
fraîche, se réchauffent. Il sert à prolonger la CFD, qui le contrôle, à d'autres réserves d'eau froide.

    python3 panne.py [<nom d'un calcul P_...> ...]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import cas as K                                         # noqa: E402
import salle as S                                       # noqa: E402

CP, RHO = S.CP, 1.18
P = float(sum(S.P_BAIE.values()))
M_CLIM = float(sum(float(S.rho(S.T_CLIM[c]))*S.V_CLIM[c]*S.AIRE_CLIM for c in S.V_CLIM))
M_BAIE = float(sum(S.debits_baies(1.0, True).values()))
V_AIR = 81.08
# part du volume de la salle dans la zone froide : seul paramètre ajusté sur la CFD
V_FROID = dict(porte=0.35, complet=0.80)
# paramètres du modèle qui correspondent à chaque calcul CFD
MODELE = {"P_porte_179": {}, "P_porte_179_sans_inertie": dict(C_srv=0.0), "P_porte_179_batterie": dict(C_bat=320e3),
          "P_porte_120": dict(rapport=1.2), "P_complet_120": dict(rapport=1.2, V_froid=V_FROID["complet"])}


def modele(rapport=None, T_souf=20.0, C_srv=400e3, C_bat=0.0, eps=0.64, eps_bat=0.7, V_froid=V_FROID["porte"], duree=600.0, dt=0.02, dT0=0.0):
    """
    Températures (temps, devant les baies, reprise) après la perte de l'eau glacée.
    C_srv : J/K par baie pleine ; C_bat : J/K pour l'ensemble des batteries (et du stock d'eau qu'elles brassent) ;
    dT0 : écart initial entre l'air aspiré et l'air soufflé (K), si l'air chaud revient déjà en régime normal.
    """
    r = M_CLIM/M_BAIE if rapport is None else rapport
    mb, mc = M_BAIE, r*M_BAIE
    Cs = C_srv*P/5200
    rec = max(mb - mc, 0.0)                             # air chaud aspiré faute de débit
    bip = max(mc - mb, 0.0)                             # air froid qui contourne les baies
    Tf = T_souf + dT0 + (rec/mc*P/(mb*CP) if rec else 0.0)
    Ts = Tf + P/(eps*mb*CP)
    Th = T_souf + P/(mc*CP)
    Tb = Th + (T_souf - Th)/eps_bat
    Af, Ah = RHO*V_AIR*V_froid, RHO*V_AIR*(1 - V_froid)
    n = int(duree/dt)
    X = np.zeros((n + 1, 3))
    X[0] = 0, Tf, Th
    for i in range(1, n + 1):
        Ta = Tf + (eps*(Ts - Tf) if C_srv else P/(mb*CP))
        Tc = Th + (eps_bat*(Tb - Th) if C_bat else 0.0)
        dTf = (mc*(Tc - Tf) + rec*(Th - Tf))/Af
        dTh = (mb*(Ta - Th) + bip*(Tf - Th))/Ah
        if C_srv:
            Ts += dt*(P - eps*mb*CP*(Ts - Tf))/Cs
        if C_bat:
            Tb += dt*eps_bat*mc*CP*(Th - Tb)/C_bat
        Tf, Th = Tf + dt*dTf, Th + dt*dTh
        X[i] = i*dt, Tf, Th
    return X.T


def delai(t, T, seuil):
    """Premier instant où T dépasse le seuil (interpolé), ou None."""
    i = np.argmax(T > seuil)
    if T[i] <= seuil:
        return None
    return 0.0 if i == 0 else float(t[i - 1] + (seuil - T[i - 1])/(T[i] - T[i - 1])*(t[i] - t[i - 1]))


def reserve(duree, rapport, T_souf, seuil=32.0, C_bat=320e3, **kw):
    """Volume d'eau (m3), en plus des batteries, qui garde l'air aspiré sous le seuil pendant une durée (s). Eau supposée mélangée."""
    a, b = 0.0, 20.0
    for _ in range(24):
        v = 0.5*(a + b)
        chaud = modele(rapport, T_souf, C_bat=C_bat + 4.18e6*v, duree=duree, dt=0.1, **kw)[1].max() > seuil
        a, b = (v, b) if chaud else (a, v)
    return b


def cfd(nom):
    """(t, température moyenne devant les baies actives, maille la plus chaude des façades, reprise) en °C."""
    B = champs.bilan(nom)
    act = [b for b in S.RANG if S.P_BAIE[b] > 0]
    m = {b: B[f"R{b}_avant:m"][-1] for b in act}
    T = sum(m[b]*B[f"R{b}_avant:T"] for b in act)/sum(m.values()) - 273.15
    X = np.max([B[f"R{b}_avant:Tmax"] for b in act], axis=0) - 273.15
    rep = ["plenum"] if "plenum:m" in B else [f"C{c}_reprise" for c in S.V_CLIM if f"C{c}_reprise:m" in B]
    mr = {c: B[c + ":m"][-1] for c in rep}
    R = sum(mr[c]*B[c + ":T"] for c in rep)/sum(mr.values()) - 273.15
    return B["Time"], T, X, R


def fermeture(nom):
    """
    Bilans d'énergie d'une panne, en % d'écart : (chaleur des serveurs, chaleur de l'air).
    Serveurs : chaleur stockée + chaleur cédée à l'air = puissance électrique. Air : à pression constante, rho*T ne varie pas,
    donc toute la chaleur reçue sort avec l'air dilaté : Q = cp * débit sortant * T (en kelvins).
    """
    B, p = {k: v[1:] for k, v in champs.bilan(nom).items()}, K.params(nom)      # au tout premier instant, l'arrière n'est pas encore à jour
    t, I = B["Time"], np.trapezoid
    q = lambda f, g: sum(CP*(np.abs(B[a + ":m"])*B[a + ":T"]) for a in f) - sum(CP*(np.abs(B[a + ":m"])*B[a + ":T"]) for a in g)
    act = [b for b in S.RANG if S.P_BAIE[b] > 0]
    Qb = I(q([f"R{b}_arriere" for b in act], [f"R{b}_avant" for b in act]), t)
    rep = ["plenum"] if "plenum:m" in B else [f"C{c}_reprise" for c in S.V_CLIM]
    Qc = I(q([f"C{c}_soufflage" for c in S.V_CLIM], rep), t)
    E = 0.0
    if p["capacite"]:
        for b in act:
            Ts = B[f"R{b}_avant:T"] + (B[f"R{b}_arriere:T"] - B[f"R{b}_avant:T"])/p["efficacite"]
            E += p["capacite"]*S.P_BAIE[b]/5200*(Ts[-1] - Ts[0])
    sorti = I(CP*B["fuite:m"]*B["fuite:T"], t)
    return 100*((E + Qb)/(P*(t[-1] - t[0])) - 1), 100*(sorti/(Qb + Qc) - 1)


if __name__ == "__main__":
    print(f"débits {M_CLIM:.3f} et {M_BAIE:.3f} kg/s, rapport {M_CLIM/M_BAIE:.3f}, charge {P:.0f} W")
    for r, Ts, Cs, Cb in ((None, 20, 400e3, 0), (None, 20, 0, 0), (None, 20, 400e3, 320e3), (1.2, 20, 400e3, 0), (1.2, 25, 400e3, 0), (1.2, 25, 400e3, 320e3)):
        t, Tf, Th = modele(r, Ts, Cs, Cb)
        d = [delai(t, Tf, s) for s in (27, 32, 35)]
        print(f"r {r or M_CLIM/M_BAIE:.2f} soufflage {Ts} serveurs {Cs/1e3:.0f} batteries {Cb/1e3:.0f} kJ/K : "
              + "  ".join(f"{T:.1f}" for T in np.interp([0, 5, 10, 19, 30, 60, 120, 300, 600], t, Tf)) + "  délais 27/32/35 °C : " + " ".join("--" if v is None else f"{v:.0f} s" for v in d))
    for nom in sys.argv[1:]:
        t, T, X, R = cfd(nom)
        print(nom, " ".join(f"{v:.1f}" for v in np.interp([0, 5, 10, 19, 30, 60, 120, 180], t, T)), "délais", [delai(t, X, s) for s in (27, 32, 35)],
              "fermeture serveurs {:+.2f} %, air {:+.2f} %".format(*fermeture(nom)))
