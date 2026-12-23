#!/usr/bin/env python3
"""
plan.py -- écrit la liste des calculs de l'étude dans calculs/plan.json.

Familles :
    T_  modèles de turbulence, conditions mesurées        V_  vide entre serveurs et porte de baie
    C_  confinement x rapport de débit, soufflage à 20 °C  A_  un climatiseur à l'arrêt
    P_  perte de l'eau glacée                              X_  modèle SST sur deux cas de la famille C_
    M_  maillages                                          S_  sensibilités (maille de 10 cm)
"""
import json
import os

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R_REF = 1.794                   # rapport de débit mesuré
TAU = 18.5                      # s, renouvellement de l'air au débit mesuré
RAPPORTS = (1.794, 1.4, 1.2, 1.0, 0.8)
CONFIGS = ("porte", "ouvert", "rideaux", "complet")


def nom_c(conf, r, h=None):
    return f"C_{conf}_{round(100*r)}" + (f"_h{h}" if h else "")


def nom_final(conf, r):
    """Calcul à exploiter : le confinement complet s'établit lentement à faible débit, ses deux derniers calculs sont prolongés."""
    return nom_c(conf, r) + ("_long" if conf == "complet" and r < 1.1 else "")


def durees(r, n_init=3.5, n_moy=2.0):
    """Départ et moyenne, comptés en renouvellements d'air (arrondis à 1,5 s : multiple de tous les pas de temps)."""
    a = lambda x: 1.5*round(x*TAU*R_REF/r/1.5)
    return dict(t_init=a(n_init), t_moy=a(n_moy))


def plan():
    L = []
    aj = lambda nom, np=1, **p: L.append(dict(nom=nom, params=p, **({"np": np} if np > 1 else {})))
    for m in ("kEpsilon", "kOmegaSST", "RNGkEpsilon"):
        aj(f"T_{m}_75", h=0.075, modele=m)
    aj("V_retrait20_75", h=0.075, retrait=0.2)
    for i, r in enumerate(RAPPORTS):
        for c in CONFIGS:
            init = dict(init=nom_c(c, RAPPORTS[i - 1])) if i else {}     # chaque calcul part du débit voisin
            aj(nom_c(c, r), h=0.075, config=c, f_clim=round(r/R_REF, 4), T_soufflage=20.0, **init, **durees(r))
    for r, d in ((1.0, 150), (0.8, 180)):
        aj(nom_final("complet", r), h=0.075, config="complet", f_clim=round(r/R_REF, 4), T_soufflage=20.0, init=nom_c("complet", r), t_init=d, t_moy=60)
    # un climatiseur arrêté : débit perdu, ou compensé par les trois autres
    for k in (1, 2, 3, 4):
        aj(f"A_porte_C{k}", h=0.075, config="porte", arret=[k], T_soufflage=20.0, init=nom_c("porte", R_REF), **durees(1.35))
    aj("A_complet_C2", h=0.075, config="complet", arret=[2], T_soufflage=20.0, init=nom_c("complet", R_REF), **durees(1.35))
    for c in ("porte", "complet"):
        aj(f"A_{c}_C2_comp", h=0.075, config=c, arret=[2], f_clim=round(1.2/R_REF*4/3, 4), T_soufflage=20.0, init=nom_c(c, 1.2), **durees(1.2))
    # perte de l'eau glacée
    for c, r in (("porte", 1.794), ("complet", 1.2), ("porte", 1.2)):
        aj(f"P_{c}_{round(100*r)}", h=0.075, config=c, f_clim=round(r/R_REF, 4), T_soufflage=20.0, init=nom_c(c, r),
           panne="eau", relaxation=0, capacite=400000, t_init=0, t_moy=120, t_ecrit=3)
    B = dict(config="porte", T_soufflage=20.0, init=nom_c("porte", R_REF), panne="eau", relaxation=0, t_init=0)
    aj("P_porte_179_sans_inertie", h=0.075, **B, t_moy=60)
    aj("P_porte_179_batterie", h=0.075, **B, capacite=400000, capacite_clim=80000, t_moy=180)
    aj("P_porte_179_dt_moitie", h=0.075, **B, capacite=400000, dt=0.075, t_moy=45)
    aj("P_porte_179_h100", h=0.10, **B, capacite=400000, t_moy=60)
    for c, r in (("porte", 1.2), ("rideaux", 1.2), ("complet", 1.0)):
        aj(f"X_{c}_{round(100*r)}", h=0.075, config=c, modele="kOmegaSST", f_clim=round(r/R_REF, 4), T_soufflage=20.0, init=nom_final(c, r), **durees(r, 3, 3.5))
    aj("C_porte_120_25C", h=0.075, config="porte", f_clim=round(1.2/R_REF, 4), T_soufflage=25.0, init=nom_c("porte", 1.2), **durees(1.2))
    # maillages : cas de la salle, puis porte et rideaux à r = 1,2, où l'air chaud commence à revenir
    aj("M_kEpsilon_100", h=0.10, modele="kEpsilon", dt=0.2, t_init=90, t_moy=120)
    aj("M_kEpsilon_50", h=0.05, init="T_kEpsilon_75", t_init=46.5, t_moy=60)
    for c in ("porte", "rideaux"):
        for n, h, du in ((100, 0.10, (2.5, 2.0)), (50, 0.05, (1.5, 1.5))):
            aj(f"M_{c}_120_{n}", h=h, config=c, f_clim=round(1.2/R_REF, 4), T_soufflage=20.0, init=nom_c(c, 1.2), **durees(1.2, *du))
    for m in ("realizableKE", "buoyantKEpsilon", "kOmegaSSTSAS"):
        aj(f"T_{m}_75", h=0.075, modele=m)
    B = dict(h=0.10, init="M_kEpsilon_100", t_init=45, t_moy=45)
    for n, p in (("uniforme", dict(mode="uniforme")), ("froid", dict(chaud=False)),
                 ("turb_basse", dict(I_clim=0.02, L_clim=0.02, I_baie=0.05, L_baie=0.01)),
                 ("turb_haute", dict(I_clim=0.20, L_clim=0.10, I_baie=0.30, L_baie=0.05)),
                 ("dt_moitie", dict(dt=0.1)), ("nouter2", dict(nouter=2)), ("prandtl", dict(Prt=0.7)), ("aspiration", dict(aspiration="imposee")),
                 ("relaxation", dict(relaxation=0)),
                 ("baies_110", dict(f_baie=1.10)), ("clim_110", dict(f_clim=1.10)), ("reference", {})):
        aj(f"S_{n}_100", **B, **p)
    return L


if __name__ == "__main__":
    P = plan()
    assert len({j["nom"] for j in P}) == len(P)
    f = os.path.join(RACINE, "calculs", "plan.json")
    json.dump(P, open(f + ".tmp", "w"), indent=1, ensure_ascii=False)
    os.replace(f + ".tmp", f)
    print(len(P), "calculs :", " ".join(j["nom"] for j in P))
