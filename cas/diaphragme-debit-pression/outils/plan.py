#!/usr/bin/env python3
"""
plan.py -- liste de tous les calculs de l'étude, par ordre de priorité ; écrit calculs/plan.json.

Chaque point est calculé sur un maillage grossier (suffixe _g, f = 1/2) puis sur le maillage de
référence (_m, f = 1), initialisé par le premier : l'écart entre les deux donne l'incertitude de
maillage de chaque point. Les études de maillage vont jusqu'à f = 2 (_f).
"""
import json
import os

ICI = os.path.dirname(os.path.abspath(__file__)); CALC = os.path.join(os.path.dirname(ICI), "calculs")
PLAN = []
BR = 0.49468                                                          # plaque NIST 3B, conduite PE-5
PLAQUES = {"1B": 0.21653, "2C": 0.37140, "3B": 0.49468, "4B": 0.55656, "5B": 0.64941, "6B": 0.74221}


def ajoute(nom, niveaux="gm", init=None, **p):
    prec = init
    for n in niveaux:
        q = dict(p, f={"g": 0.5, "i": 0.7071067811865476, "m": 1.0, "h": 1.4142135623730951, "f": 2.0}[n])
        if prec:
            q["init"] = prec
        PLAN.append(dict(nom=f"{nom}_{n}", params=q)); prec = f"{nom}_{n}"


def re_nom(Re):
    return f"{Re:.3g}".replace("+0", "").replace("e+", "e").replace(".", "p")


if __name__ == "__main__":
    # 1. vérification au point de référence
    ref = dict(beta=BR, Re=1e5)
    ajoute("R3B_1e5", "gimhf", **ref)
    for nom, kw in (("de1", dict(de=1e-4, relaxU=0.7, relaxT=0.7)), ("de4", dict(de=4e-4)), ("yp1", dict(yplus=1.0)), ("yp025", dict(yplus=0.25)),
                    ("Lam8", dict(Lam=8.0)), ("Lav40", dict(Lav=40.0)), ("ang2", dict(angle=2.0)),
                    ("turbup", dict(schema="upwindT"))):
        ajoute("V_" + nom, "m", init="R3B_1e5_g", **ref, **kw)
    ajoute("V_limlin", "gmf", schema="limitedLinear", **ref)
    # 2. courbe débit-pression de la plaque 3B : branche turbulente (SST) puis branche laminaire
    NIST = {"1B": (8.19e3, 1.31e4, 2.225e4, 4.06e4, 6.82e4), "2C": (2.13e4, 3.38e4, 5.83e4, 1.06e5, 1.76e5),
            "3B": (4.47e4, 7.07e4, 1.21e5, 2.2e5, 3.68e5), "4B": (5.78e4, 9.2e4, 1.58e5, 2.87e5, 4.81e5),
            "5B": (8.39e4, 1.38e5, 2.29e5, 4.15e5, 6.93e5), "6B": (1.158e5, 1.834e5, 3.17e5, 5.5e5, 9.2e5)}   # Re moyens des essais
    # Au-dessus de 1e5, un départ à froid peut s'enfermer dans une oscillation numérique : chaque série part du
    # champ du Reynolds voisin.
    src = None
    for Re in sorted(NIST["3B"] + (3e3, 5e3, 1e4, 2e4, 1e6)):
        nom = f"T3B_{re_nom(Re)}"
        ajoute(nom, init=None if Re < 1e5 else (src or "R3B_1e5_g"), beta=BR, Re=Re)
        src = nom + "_g" if Re > 1e5 else None
    lav = lambda Re: max(25.0, round(10 + 0.12*Re))

    def laminaires(pl, serie):
        """Au-delà de Re_d = 500 environ, le calcul laminaire stationnaire oscille sans converger : il sert de départ au calcul instationnaire."""
        src = None
        for Re in serie:
            deux = Re < 700*PLAQUES[pl] if pl == "3B" else pl in ("1B", "6B") and Re in (10, 100)      # maillage : 0,1 % au plus en laminaire
            ajoute(f"L{pl}_{Re}", "gm" if deux else "g", init=src, beta=PLAQUES[pl], Re=float(Re), modele="laminaire", Lav=lav(Re)); src = f"L{pl}_{Re}_g"
    laminaires("3B", (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000))
    for Re, s in ((3, 2), (30, 20), (300, 200)):                       # points de la table des bas Reynolds
        ajoute(f"L3B_{Re}", "gm" if Re < 300 else "g", init=f"L3B_{s}_g", beta=BR, Re=float(Re), modele="laminaire", Lav=lav(Re))
    # 3. famille des plaques NIST : Reynolds des essais et bornes de l'abaque, puis laminaire
    for pl, b in PLAQUES.items():
        if pl == "3B":
            continue
        src = None
        for Re in sorted(NIST[pl] + ((5e3, 1e6) if pl == "1B" else (1e4, 1e6))):
            nom = f"T{pl}_{re_nom(Re)}"; ajoute(nom, init=src, beta=b, Re=Re); src = nom + "_g"
    for pl in PLAQUES:
        if pl != "3B":
            laminaires(pl, (1, 3, 10, 30, 100) + ((300,) if PLAQUES[pl] > 0.5 else ()))
    # 3 bis. validation du laminaire : orifice cylindrique beta = 0,5, L = d, essai à l'huile (Golijanek-Jedrzejczyk et Mrowiec, 2023)
    src = None
    for Re in (120, 200, 320, 450, 600, 775, 920):
        ajoute(f"G_{Re}", "gm" if Re in (200, 450, 920) else "g", init=src, beta=0.5, e=0.5, Re=float(Re), modele="laminaire", Lav=lav(Re)); src = f"G_{Re}_g"
    for Re in (120, 450, 920):                                         # profil d'entrée plat à 4 D : l'essai ne dit pas le sien
        ajoute(f"G_{Re}_plat", "g", init=f"G_{Re}_g", beta=0.5, e=0.5, Re=float(Re), modele="laminaire", Lav=lav(Re), profil="plat")
    # 5. limite rampante : orifices de plus en plus petits (solution exacte de Sampson et Dagan)
    for b in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7):
        ajoute(f"S_{b:g}".replace(".", "p"), "gm" if b in (0.05, 0.1, 0.5) else "g", beta=b, Re=0.05*b, modele="laminaire", e=0.02*b, Lav=25.0, de=float("%.3g" % min(5e-4, 1e-3*b)))
    # 6. arête usée, à Re_d = 4,4e5 (l'ISO/TR 12767 vaut surtout au-dessus de 3e5) ; e = arête vive à maille d'arête réduite
    U = dict(beta=BR, Re=2.2e5)
    ajoute("U3B_vive", "m", init="T3B_2p2e5_m", de=2.5e-5, **U)
    for r in (4e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2):
        ajoute(f"U3B_r{r:g}".replace(".", "p"), "m", init="T3B_2p2e5_m", rayon=r, de=float("%.3g" % min(1.35e-4, r*BR/8)), **U)
    for pl, Re, src in (("1B", 6.82e4, "T1B_6p82e4_m"), ("6B", 3.17e5, "T6B_3p17e5_m")):
        ajoute(f"U{pl}_vive", "m", init=src, beta=PLAQUES[pl], Re=Re, de=float("%.3g" % (1e-3*PLAQUES[pl]/8)))
        for r in (1e-3, 1e-2):
            ajoute(f"U{pl}_r{r:g}".replace(".", "p"), "m", init=src, rayon=r, beta=PLAQUES[pl], Re=Re, de=float("%.3g" % min(2e-4*(1e5/Re)**0.5, r*PLAQUES[pl]/8)))
    # 7. épaisseur de l'alésage et chanfrein aval
    src = "R3B_1e5_m"
    for e in (0.005, 0.01, 0.031, 0.05, 0.1):          # au-delà de 0,031 D : départ de l'alésage voisin, relaxations 0,7 (sinon C oscille de ±15 %)
        kw = dict(init=src, relaxU=0.7, relaxT=0.7) if e > 0.04 else dict(init="R3B_1e5_m")
        ajoute(f"E3B_{e:g}".replace(".", "p"), "m", e=e, **kw, **ref); src = f"E3B_{e:g}_m".replace(".", "p")
    for e in (0.005, 0.01):
        ajoute(f"E1B_{e:g}".replace(".", "p"), "m", init="T1B_6p82e4_m", e=e, beta=PLAQUES["1B"], Re=6.82e4)
    ajoute("E3B_chanfrein", "m", init="R3B_1e5_m", e=0.01, E=0.031, **ref)
    # 8. modèles de turbulence : sous-couche résolue, puis lois de paroi (première maille à y+ = 40)
    for m in ("kOmega2006", "kOmega", "LaunderSharmaKE", "SpalartAllmaras", "v2f"):   # k-oméga 2006 : part du calcul SST (diverge depuis le repos)
        ajoute(f"M3B_{m}", "m", modele=m, **(dict(init="R3B_1e5_m") if m == "kOmega2006" else {}), **ref)
    # k-epsilon RNG et réalisable, SST à lois de paroi et modèles aux tensions de Reynolds : depuis le repos, oscillent
    # (±7 %) ou divergent en moins de 70 itérations ; repris du calcul k-epsilon convergé, en SIMPLE sous-relaxé
    doux = dict(init="M3B_kEpsilon_loi_m", simplec="no", relaxp=0.3, relaxU=0.7, nmax=8000)
    for m in ("kEpsilon", "RNGkEpsilon", "realizableKE", "kOmegaSST", "SSG", "LRR"):
        kw = {} if m == "kEpsilon" else dict(doux, relaxT=0.5 if m in ("SSG", "LRR") else 0.7)
        if m == "SSG":                                                 # diverge en 20 itérations avec la relaxation du LRR
            kw.update(relaxp=0.2, relaxU=0.5, relaxT=0.3)
        ajoute(f"M3B_{m}_loi", "m", modele=m, loi_paroi=True, **kw, **ref)
    # 9. air compressible : facteur de détente, rapport de deux calculs faits sur le même maillage (f = 1/2)
    for d in (0.05, 0.1, 0.15, 0.2, 0.25, 0.35):
        ajoute(f"C3B_{d:g}".replace(".", "p"), "g", init="R3B_1e5_g", solveur="compressible", beta=BR, dpp1=d, nmin=1500, nmax=6000)
    # contrôle de maillage à f = 1 : avec un nombre de Courant de 10, l'oscillation grandit et le calcul s'arrête en erreur
    # vers 2 000 itérations (calculs/_echec_C3B_0p2_m_Co10) ; repris plus prudemment
    ajoute("C3B_0p2", "m", init="C3B_0p2_g", solveur="compressible", beta=BR, dpp1=0.2, nmin=1500, nmax=8000, maxCo=2.0, relax=0.5)
    for pl, src in (("1B", "T1B_6p82e4_g"), ("6B", "T6B_3p17e5_g")):
        # grand trou : diverge à Courant 10, oscille à Courant 2 (même à débit imposé) ; essai sans formulation transsonique (Mach < 0,5)
        prudent = dict(maxCo=2.0, relax=0.5, nmax=8000, debit_impose=True, transsonique=False) if pl == "6B" else dict(nmax=6000)
        for d in ((0.1,) if pl == "6B" else (0.1, 0.25)):
            ajoute(f"C{pl}_{d:g}".replace(".", "p"), "g", init=src, solveur="compressible", beta=PLAQUES[pl], dpp1=d, nmin=1500, **prudent)
            src = "C6B_0p1_g" if pl == "6B" else src                   # le second point part du premier
    # 10. reprise instationnaire des jets laminaires dont le calcul stationnaire oscille (ils deviennent stationnaires). Pas adapté au nombre de Courant (2 au plus),
    # deux corrections de pression par pas : avec une seule, la pression amont oscille de plus de 50 % (essais du 22/12).
    # Le calcul à Re = 1000 écrit aussi ses champs tous les 0,05 D/V, pour l'animation.
    for Re in (300, 500, 1000, 2000):
        # le jet calculé devient stationnaire : il faut le domaine aval complet du calcul stationnaire dès que la recirculation
        # dépasse 30 D (essais à Lav = 40 arrêtés à t = 2,3 et 1,7, gardés dans calculs/_court_*)
        tr = dict(dt=2e-3, maxCo=2.0, ncorr=2, tfin=8.0, decrire=8.0, nsonde=5) if Re <= 500 else \
            dict(dt=2e-3, maxCo=2.0, ncorr=2, tfin=6.0, decrire=6.0, nsonde=5)
        ajoute(f"I3B_L{Re}", "g", init=f"L3B_{Re}_g", beta=BR, Re=float(Re), modele="laminaire", Lav=40.0 if Re <= 500 else lav(Re),
               transitoire=tr)
    ajoute("IG_920", "g", init="G_920_g", beta=0.5, e=0.5, Re=920.0, modele="laminaire", Lav=lav(920),     # orifice essayé à l'huile
           transitoire=dict(dt=2e-3, maxCo=2.0, ncorr=2, tfin=8.0, decrire=8.0, nsonde=5))
    # 11. contrôles de maillage à d'autres points (f = 2)
    for nom, kw in (("T3B_1e4", dict(beta=BR, Re=1e4)), ("T3B_1e6", dict(beta=BR, Re=1e6)), ("T1B_4p06e4", dict(beta=PLAQUES["1B"], Re=4.06e4)),
                    ("T6B_3p17e5", dict(beta=PLAQUES["6B"], Re=3.17e5)), ("L3B_10", dict(beta=BR, Re=10.0, modele="laminaire", Lav=25.0)),
                    ("L3B_200", dict(beta=BR, Re=200.0, modele="laminaire", Lav=34.0))):
        ajoute(nom, "f", init=nom + "_m", **kw)
    # les maillages fins, les plus longs, passent avant les modèles de turbulence : la file finit plus tôt (ordre seul, sans effet sur les calculs)
    i = next(k for k, j in enumerate(PLAN) if j["nom"].startswith("M3B_"))
    PLAN[i:] = [j for j in PLAN[i:] if j["nom"].endswith("_f")] + [j for j in PLAN[i:] if not j["nom"].endswith("_f")]
    # calculs abandonnés : retirés de la file, gardés comme résultat (le modèle diverge) dans calculs/abandons.json
    ABANDONS = {"M3B_v2f_m": "diverge : exception en virgule flottante à l'itération 144, champs k et v2 de l'ordre de 1e70 à 1e120",
                # modèles aux tensions de Reynolds : la conduite périodique qui donne le profil d'entrée ne converge pas (frottement
                # de -0,6 à 0,22 au lieu de 0,017, même sous-relaxée à 0,7 et 0,5 sur 20 000 itérations) ; avec ce profil faux,
                # le calcul du diaphragme diverge, même repris du k-epsilon convergé (calculs/_echec_M3B_SSG*, _echec_M3B_LRR*)
                "M3B_SSG_loi_m": "profil d'entrée non convergé en conduite périodique (frottement de -0,6 à 0,17) ; diverge en 20 à 70 itérations",
                "M3B_LRR_loi_m": "profil d'entrée non convergé en conduite périodique (frottement de 0,09 à 0,22) ; diverge en 23 à 180 itérations"}
    PLAN[:] = [j for j in PLAN if j["nom"] not in ABANDONS]
    json.dump(ABANDONS, open(os.path.join(CALC, "abandons.json"), "w"), indent=1, ensure_ascii=False)
    json.dump(PLAN, open(os.path.join(CALC, "plan.json"), "w"), indent=1)
    print(len(PLAN), "calculs")
