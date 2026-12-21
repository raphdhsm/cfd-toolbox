#!/usr/bin/env python3
"""
campagne.py -- liste des calculs de l'étude et ordonnanceur à budget de coeurs.

    python3 campagne.py <lot> [--coeurs 4]      lots : validation, diagnosticSST, debit, charge2d, carte, carteSST, torche, jet
    python3 campagne.py --liste

Les calculs déjà terminés avec les mêmes paramètres sont sautés.
Budget de 4 coeurs par défaut, en priorité basse : la machine n'a qu'un canal mémoire (c'est lui qui limite,
pas le nombre de coeurs) et elle peut être partagée avec d'autres calculs.
"""
import json
import os
import subprocess
import sys
import time

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import cas as K                                                       # noqa: E402

LOTS = {}

# --- 1. validation : diffuseur ERCOFTAC (ordre de priorité) ----------------
v = {}
for m in ("kEpsilon", "kOmegaSST", "RNGkEpsilon", "realizableKE"):
    v[f"V_{m}"] = dict(type="ercoftac", modele=m)
v["V_SST_depuisKE"] = dict(type="ercoftac", modele="kOmegaSST", depuis="V_kEpsilon")       # deux solutions possibles ?
v["V_SST_yplus60"] = dict(type="ercoftac", modele="kOmegaSST", d1=3.2e-3)                  # première maille plus épaisse
v["V_kEpsilon_yplus60"] = dict(type="ercoftac", modele="kEpsilon", d1=3.2e-3)
v["V_SST_spalding"] = dict(type="ercoftac", modele="kOmegaSST", loi="spalding")          # loi de paroi continue
v["V_SST_basRe"] = dict(type="ercoftac", modele="kOmegaSST", d1=3e-5, nr=100, niter=12000)  # sous-couche résolue
v["V_kEpsilon_grossier"] = dict(type="ercoftac", modele="kEpsilon", f=0.6667)
v["V_kEpsilon_sansSwirl"] = dict(type="ercoftac", modele="kEpsilon", swirl=0.0)
v["V_kEpsilon_fin"] = dict(type="ercoftac", modele="kEpsilon", f=1.5)
v["V_kEpsilon_sansRejet"] = dict(type="ercoftac", modele="kEpsilon", rejet=False)
v["V_kEpsilon_nut50"] = dict(type="ercoftac", modele="kEpsilon", rnut=50.0)
v["V_kOmegaSST_grossier"] = dict(type="ercoftac", modele="kOmegaSST", f=0.6667)
for m in ("SSG", "LRR"):
    v[f"V_{m}"] = dict(type="ercoftac", modele=m)
# diagnostic du décollement du SST à lois de paroi : limiteur de Bradshaw désactivé (nut = k/omega)
LOTS["diagnosticSST"] = dict(V_SST_sansLimiteur=dict(type="ercoftac", modele="kOmegaSST", coeffs={"b1": 0.0}),
                             # b1 = 1/sqrt(2) : limiteur des premières versions d'OpenFOAM, où S = |sym(grad U)|
                             # sans le facteur sqrt(2)
                             V_SST_b1_071=dict(type="ercoftac", modele="kOmegaSST", coeffs={"b1": 0.70710678}))
v["V_kOmegaSST_sansSwirl"] = dict(type="ercoftac", modele="kOmegaSST", swirl=0.0)
LOTS["validation"] = v

# --- 2. plage de fonctionnement : cône FLINDT, profils mesurés en S1 -------
MOD2D = "kEpsilon"                                # modèle retenu après validation
d = {}
for phi in (0.34, 0.35, 0.36, 0.365, 0.37, 0.375, 0.38, 0.39, 0.41):
    d[f"D_{phi:.3f}"] = dict(type="cone", phi=phi, modele=MOD2D)
for phi in (0.34, 0.37, 0.41):
    d[f"D_{phi:.3f}_sansSwirl"] = dict(type="cone", phi=phi, modele=MOD2D, swirl=0.0)
for phi in (0.34, 0.36, 0.37, 0.38, 0.41):
    d[f"D_{phi:.3f}_SST"] = dict(type="cone", phi=phi, modele="kOmegaSST")
LOTS["debit"] = d

# --- 3. carte : demi-angle du cône x débit, longueur 3 rayons de col -------
d = {}
for a in (3.0, 5.0, 7.0, 8.5, 10.0, 12.0, 15.0):
    for phi in (0.34, 0.355, 0.37, 0.40):
        d[f"C_{a:04.1f}_{phi:.3f}"] = dict(type="cone", phi=phi, modele=MOD2D, demi_angle=a, aval="tube", L=3.0)
    d[f"C_{a:04.1f}_sansSwirl"] = dict(type="cone", phi=0.37, modele=MOD2D, demi_angle=a, aval="tube", L=3.0, swirl=0.0)
LOTS["carte"] = d
# contrôle du décrochage pariétal, que le k-epsilon à lois de paroi ne prévoit pas : SST à sous-couche résolue
LOTS["carteSST"] = {f"C_{a:04.1f}_{nom}_SST": dict(type="cone", phi=0.37, modele="kOmegaSST", demi_angle=a, aval="tube", L=3.0,
                                                   swirl=s, d1=1.5e-4, niter=6000)
                    for a, s, nom in ((8.5, 0.0, "sansSwirl"), (12.0, 0.0, "sansSwirl"), (15.0, 0.0, "sansSwirl"), (15.0, 1.0, "0.370"))}

# --- 4. charge partielle phi = 0,26, axisymétrique -------------------------
d = {f"P_{m}": dict(type="flindt2d", modele=m) for m in ("kEpsilon", "kOmegaSST", "realizableKE", "RNGkEpsilon")}
for f, nom in ((0.7, "grossier"), (1.4, "fin")):
    d[f"P_{MOD2D}_{nom}"] = dict(type="flindt2d", modele=MOD2D, f=f)
LOTS["charge2d"] = d

# --- 6. torche en 3D instationnaire : modèle, maillage, pas de temps --------
B3 = dict(type="flindt3d", f=0.8, pas_deg=6.0, images=36)
LOTS["torche"] = dict(
    T_SAS=dict(B3, modele="kOmegaSSTSAS", tours=68, t_moy=12, depuis2d="P_kEpsilon"),   # 40 tours, puis prolongé à 68
)
# reprises du dernier état de T_SAS : 6 tours de transitoire, au moins 18 de statistiques ; 3 coeurs. Dans l'étude, T_SAS
# était alors à 40 tours, sauf pour T_J06, T_SAS_temoin, T_SAS_dt3b, T_SAS_2boucles, T_SAS_fin_dt3 et T_DES_dt3, partis de
# son état à 68 tours.
B3r = dict(B3, modele="kOmegaSSTSAS", depuis="T_SAS", tours=24, t_moy=6, ncoeurs=3)
LOTS["torche"].update(
    T_J08=dict(B3r, jet=0.08, rjet=0.1701),                   # jet axial, 8 % du débit, buse large
    T_SAS_fin=dict(B3r, f=1.0, tours=42),                     # maillage 2 fois plus fin (24 tours, puis prolongé)
    T_URANS=dict(B3r, modele="kOmegaSST"),                    # même maillage, URANS k-omega SST
    T_J04=dict(B3r, jet=0.04, rjet=0.1701),
    T_J06=dict(B3r, jet=0.06, rjet=0.1701, tours=42),         # 24 tours, puis prolongé
    T_SAS_dt3=dict(B3r, pas_deg=3.0, tours=42),               # pas de temps divisé par 2 (20 tours, puis prolongé)
    T_SAS_temoin=dict(B3r, tours=30),                         # témoin : mêmes réglages que T_SAS, départ au tour 68
    T_SAS_dt3b=dict(B3r, pas_deg=3.0, tours=30),              # pas de 3°, départ au tour 68
    T_SAS_retour6=dict(B3r, depuis="T_SAS_dt3", tours=30),    # reprise du dernier état de T_SAS_dt3 avec le pas de 6°
    T_SAS_fin_dt3=dict(B3r, f=1.0, pas_deg=3.0, tours=60),    # maillage fin et pas de 3°
    T_DES_dt3=dict(B3r, modele="kOmegaSSTDES", pas_deg=3.0, tours=30),     # modèle DES et pas de 3°
    T_SAS_2boucles=dict(B3r, nouter=2, tours=30),             # pas de 6°, deux boucles PIMPLE par pas au lieu d'une
    # contrôle du jet là où la torche est robuste : maillage fin, pas de 3°, départ du dernier état de T_SAS_fin_dt3 ; 8 coeurs
    T_J08_fin_dt3=dict(B3r, depuis="T_SAS_fin_dt3", f=1.0, pas_deg=3.0, tours=30, jet=0.08, rjet=0.1701, ncoeurs=8),
)

# --- 5. jet axial par le moyeu, axisymétrique ------------------------------
d = {}
for x in (0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12):
    for rj, nom in ((0.1701, "large"), (0.1205, "etroit")):
        d[f"J_{100*x:02.0f}_{nom}"] = dict(type="flindt2d", modele=MOD2D, jet=x, rjet=rj)
LOTS["jet"] = d


def cpus(p, coeurs=99):
    """Coeurs d'un calcul, sans dépasser ceux de la campagne : un calcul prévu pour 8 coeurs tourne aussi sur 4."""
    return min(p.get("ncoeurs", 4), coeurs) if p["type"] == "flindt3d" else 1


def ordonnancer(lot, coeurs):
    plan = [(n, p) for n, p in LOTS[lot].items() if not K.termine(n, p)]
    log = open(os.path.join(K.CALCULS, f"_{lot}.log"), "a")

    def dire(s):
        s = time.strftime("%H:%M:%S ") + s
        print(s, flush=True); log.write(s + "\n"); log.flush()
    dire(f"lot {lot} : {len(plan)} calculs à faire, {coeurs} coeurs")
    actifs, echecs = {}, []
    while plan or actifs:
        for n, (pr, np_, t0) in list(actifs.items()):
            if pr.poll() is not None:
                del actifs[n]
                ok = K.termine(n)
                echecs += [] if ok else [n]
                dire(f"fin   {n} : {'OK' if ok else 'ECHEC'} en {(time.time() - t0)/60:.1f} min")
        libres = coeurs - sum(a[1] for a in actifs.values())
        for j in list(plan):
            if cpus(j[1], coeurs) <= libres:
                n, p = j
                with open(os.path.join(K.CALCULS, f"_{lot}.sorties"), "a") as so:
                    r = subprocess.run([sys.executable, os.path.join(ICI, "cas.py"), "creer", n, json.dumps(p)],
                                       stdout=so, stderr=so)
                    if r.returncode:
                        dire(f"ECHEC de création : {n}"); echecs.append(n); plan.remove(j); continue
                    pr = subprocess.Popen([sys.executable, os.path.join(ICI, "cas.py"), "lancer", n, "--np", str(cpus(p, coeurs))],
                                          stdout=so, stderr=so)
                actifs[n] = (pr, cpus(p, coeurs), time.time()); plan.remove(j); libres -= cpus(p, coeurs)
                dire(f"lance {n}")
        time.sleep(1)
    dire(f"lot {lot} terminé, échecs : {echecs or 'aucun'}")
    return not echecs


if __name__ == "__main__":
    if "--liste" in sys.argv:
        for lot, d in LOTS.items():
            print(f"{lot} ({len(d)})")
            for n, p in d.items():
                print(f"   {n:32s} {'fait ' if K.termine(n, p) else '-    '} {json.dumps(p)}")
        sys.exit()
    nc = int(sys.argv[sys.argv.index("--coeurs") + 1]) if "--coeurs" in sys.argv else 4
    sys.exit(0 if ordonnancer(sys.argv[1], nc) else 1)
