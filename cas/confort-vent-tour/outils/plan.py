#!/usr/bin/env python3
"""plan.py -- écrit calculs/plan.json, la liste ordonnée (par priorité) des calculs de l'étude.

Chaque niveau de maillage part de la solution du niveau plus grossier ; le premier niveau, et les
six premiers calculs N = 12 (contrôle de l'indépendance à l'initialisation), partent du profil
d'approche."""
import json
import os

CALC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calculs")
A = (0, 22.5, 45)
MOD = {"KE": "kEpsilon", "RNG": "RNGkEpsilon", "RLZ": "realizableKE", "SST": "kOmegaSST"}
Z = dict(niter=600, nmoy=400)
P = []


def j(nom, np=1, **p):
    P.append(dict(nom=nom, params=p) | (dict(np=np) if np > 1 else {}))


def ilot(config, angles, N, m, init=None, np=1, suffixe="", **p):
    for a in angles:
        q = dict(config=config, N=N, angle=a, modele=MOD[m], **Z) | p
        if init:
            q["init"] = f"C_{config}_{a}_N{init}_{m}{suffixe}"
        j(f"C_{config}_{a}_N{N}_{m}{suffixe}", np=np, **q)


def phase0():
    """Canal vide : réglage de la rugosité du sol (profil d'approche maintenu jusqu'à l'îlot)."""
    for nom, q in (("F_z0mesure", dict(z0=0.000438)), ("F_z0cale", {}), ("F_lisse", dict(sol="lisse"))):
        j(nom, geom="fetch", modele=MOD["KE"], niter=1500, nmoy=1400, **q)


def phase1():
    """Choix du modèle de turbulence : tour, trois directions ; tour isolée (cas A)."""
    for m in ("KE", "RNG"):                                     # depuis le profil d'approche
        for a in A:
            j(f"C_tour_{a}_N12_{m}", config="tour", N=12, angle=a, modele=MOD[m])
    for m in MOD:
        ilot("tour", A, 8, m)
    for m in MOD:
        j(f"A_N12_{m}", geom="isolee", N=12, modele=MOD[m], **Z)
    for m in ("RLZ", "SST"):
        ilot("tour", A, 12, m, init=8)
    for m in MOD:
        j(f"A_N18_{m}", geom="isolee", N=18, modele=MOD[m], init=f"A_N12_{m}", **Z)
    # pourquoi le critère V1 est manqué : schéma d'ordre 1, sol lisse
    j("A_N12_KE_ordre1", geom="isolee", N=12, modele=MOD["KE"], schema="ordre1", **Z)
    j("A_N12_KE_lisse", geom="isolee", N=12, modele=MOD["KE"], sol="lisse_partout", **Z)


def phase2():
    """Modèle retenu (RNG) : validation indépendante (parcelle libre, immeuble), protections, maillage
    fin ; puis le k-epsilon standard en second modèle, pour la sensibilité de la décision au modèle."""
    ilot("tour", A, 16, "RNG", init=12)                         # les plus longs : en premier
    for c in ("vide", "immeuble"):
        ilot(c, A, 8, "RNG")
        ilot(c, A, 12, "RNG", init=8)
    for c in ("tour30", "auvent", "socle", "ecrans"):
        ilot(c, A, 8, "RNG")
        ilot(c, A, 12, "RNG", init=8)
    # second modèle au maillage grossier seulement, pour limiter le coût : l'effet des variantes par rapport à la
    # tour y est le même qu'à N = 12 avec le modèle retenu, à 0,3 point près
    for c in ("vide", "immeuble"):
        ilot(c, A, 8, "KE")
    for a in A:                                                 # sol lisse dans l'îlot (sensibilité)
        j(f"C_tour_{a}_N12_RNG_lisse", config="tour", N=12, angle=a, modele=MOD["RNG"], sol="lisse",
          init=f"C_tour_{a}_N12_RNG", **Z)
    for c in ("tour30", "auvent", "socle", "ecrans"):
        ilot(c, A, 8, "KE")
    ilot("tour", (0,), 24, "RNG", init=16)      # 4e niveau à 0° (convergence oscillante) : 1,8 million de mailles, en dernier


if __name__ == "__main__":
    phase0()
    phase1()
    phase2()
    with open(os.path.join(CALC, "plan.json.tmp"), "w") as fh:
        json.dump(P, fh, indent=1, ensure_ascii=False)
    os.replace(os.path.join(CALC, "plan.json.tmp"), os.path.join(CALC, "plan.json"))
    print(len(P), "calculs :", ", ".join(q["nom"] for q in P))
