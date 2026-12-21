#!/usr/bin/env python3
"""
maillage.py -- maillage hexaédrique cartésien (produit tensoriel) d'un îlot bâti,
écrit directement au format polyMesh binaire d'OpenFOAM.

Les bâtiments sont des boîtes dont les mailles sont retirées ; les auvents et les écrans
sont des parois sans épaisseur (faces internes dédoublées). Toutes les variantes d'un même niveau
partagent exactement les mêmes lignes de grille : un écart entre deux variantes ne peut
donc pas venir du maillage.

Famille de maillages : N mailles par côté D d'immeuble (8, 12, 16, 24). Dans chaque
tronçon, la loi d'espacement est une fonction unique échantillonnée avec un nombre de
mailles proportionnel à N (N ln q constant) : les niveaux sont auto-similaires.

    python3 maillage.py <dossier> --config tour --N 12 [--demi]
"""
import argparse
import json
import os

import numpy as np
from scipy.optimize import brentq

NREF = 12            # niveau de production


# ------------------------------------------------------------------ lignes de grille
def troncon(L, n, n_ref, h0_ref):
    """Tronçon de longueur L : n mailles, loi exponentielle s -> (e^{as}-1)/(e^a-1).
    `a` est fixé par le niveau de référence (n_ref mailles, première maille h0_ref)."""
    if abs(h0_ref*n_ref - L) < 1e-9*L:
        return np.linspace(0, L, n + 1)
    f = lambda a: L*np.expm1(a/n_ref)/np.expm1(a) - h0_ref
    a = brentq(f, 1e-6, 60) if h0_ref*n_ref < L else brentq(f, -60, -1e-6)
    s = np.arange(n + 1)/n
    return L*np.expm1(a*s)/np.expm1(a)


def _n(n_ref, N):
    n = n_ref*N/NREF
    if abs(n - round(n)) > 1e-9:
        raise ValueError(f"{n_ref} mailles de référence non compatibles avec N = {N}")
    return int(round(n))


def lignes_ilot(N, D, demi=False, amont=10.0, aval=20.0, lateral=20.0):
    """Îlot 3 x 3 : mailles D/N dans [-2,5 D ; 2,5 D], étirement au-delà.
    Vent vers +x et +y : amont à gauche et en bas, aval à droite et en haut."""
    h = 1.0/NREF
    q = 1.17
    uni = np.linspace(-2.5, 2.5, 5*N + 1)
    n_am, n_av = {10.0: 18, 6.0: 15, 20.0: 24, 30.0: 27}[amont], {20.0: 24, 10.0: 18, 30.0: 27}[aval]
    n_la = {20.0: 24, 10.0: 18, 30.0: 27}[lateral]
    g = troncon(amont, _n(n_am, N), n_am, q*h)
    d = troncon(aval, _n(n_av, N), n_av, 1.155*h)
    x = np.concatenate([-2.5 - g[::-1][:-1], uni, 2.5 + d[1:]])
    if demi:
        u = np.linspace(0, 2.5, 5*N//2 + 1)
        y = np.concatenate([u, 2.5 + troncon(10.0, _n(18, N), 18, q*h)[1:]])
    else:
        l = troncon(lateral, _n(n_la, N), n_la, 1.155*h)
        y = np.concatenate([-2.5 - g[::-1][:-1], uni, 2.5 + l[1:]])
    return x*D, y*D, lignes_z(N)*D


def lignes_z(N, sommet=10.0):
    """Hauteur : 9 mailles jusqu'à 0,25 D, 12 jusqu'au toit des immeubles, 12 jusqu'au
    sommet de la tour, 15 au-dessus. Le plan piéton (0,1 D) est dans la 5e maille."""
    z1 = troncon(0.25, _n(9, N), 9, 0.0209)
    z2 = 0.25 + troncon(0.75, _n(12, N), 12, 0.0385)
    z3 = np.linspace(1.0, 2.0, N + 1)
    z4 = 2.0 + troncon(sommet - 2.0, _n(15, N), 15, 1.2/NREF)
    return np.concatenate([z1, z2[1:], z3[1:], z4[1:]])


def lignes_tour_isolee(N, b):
    """Cas A de l'AIJ : tour b x b x 2b, demi-domaine, section de la soufflerie."""
    h = 1.0/18
    n = lambda m: int(round(m*N/18))
    x = np.concatenate([-0.5 - troncon(5.5, n(24), 24, 1.1*h)[::-1][:-1], np.linspace(-0.5, 0.5, N + 1),
                        0.5 + troncon(15.0, n(45), 45, 1.03*h)[1:]])
    y = np.concatenate([np.linspace(0, 0.5, N//2 + 1), 0.5 + troncon(6.375, n(27), 27, 1.08*h)[1:]])
    z = np.concatenate([troncon(0.5, n(15), 15, 0.022), 0.5 + np.linspace(0, 1.0, N + 1)[1:],
                        1.5 + troncon(0.5, n(12), 12, 0.052)[1:],
                        2.0 + troncon(9.25, n(27), 27, 0.034)[1:]])
    return x*b, y*b, z*b


# ------------------------------------------------------------------ géométries
def config_ilot(nom, D):
    """Boîtes (xmin, xmax, ymin, ymax, zmin, zmax, zone) et plaques sans épaisseur :
    auvents (xmin, xmax, ymin, ymax, z) et écrans ("x"|"y", position, début, fin, zmin, zmax)."""
    boites = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if (i, j) != (0, 0):
                boites.append((2*i - .5, 2*i + .5, 2*j - .5, 2*j + .5, 0, 1, "immeubles"))
    t = (-.5, .5, -.5, .5)
    auvents = []
    if nom == "vide":                       # 0D : parcelle libre (mesuré)
        pass
    elif nom == "immeuble":                 # 1D : immeuble de 20 m (mesuré)
        boites.append(t + (0, 1, "tour"))
    elif nom == "tour":                     # 2D : tour de 40 m (mesuré)
        boites.append(t + (0, 2, "tour"))
    elif nom == "tour30":                   # 1,5D : tour ramenée à 30 m
        boites.append(t + (0, 1.5, "tour"))
    elif nom == "auvent":                   # tour + auvent périphérique de 5 m à 5 m du sol
        boites.append(t + (0, 2, "tour"))
        auvents.append((-.75, .75, -.75, .75, .25))
    elif nom == "socle":                    # tour + socle d'un niveau débordant de 5 m
        boites.append(t + (0, 2, "tour"))
        boites.append((-.75, .75, -.75, .75, 0, .25, "socle"))
    elif nom == "ecrans":                   # tour + écrans de 5 m x 5 m prolongeant les façades aux angles
        boites.append(t + (0, 2, "tour"))
        for s in (-1, 1):
            for r in (-1, 1):
                a, b = sorted((.5*r, .75*r))
                auvents += [("y", .5*s, a, b, 0, .25), ("x", .5*s, a, b, 0, .25)]
    elif nom == "terrain":                  # domaine vide (homogénéité du profil)
        boites = []
    else:
        raise ValueError(nom)
    ech = lambda v: tuple(a*D if not isinstance(a, str) else a for a in v)
    return [ech(b) for b in boites], [ech(a) for a in auvents]


# ------------------------------------------------------------------ polyMesh
def entete(classe, objet, extra=""):
    return (f"FoamFile\n{{\n    version     2.0;\n    format      binary;\n"
            f"    arch        \"LSB;label=32;scalar=64\";\n    class       {classe};\n{extra}"
            f"    location    \"constant/polyMesh\";\n    object      {objet};\n}}\n\n").encode()


def construire(x, y, z, boites, auvents, patch_sol=None, types=None):
    """Retourne le maillage : points, faces (n x 4), owner, neighbour, patchs, cid."""
    nx, ny, nz = len(x) - 1, len(y) - 1, len(z) - 1
    xc, yc, zc = (0.5*(a[1:] + a[:-1]) for a in (x, y, z))
    zones = ["sol_approche", "sol_ilot"]
    solide = np.full((nx, ny, nz), -1, dtype=np.int16)
    noms_solides = []
    for b in boites:
        if b[6] not in noms_solides:
            noms_solides.append(b[6])
        for val, lig in ((b[0], x), (b[1], x), (b[2], y), (b[3], y), (b[4], z), (b[5], z)):
            if lig[0] - 1e-9 <= val <= lig[-1] + 1e-9 and np.min(np.abs(lig - val)) > 1e-7:
                raise ValueError(f"la face {val} d'un bâtiment n'est pas sur une ligne de grille")
        m = ((xc > b[0]) & (xc < b[1]))[:, None, None] & ((yc > b[2]) & (yc < b[3]))[None, :, None] \
            & ((zc > b[4]) & (zc < b[5]))[None, None, :]
        solide[m] = noms_solides.index(b[6])
    actif = solide < 0
    # numérotation : i le plus rapide, puis j, puis k
    cid = np.full((nx, ny, nz), -1, dtype=np.int64)
    ordre = actif.transpose(2, 1, 0).ravel()
    num = np.full(ordre.size, -1, dtype=np.int64)
    num[ordre] = np.arange(ordre.sum())
    cid = num.reshape(nz, ny, nx).transpose(2, 1, 0)
    pid = lambda i, j, k: i + (nx + 1)*(j + (ny + 1)*k)

    internes, bords = [], {}

    def ajoute_bord(nom, f, o):
        bords.setdefault(nom, []).append((f, o))

    def traiter(axe):
        n = [nx, ny, nz]
        forme = n.copy()
        forme[axe] += 1
        I, J, K = np.meshgrid(*[np.arange(m) for m in forme], indexing="ij")
        if axe == 0:
            F = np.stack([pid(I, J, K), pid(I, J + 1, K), pid(I, J + 1, K + 1), pid(I, J, K + 1)], -1)
        elif axe == 1:
            F = np.stack([pid(I, J, K), pid(I, J, K + 1), pid(I + 1, J, K + 1), pid(I + 1, J, K)], -1)
        else:
            F = np.stack([pid(I, J, K), pid(I + 1, J, K), pid(I + 1, J + 1, K), pid(I, J + 1, K)], -1)
        vide = [slice(None)]*3
        pad = [(0, 0)]*3
        pad[axe] = (1, 1)
        C = np.pad(cid, pad, constant_values=-2)
        S = np.pad(solide, pad, constant_values=-1)
        g, d = list(vide), list(vide)
        g[axe], d[axe] = slice(0, -1), slice(1, None)
        G, Dr, SG, SD = C[tuple(g)], C[tuple(d)], S[tuple(g)], S[tuple(d)]
        inter = (G >= 0) & (Dr >= 0)
        if axe == 2 and auvents:
            xf, yf = xc[I], yc[J]
            for a in auvents:
                if isinstance(a[0], str):
                    continue
                k0 = int(np.argmin(np.abs(z - a[4])))
                assert abs(z[k0] - a[4]) < 1e-7, "auvent hors d'une ligne de grille"
                m = inter & (K == k0) & (xf > a[0]) & (xf < a[1]) & (yf > a[2]) & (yf < a[3])
                ajoute_bord("auvent", F[m], G[m])                       # face supérieure : normale +z
                ajoute_bord("auvent", F[m][:, ::-1], Dr[m])             # face inférieure : normale -z
                inter &= ~m
        for a in auvents:                   # écrans verticaux : plans x = cste ou y = cste
            if a[0] != "xyz"[axe]:
                continue
            ind, lig = (I, x) if axe == 0 else (J, y)
            u = yc[J] if axe == 0 else xc[I]
            i0 = int(np.argmin(np.abs(lig - a[1])))
            assert abs(lig[i0] - a[1]) < 1e-7, "écran hors d'une ligne de grille"
            m = inter & (ind == i0) & (u > a[2]) & (u < a[3]) & (zc[K] > a[4]) & (zc[K] < a[5])
            ajoute_bord("ecrans", F[m], G[m])
            ajoute_bord("ecrans", F[m][:, ::-1], Dr[m])
            inter &= ~m
        internes.append((F[inter], G[inter], Dr[inter]))
        # parois de bâtiments
        for s, nom in enumerate(noms_solides):
            m = (G >= 0) & (SD == s)
            ajoute_bord(nom, F[m], G[m])
            m = (Dr >= 0) & (SG == s)
            ajoute_bord(nom, F[m][:, ::-1], Dr[m])
        # frontières du domaine
        bas = (I if axe == 0 else J if axe == 1 else K) == 0
        haut = (I if axe == 0 else J if axe == 1 else K) == n[axe]
        noms = [("ouest", "est"), ("sud", "nord"), ("sol", "haut")][axe]
        m = bas & (Dr >= 0)
        if axe == 2:
            xf, yf = xc[I[m]], yc[J[m]]
            il = patch_sol(xf, yf) if patch_sol else np.zeros(xf.shape, bool)
            ajoute_bord("sol_ilot", F[m][il][:, ::-1], Dr[m][il])
            ajoute_bord("sol_approche", F[m][~il][:, ::-1], Dr[m][~il])
        else:
            ajoute_bord(noms[0], F[m][:, ::-1], Dr[m])
        m = haut & (G >= 0)
        ajoute_bord(noms[1], F[m], G[m])

    for axe in (0, 1, 2):
        traiter(axe)
    F = np.concatenate([a[0] for a in internes])
    O = np.concatenate([a[1] for a in internes])
    V = np.concatenate([a[2] for a in internes])
    o = np.lexsort((V, O))
    faces, owner, neigh = [F[o]], [O[o]], V[o]
    patchs, debut = [], len(V)
    for nom in ["ouest", "est", "sud", "nord", "haut"] + zones + noms_solides + ["auvent", "ecrans"]:
        if nom not in bords:
            continue
        f = np.concatenate([a[0] for a in bords[nom]])
        w = np.concatenate([a[1] for a in bords[nom]])
        if len(w) == 0:
            continue
        o = np.argsort(w, kind="stable")
        faces.append(f[o])
        owner.append(w[o])
        ty = (types or {}).get(nom) or ("wall" if nom.startswith("sol") or nom in noms_solides
                                         or nom in ("auvent", "ecrans") else "patch")
        patchs.append(dict(nom=nom, type=ty, n=len(w), debut=debut))
        debut += len(w)
    faces, owner = np.concatenate(faces), np.concatenate(owner)
    # points utilisés seulement
    util = np.zeros((nx + 1)*(ny + 1)*(nz + 1), bool)
    util[faces.ravel()] = True
    renum = np.cumsum(util) - 1
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)[util]
    return dict(points=pts, faces=renum[faces], owner=owner, neigh=neigh, patchs=patchs,
                cid=cid, x=x, y=y, z=z, ncell=int(actif.sum()))


def ecrire(m, dossier):
    d = os.path.join(dossier, "constant", "polyMesh")
    os.makedirs(d, exist_ok=True)
    nf, nc = len(m["faces"]), m["ncell"]
    note = (f"    note        \"nPoints:{len(m['points'])}  nCells:{nc}  nFaces:{nf}  "
            f"nInternalFaces:{len(m['neigh'])}\";\n")
    with open(os.path.join(d, "points"), "wb") as fh:
        fh.write(entete("vectorField", "points"))
        fh.write(f"{len(m['points'])}\n(".encode() + m["points"].astype("<f8").tobytes() + b")\n")
    with open(os.path.join(d, "faces"), "wb") as fh:
        fh.write(entete("faceCompactList", "faces"))
        fh.write(f"{nf + 1}\n(".encode() + (4*np.arange(nf + 1)).astype("<i4").tobytes() + b")\n")
        fh.write(f"{4*nf}\n(".encode() + m["faces"].astype("<i4").tobytes() + b")\n")
    for nom, a in (("owner", m["owner"]), ("neighbour", m["neigh"])):
        with open(os.path.join(d, nom), "wb") as fh:
            fh.write(entete("labelList", nom, note))
            fh.write(f"{len(a)}\n(".encode() + a.astype("<i4").tobytes() + b")\n")
    with open(os.path.join(d, "boundary"), "w") as fh:
        fh.write("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       polyBoundaryMesh;\n"
                 "    location    \"constant/polyMesh\";\n    object      boundary;\n}\n\n"
                 f"{len(m['patchs'])}\n(\n")
        for p in m["patchs"]:
            fh.write(f"    {p['nom']}\n    {{\n        type            {p['type']};\n"
                     f"        nFaces          {p['n']};\n        startFace       {p['debut']};\n    }}\n")
        fh.write(")\n")
    np.savez_compressed(os.path.join(dossier, "constant", "grille.npz"), x=m["x"], y=m["y"], z=m["z"],
                        cid=m["cid"].astype(np.int32))
    with open(os.path.join(dossier, "constant", "patchs.json"), "w") as fh:
        json.dump(dict(ncell=nc, patchs=m["patchs"]), fh, indent=1)


def maillage_ilot(config, N, D=0.2, demi=False, **kw):
    x, y, z = lignes_ilot(N, D, demi, **kw)
    boites, auvents = config_ilot(config, D)
    if demi:                            # demi-domaine y >= 0 : les écrans du côté y < 0 sont l'image des autres
        auvents = [a for a in auvents if not isinstance(a[0], str)
                   or (a[0] == "y" and a[1] > y[0] + 1e-9) or (a[0] == "x" and a[3] > y[0] + 1e-9)]
    rayon = 3.0*D                       # au-delà : sol rugueux d'approche
    sol = lambda a, b: (np.abs(a) < rayon) & (np.abs(b) < rayon)
    return construire(x, y, z, boites, auvents, sol)


def maillage_tour_isolee(N, b=0.08):
    x, y, z = lignes_tour_isolee(N, b)
    return construire(x, y, z, [(-b/2, b/2, -b/2, b/2, 0, 2*b, "tour")], [])


def maillage_fetch(N, D=0.2, L=6.0, n=120, x0=2.5):
    """Canal vide 2D (une maille en y) : évolution du profil d'approche sur L mètres. L'îlot
    serait centré en x0 ; sa zone de sol (6 D) est un patch à part, comme dans les calculs 3D."""
    x = np.linspace(0, L, n + 1)
    return construire(x, np.array([0, D/N]), lignes_z(N)*D, [], [], lambda a, b: np.abs(a - x0) < 3*D,
                      dict(sud="empty", nord="empty"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dossier")
    ap.add_argument("--config", default="tour")
    ap.add_argument("--N", type=int, default=12)
    ap.add_argument("--demi", action="store_true")
    a = ap.parse_args()
    m = maillage_tour_isolee(a.N) if a.config == "isolee" else \
        maillage_fetch(a.N) if a.config == "fetch" else maillage_ilot(a.config, a.N, demi=a.demi)
    ecrire(m, a.dossier)
    q = lambda v: float(np.max(np.maximum(np.diff(v)[1:]/np.diff(v)[:-1], np.diff(v)[:-1]/np.diff(v)[1:])))
    print(f"{a.config} N={a.N} : {m['ncell']} mailles, {len(m['x'])-1} x {len(m['y'])-1} x {len(m['z'])-1}, "
          f"raison max x {q(m['x']):.3f} y {q(m['y']) if len(m['y'])>2 else 1:.3f} z {q(m['z']):.3f}")
    print("  patchs :", ", ".join(f"{p['nom']} {p['n']}" for p in m["patchs"]))
