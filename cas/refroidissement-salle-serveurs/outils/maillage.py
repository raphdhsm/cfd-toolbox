#!/usr/bin/env python3
"""
maillage.py -- maillage hexaédrique cartésien de la salle, écrit au format polyMesh binaire.

Tout, dans la salle, est une boîte alignée sur les axes : le maillage est un produit tensoriel de trois
listes de plans, dont on retire les mailles situées dans les baies, les climatiseurs et les armoires.
Portes, rideaux et panneaux sont des parois sans épaisseur (faces internes dédoublées). Les mailles
sont toutes des pavés droits : ni non-orthogonalité, ni distorsion.

Toutes les variantes d'une même finesse partagent les mêmes plans : un écart entre deux variantes ne
peut donc pas venir du maillage.

    python3 maillage.py <dossier> --h 0.075 [--config porte] [--arret 1 3]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import salle as S                                       # noqa: E402

ZRIDEAU = 2.65                                          # sommet des rideaux posés sur les baies
ZJEU = 3.10                                             # sommet des panneaux du confinement complet (jeu de 5 cm)
CONFIGS = ("ouvert", "porte", "rideaux", "complet")


def plans(retrait=0.0):
    """Plans imposés par la géométrie, communs à toutes les variantes (sauf celles avec retrait)."""
    x = {0.0, S.LX, 0.30, 0.60, S.XBAIES}
    for b in S.RANG:
        x |= set(S.ouverture(b)[:2])
    for d in (S.XCLIM, S.XSOUF):
        for v in d.values():
            x |= set(v)
    y = {0.0, S.LY, S.PCLIM, S.LY - S.PCLIM, *S.YA, *S.YB, 2.40}
    z = {0.0, S.LZ, *S.ZPLEIN, *S.Z6, *S.Z5, S.HBAIE, S.HCLIM, *S.ZCLIM, 2.00, ZRIDEAU, ZJEU}
    if retrait:
        y |= {S.YA[1] - retrait, S.YB[0] + retrait}
    return [np.array(sorted({round(v, 4) for v in s})) for s in (x, y, z)]


def lignes(h, retrait=0.0):
    """Découpe chaque intervalle en mailles égales, aussi proches que possible de h."""
    L = []
    for p in plans(retrait):
        a = [p[0]]
        for u, v in zip(p[:-1], p[1:]):
            n = max(1, int(round((v - u)/h)))
            a += list(u + (v - u)*np.arange(1, n + 1)/n)
        L.append(np.array(a))
    return L


def geometrie(config, arret=(), retrait=0.0):
    """Boîtes pleines, faces fonctionnelles et parois minces de la variante.

    retrait : profondeur du vide laissé dans la baie entre l'arrière des serveurs et la porte (m) ;
    l'air chaud sort alors des serveurs dans ce vide, ouvert sur le couloir de 0,09 à 2,00 m."""
    boites = []                                         # (x0, x1, y0, y1, z0, z1, zone)
    boites.append((S.XBAIES, S.LX, *S.YA, 0, S.HBAIE, "baies"))
    boites.append((S.XBAIES, S.LX, *S.YB, 0, S.HBAIE, "baies"))
    for c, (x0, x1) in S.XCLIM.items():
        y = (0, S.PCLIM) if S.MUR[c] == "y0" else (S.LY - S.PCLIM, S.LY)
        boites.append((x0, x1, *y, 0, S.HCLIM, "climatiseurs"))
    boites.append((0, 0.30, 0.60, 2.40, 0, S.HBAIE, "armoires"))              # tableau électrique
    boites.append((0, 0.60, S.YB[0], S.YB[1], 0, 2.00, "armoires"))            # onduleur

    # faces fonctionnelles : nom, axe normal, position, bornes des deux autres axes
    faces = []
    for b, (_, r) in S.RANG.items():
        x0, x1, z0, z1 = S.ouverture(b)
        yav, yar = (S.YA[0], S.YA[1]) if r == "A" else (S.YB[1], S.YB[0])
        faces.append((f"R{b}_avant", 1, yav, x0, x1, z0, z1))
        if retrait:
            yar, y0 = (yar - retrait, yar) if r == "A" else (yar + retrait, yar)
            boites.append((x0, x1, min(yar, y0), max(yar, y0), S.ZPLEIN[0], 2.00, "vide"))
        faces.append((f"R{b}_arriere", 1, yar, x0, x1, z0, z1))
    for c in S.XCLIM:
        if c in arret:                                  # climatiseur à l'arrêt : clapets fermés
            continue
        y0, y1 = (0, S.PCLIM) if S.MUR[c] == "y0" else (S.LY - S.PCLIM, S.LY)
        faces.append((f"C{c}_soufflage", 1, y1 if S.MUR[c] == "y0" else y0, *S.XSOUF[c], *S.ZCLIM))
        if config != "complet":
            faces.append((f"C{c}_reprise", 2, S.HCLIM, *S.XCLIM[c], y0, y1))
    if config == "complet":                             # reprise par un plénum, au-dessus du couloir chaud
        faces.append(("plenum", 2, S.LZ, S.XBAIES, S.LX, S.YA[1], S.YB[0]))

    # jour sous la porte de la salle : il fixe le niveau de pression et laisse l'air se dilater
    faces.append(("fuite", 0, 0.0, S.YA[1], S.YB[0], 0.0, 0.09))

    # parois minces : axe normal, position, bornes des deux autres axes
    minces = []
    ztop = {"ouvert": None, "porte": S.HBAIE, "rideaux": ZRIDEAU, "complet": ZJEU}[config]
    if ztop:
        minces.append((0, S.XBAIES, S.YA[1], S.YB[0], 0, ztop))                # porte (et son prolongement)
        if ztop > S.HBAIE:
            for y in (S.YA[1], S.YB[0]):
                minces.append((1, y, S.XBAIES, S.LX, S.HBAIE, ztop))           # rideaux au-dessus des baies
    return boites, faces, minces


# ------------------------------------------------------------------ polyMesh
def entete(classe, objet, extra=""):
    return (f"FoamFile\n{{\n    version     2.0;\n    format      binary;\n"
            f"    arch        \"LSB;label=32;scalar=64\";\n    class       {classe};\n{extra}"
            f"    location    \"constant/polyMesh\";\n    object      {objet};\n}}\n\n").encode()


def surligne(v, lig):
    if np.min(np.abs(lig - v)) > 1e-6:
        raise ValueError(f"le plan {v} n'est pas une ligne de grille")


def construire(x, y, z, boites, fonctions, minces):
    nx, ny, nz = len(x) - 1, len(y) - 1, len(z) - 1
    C1 = [0.5*(a[1:] + a[:-1]) for a in (x, y, z)]
    xc, yc, zc = C1
    solide = np.full((nx, ny, nz), -1, dtype=np.int16)
    zones = ["baies", "climatiseurs", "armoires"]
    for b in boites:
        for v, lig in zip(b[:6], (x, x, y, y, z, z)):
            surligne(v, lig)
        solide[((xc > b[0]) & (xc < b[1]))[:, None, None] & ((yc > b[2]) & (yc < b[3]))[None, :, None]
               & ((zc > b[4]) & (zc < b[5]))[None, None, :]] = -1 if b[6] == "vide" else zones.index(b[6])
    actif = solide < 0
    # numérotation : i le plus rapide, puis j, puis k
    ordre = actif.transpose(2, 1, 0).ravel()
    num = np.full(ordre.size, -1, dtype=np.int64)
    num[ordre] = np.arange(ordre.sum())
    cid = num.reshape(nz, ny, nx).transpose(2, 1, 0)
    pid = lambda i, j, k: i + (nx + 1)*(j + (ny + 1)*k)

    internes, bords = [], {}

    def bord(nom, f, o):
        if len(o):
            bords.setdefault(nom, []).append((f, o))

    for axe in (0, 1, 2):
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
        pad = [(0, 0)]*3
        pad[axe] = (1, 1)
        C = np.pad(cid, pad, constant_values=-2)
        Z = np.pad(solide, pad, constant_values=-1)
        g, d = [slice(None)]*3, [slice(None)]*3
        g[axe], d[axe] = slice(0, -1), slice(1, None)
        G, D, ZG, ZD = C[tuple(g)], C[tuple(d)], Z[tuple(g)], Z[tuple(d)]
        pos = (x[I] if axe == 0 else y[J] if axe == 1 else z[K])
        u, v = [(yc[J] if axe == 0 else xc[I]), (zc[K] if axe != 2 else yc[J])]
        inter = (G >= 0) & (D >= 0)
        for a in minces:
            if a[0] != axe:
                continue
            surligne(a[1], (x, y, z)[axe])
            m = inter & (np.abs(pos - a[1]) < 1e-6) & (u > a[2]) & (u < a[3]) & (v > a[4]) & (v < a[5])
            bord("panneaux", F[m], G[m])
            bord("panneaux", F[m][:, ::-1], D[m])
            inter &= ~m
        internes.append((F[inter], G[inter], D[inter]))
        # faces de bord : fluide d'un seul côté
        for cote, own, fl in ((G, G, F), (D, D, F[..., ::-1])):
            autre, zone = (D, ZD) if cote is G else (G, ZG)
            m = (cote >= 0) & (autre < 0)
            nom = np.full(m.shape, "", dtype="U16")
            nom[m] = "murs"
            for s, zz in enumerate(zones):
                nom[m & (zone == s)] = zz
            if axe == 2:
                nom[m & (np.abs(pos) < 1e-6)] = "sol"
                nom[m & (np.abs(pos - z[-1]) < 1e-6)] = "plafond"
            for f in fonctions:
                if f[1] != axe:
                    continue
                for w, lig in zip(f[2:], ((x, y, z)[axe], (x, y)[axe == 0], (x, y)[axe == 0], (y, z)[axe != 2], (y, z)[axe != 2])):
                    surligne(w, lig)
                nom[m & (np.abs(pos - f[2]) < 1e-6) & (u > f[3]) & (u < f[4]) & (v > f[5]) & (v < f[6])] = f[0]
            for q in np.unique(nom[m]):
                w = m & (nom == q)
                bord(str(q), fl[w], own[w])

    F, O, V = (np.concatenate([a[i] for a in internes]) for i in range(3))
    o = np.lexsort((V, O))
    faces, owner, neigh = [F[o]], [O[o]], V[o]
    patchs, debut = [], len(V)
    parois = ["murs", "sol", "plafond"] + zones + ["panneaux"]
    for nom in [f[0] for f in fonctions] + parois:
        if nom not in bords:
            if nom not in parois:
                raise ValueError(f"face {nom} vide")
            continue
        f = np.concatenate([a[0] for a in bords[nom]])
        w = np.concatenate([a[1] for a in bords[nom]])
        o = np.argsort(w, kind="stable")
        faces.append(f[o])
        owner.append(w[o])
        patchs.append(dict(nom=nom, type="wall" if nom in parois else "patch", n=len(w), debut=debut))
        debut += len(w)
    faces, owner = np.concatenate(faces), np.concatenate(owner)
    util = np.zeros((nx + 1)*(ny + 1)*(nz + 1), bool)
    util[faces.ravel()] = True
    renum = np.cumsum(util) - 1
    Zp, Yp, Xp = np.meshgrid(z, y, x, indexing="ij")
    pts = np.stack([Xp.ravel(), Yp.ravel(), Zp.ravel()], 1)[util]
    return dict(points=pts, faces=renum[faces], owner=owner, neigh=neigh, patchs=patchs, cid=cid,
                x=x, y=y, z=z, ncell=int(actif.sum()))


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
    # géométrie des faces de bord, pour relire les champs aux limites sans OpenFOAM
    bd = {}
    P, F = m["points"], m["faces"]
    for p in m["patchs"]:
        q = P[F[p["debut"]:p["debut"] + p["n"]]]
        c = q.mean(1)
        a = np.linalg.norm(np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]), axis=1)/2
        bd["c_" + p["nom"]], bd["a_" + p["nom"]] = c, a
    np.savez_compressed(os.path.join(dossier, "constant", "grille.npz"), x=m["x"], y=m["y"], z=m["z"],
                        cid=m["cid"].astype(np.int32), **bd)
    with open(os.path.join(dossier, "constant", "patchs.json"), "w") as fh:
        json.dump(dict(ncell=nc, patchs=m["patchs"]), fh, indent=1)


def maillage(h=0.075, config="porte", arret=(), retrait=0.0):
    return construire(*lignes(h, retrait), *geometrie(config, arret, retrait))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dossier")
    ap.add_argument("--h", type=float, default=0.075)
    ap.add_argument("--config", default="porte", choices=CONFIGS)
    ap.add_argument("--arret", type=int, nargs="*", default=())
    ap.add_argument("--retrait", type=float, default=0.0)
    a = ap.parse_args()
    m = maillage(a.h, a.config, tuple(a.arret), a.retrait)
    ecrire(m, a.dossier)
    d = [np.diff(m[c]) for c in "xyz"]
    print(f"{a.config} h={a.h} : {m['ncell']} mailles, {len(d[0])} x {len(d[1])} x {len(d[2])}, "
          f"pas de {min(v.min() for v in d)*100:.1f} à {max(v.max() for v in d)*100:.1f} cm")
    print("  " + ", ".join(f"{p['nom']} {p['n']}" for p in m["patchs"]))
