# -*- coding: utf-8 -*-
"""
Etape 2 bis : foil.med  ->  constant/polyMesh (OpenFOAM).

Pourquoi pas ExportUNV + ideasUnvToFoam ? Le format UNV ne connait pas les
pyramides, il perd du temps en ASCII et il oublie les types de patchs. Ici on
ecrit directement points / faces / owner / neighbour / boundary, en metres.

Se lance dans le Python de SALOME (il contient MEDCoupling et numpy) :
    salome shell -- python3 outils/maillage/vers_openfoam.py calculs/foil_moyen/maillage/foil.med calculs/foil_moyen/maillage
"""
import math
import os
import sys
import time

import numpy as np

try:
    import medcoupling as mc
except ImportError:                                  # anciennes versions de SALOME
    import MEDLoader as mc

# faces de chaque type de maille, dans la numerotation MED ; l'orientation est
# de toute facon verifiee puis corrigee plus bas par la geometrie
MAILLES = {
    14: ("tétraèdre", 4, [(0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0)]),
    15: ("pyramide", 5, [(0, 1, 2, 3), (0, 4, 1), (1, 4, 2), (2, 4, 3), (3, 4, 0)]),
    16: ("prisme", 6, [(0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)]),
    18: ("hexaèdre", 8, [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]),
}
TYPES = {"symetrie": "symmetryPlane", "aile": "wall", "stab": "wall", "fuselage": "wall", "mat": "wall"}
ORDRE = ["aile", "stab", "fuselage", "mat", "entree", "sortie", "symetrie", "lointain", "surface"]


def connectivite(m):
    c = m.getNodalConnectivity().toNumPyArray()
    i = m.getNodalConnectivityIndex().toNumPyArray()
    return c, i


def cle(noeuds):
    """cle d'une face = ses noeuds tries (le 4e vaut -1 pour un triangle)"""
    return np.sort(noeuds, axis=1)


def entete(classe, objet, note=None):
    n = '    note        "%s";\n' % note if note else ""
    return ("FoamFile\n{\n    format      ascii;\n    class       %s;\n%s    location    \"constant/polyMesh\";\n"
            "    object      %s;\n}\n\n" % (classe, n, objet))


# ---------------------------------------------------------------------- RETOUCHES
# Un mailleur automatique laisse toujours quelques tetraedres ecrases (des "slivers"), surtout
# en bout d'aile, coinces contre le dessus des couches. Leurs faces sont vues presque de profil
# par la maille voisine, et une seule suffit a faire echouer checkMesh ou diverger un calcul.
# OpenFOAM accepte les polyedres : on fusionne donc chaque fautif avec une de ses voisines.

def biais(ecart, d, sommets, cf, part):
    """le "skewness" de checkMesh : ecart au centre de face / demi-largeur de la face dans cette direction"""
    n = np.linalg.norm(ecart, axis=1)
    dire = ecart / np.maximum(n, 1e-300)[:, None]
    large = np.abs(np.einsum("ik,ijk->ij", dire, sommets - cf[:, None, :])).max(axis=1)
    return n / np.maximum(np.maximum(large, part * np.linalg.norm(d, axis=1)), 1e-300)


def centres(C, listes, aire, cf, ncell):
    """centre des mailles, calcule comme le fait OpenFOAM (par pyramides)"""
    n, est = np.zeros(ncell), np.zeros((ncell, 3))
    for f in listes:
        n += np.bincount(C[f], minlength=ncell)
        for k in range(3):
            est[:, k] += np.bincount(C[f], cf[f, k], ncell)
    est /= np.maximum(n, 1)[:, None]
    som, X = np.zeros(ncell), np.zeros((ncell, 3))
    for f in listes:
        c = C[f]
        pyr = np.einsum("ij,ij->i", aire[f], cf[f] - est[c])
        som += np.bincount(c, pyr, ncell)
        for k in range(3):
            X[:, k] += np.bincount(c, pyr * (0.75 * cf[f, k] + 0.25 * est[c, k]), ncell)
    som[som == 0] = 1e-300
    return X / som[:, None]


def controle(S, f, xp, xv, coins):
    """pour des faces internes : angle de non-orthogonalite, les pyramides sont-elles positives,
    skewness, et poids d'interpolation (0,5 = face a mi-chemin des deux centres, 0 = collee a l'un d'eux)"""
    d = xv - xp
    Sd = np.einsum("ij,ij->i", S, d)
    angle = np.degrees(np.arccos(np.clip(Sd / np.maximum(np.linalg.norm(S, axis=1) * np.linalg.norm(d, axis=1), 1e-300), -1, 1)))
    a = f - xp
    h = np.einsum("ij,ij->i", S, a)
    h2 = np.einsum("ij,ij->i", S, xv - f)
    droit = (h > 0) & (h2 > 0)
    poids = np.minimum(np.abs(h), np.abs(h2)) / np.maximum(np.abs(h) + np.abs(h2), 1e-300)
    ecart = a - (h / np.where(np.abs(Sd) < 1e-300, 1e-300, Sd))[:, None] * d
    return angle, droit, biais(ecart, d, coins, f, 0.2), poids


def controle_bord(S, f, x, coins):
    n = S / np.maximum(np.linalg.norm(S, axis=1), 1e-300)[:, None]
    a = f - x
    h = np.einsum("ij,ij->i", n, a)
    return h > 0, biais(a - h[:, None] * n, h[:, None] * n, coins, f, 0.4)


def note(angle, droit, sk, poids=0.5):
    """une seule note par face : l'angle, aggrave si la face est retournee, trop biaisee, ou collee au
    centre d'une maille minuscule. checkMesh ne signale ce dernier cas qu'avec -allGeometry, mais c'est
    lui qui fait diverger : le gradient de pression y est divise par un volume presque nul."""
    n = angle + np.where(droit, 0.0, 200.0) + np.where(sk > 3.9, 100.0 + sk, 0.0)
    return np.maximum(n, np.where(poids < 0.06, 85.0 + 7.0 * (1 - poids / 0.06), 0.0))


def reparer(C, prop, vois, bord, aire, cf, F, pts, ncell, limite=85.0, bloc=400000):
    """
    Fusionne chaque maille fautive avec celle de ses voisines qui donne le meilleur
    resultat local, et seulement si ce resultat est meilleur qu'avant.
    Rend le nouveau numero de chaque maille et le nombre de mailles absorbees.
    """
    # --- 1. controle de toutes les faces, par blocs
    coins = lambda f: pts[np.where(F[f] >= 0, F[f], F[f][:, :1])]
    X = centres(C, (prop, vois, bord), aire, cf, ncell)
    fautives, n_faces, angle_max = [], 0, 0.0
    for i in range(0, len(prop), bloc):
        p, v = prop[i:i + bloc], vois[i:i + bloc]
        a, droit, sk, poids = controle(aire[p], cf[p], X[C[p]], X[C[v]], coins(p))
        k = np.nonzero(note(a, droit, sk, poids) > limite)[0]
        fautives += [C[p[k]], C[v[k]]]; n_faces += len(k); angle_max = max(angle_max, a.max())
    droit, sk = controle_bord(aire[bord], cf[bord], X[C[bord]], coins(bord))
    k = np.nonzero(note(0.0 * sk, droit, sk) > limite)[0]
    fautives.append(C[bord[k]]); n_faces += len(k)
    fautives = np.unique(np.concatenate(fautives)).tolist()
    if not fautives:
        return np.arange(ncell), 0

    # --- 2. faces de chaque maille (k >= 0 : face interne ; -1-k : face de bord), lues a la demande
    n1, n2 = len(prop), len(bord)
    a_qui = np.concatenate([C[prop], C[vois], C[bord]])
    code = np.concatenate([np.arange(n1), np.arange(n1), -1 - np.arange(n2)])[np.argsort(a_qui, kind="stable")]
    debut = np.concatenate([[0], np.cumsum(np.bincount(a_qui, minlength=ncell))])
    del a_qui
    faces, cotes, geo, centre_de = {}, {}, {}, {}

    def faces_de(m):
        if m not in faces:
            faces[m] = set(code[debut[m]:debut[m + 1]].tolist())
        return faces[m]

    def geometrie(k):
        if k not in geo:
            f = prop[k] if k >= 0 else bord[-1 - k]
            geo[k] = aire[f].tolist() + cf[f].tolist() + [pts[q].tolist() for q in F[f] if q >= 0]
            cotes[k] = [int(C[prop[k]]), int(C[vois[k]])] if k >= 0 else [int(C[bord[-1 - k]]), None]
        return geo[k]

    def position(m):
        if m not in centre_de:
            centre_de[m] = X[m].tolist()
        return centre_de[m]

    def centre(ks, moi):
        """centre d'une maille (eventuellement fusionnee) decrite par ses faces, comme OpenFOAM"""
        L = []
        for k in ks:
            g = geometrie(k); s = 1.0 if cotes[k][0] in moi else -1.0
            L.append((s * g[0], s * g[1], s * g[2], g[3], g[4], g[5]))
        n = float(len(L))
        ex, ey, ez = sum(l[3] for l in L) / n, sum(l[4] for l in L) / n, sum(l[5] for l in L) / n
        w = x = y = z = 0.0
        for Sx, Sy, Sz, fx, fy, fz in L:
            v = Sx * (fx - ex) + Sy * (fy - ey) + Sz * (fz - ez)
            w += v; x += v * (0.75 * fx + 0.25 * ex); y += v * (0.75 * fy + 0.25 * ey); z += v * (0.75 * fz + 0.25 * ez)
        return [x / w, y / w, z / w] if w > 0 else None

    def note_maille(ks, moi, c, plafond=1e9):
        """pire note parmi les faces d'une maille de centre c (memes regles que note) ; s'arrete au-dela du plafond"""
        pire = 0.0
        for k in ks:
            g = geometrie(k); Sx, Sy, Sz, fx, fy, fz = g[:6]
            o, v = cotes[k]
            if v is None:                                      # face de bord
                S = math.sqrt(Sx * Sx + Sy * Sy + Sz * Sz) or 1e-300
                nx, ny, nz = Sx / S, Sy / S, Sz / S
                ax, ay, az = fx - c[0], fy - c[1], fz - c[2]
                h = nx * ax + ny * ay + nz * az
                n = 0.0 if h > 0 else 200.0
                ex, ey, ez, d, part, poids = ax - h * nx, ay - h * ny, az - h * nz, abs(h), 0.4, 0.5
            else:
                P, V = (c, position(v)) if o in moi else (position(o), c)
                dx, dy, dz = V[0] - P[0], V[1] - P[1], V[2] - P[2]
                ax, ay, az = fx - P[0], fy - P[1], fz - P[2]
                S, d = math.sqrt(Sx * Sx + Sy * Sy + Sz * Sz), math.sqrt(dx * dx + dy * dy + dz * dz)
                Sd = Sx * dx + Sy * dy + Sz * dz
                h1 = Sx * ax + Sy * ay + Sz * az
                h2 = Sd - h1
                n = math.degrees(math.acos(max(-1.0, min(1.0, Sd / max(S * d, 1e-300)))))
                if h1 <= 0 or h2 <= 0:
                    n += 200.0
                t = h1 / (Sd or 1e-300)
                ex, ey, ez, part = ax - t * dx, ay - t * dy, az - t * dz, 0.2
                poids = min(abs(h1), abs(h2)) / max(abs(h1) + abs(h2), 1e-300)
            e = math.sqrt(ex * ex + ey * ey + ez * ez)
            if e > 3.9 * part * d:                             # sinon le biais ne peut pas depasser la limite
                large = max(abs(ex * (q[0] - fx) + ey * (q[1] - fy) + ez * (q[2] - fz)) for q in g[6:]) / e
                sk = e / max(large, part * d, 1e-300)
                if sk > 3.9:
                    n += 100.0 + sk
            if poids < 0.06:
                n = max(n, 85.0 + 7.0 * (1 - poids / 0.06))
            pire = max(pire, n)
            if pire > plafond:
                break
        return pire

    def voisines(ks, moi):
        for k in ks:
            geometrie(k)
        return {q for k in ks for q in cotes[k] if q is not None and q not in moi}

    # --- 3. une fusion a la fois, la meilleure de toutes
    chef, absorbees = {}, 0
    file = fautives
    for tour in range(8):
        suite = []
        for m in file:
            if m in chef:
                continue
            ks = faces_de(m)
            for k in ks:
                geometrie(k)
            actuel = note_maille(ks, (m,), position(m))
            if actuel <= limite:
                continue
            essais = []
            for o in voisines(ks, (m,)):
                kk = ks ^ faces_de(o); c = centre(kk, (m, o))
                if c:
                    essais.append((note_maille(kk, (m, o), c), (m, o), kk, c))
            essais.sort(key=lambda t: t[0])
            if tour and (not essais or essais[0][0] > actuel - 0.5):      # bloquee a deux : on essaie a trois
                for _, g2, kk2, _ in essais[:4]:
                    for o in voisines(kk2, g2):
                        kk = kk2 ^ faces_de(o); c = centre(kk, g2 + (o,))
                        if c:
                            essais.append((note_maille(kk, g2 + (o,), c, essais[0][0]), g2 + (o,), kk, c))
                essais.sort(key=lambda t: t[0])
            if essais and essais[0][0] < actuel - 0.5:
                n, g, kk, c = essais[0]
                a = min(g)
                for o in g:
                    if o != a:
                        chef[o] = a; absorbees += 1; faces.pop(o, None)
                for k in kk:
                    cotes[k] = [a if q in g else q for q in cotes[k]]
                faces[a] = kk; centre_de[a] = c
                suite.append(a)
            elif not tour:
                suite.append(m)
        file = suite
        if not file:
            break

    # --- 4. bilan
    def tete(i):
        while i in chef:
            i = chef[i]
        return i
    rep = np.arange(ncell)
    for i in chef:
        rep[i] = tete(i)
    fin = [note_maille(faces_de(a), (a,), position(a)) for a in {tete(m) for m in fautives}]
    if absorbees or any(n > 90 for n in fin):
        print("   retouche : %d faces hors tolérance (inclinaison max %.0f°) -> %d mailles absorbées par leur voisine ; il reste %d mailles limites, dont %d vrais défauts"
              % (n_faces, angle_max, absorbees, sum(n > limite for n in fin), sum(n > 90 for n in fin)))
    numero = np.cumsum(np.bincount(rep, minlength=ncell) > 0) - 1
    return numero[rep], absorbees


def convertir(fichier_med, cas, echelle=1e-3):
    t0 = time.time()
    med = mc.MEDFileUMesh.New(fichier_med)
    pts = med.getCoords().toNumPyArray().astype(float) * echelle
    vol = med.getMeshAtLevel(0)
    c, idx = connectivite(vol)
    types = c[idx[:-1]]
    ncell = len(types)
    print("   %d points, %d mailles" % (len(pts), ncell))

    # --- toutes les faces de toutes les mailles
    F, C = [], []
    centre = np.zeros((ncell, 3))
    for t in np.unique(types):
        if t not in MAILLES:
            raise SystemExit("type de maille non géré : %d" % t)
        nom, nn, faces = MAILLES[t]
        ids = np.nonzero(types == t)[0]
        conn = c[idx[ids][:, None] + 1 + np.arange(nn)]
        centre[ids] = pts[conn].mean(axis=1)
        for f in faces:
            q = np.full((len(ids), 4), -1, dtype=np.int32)
            q[:, :len(f)] = conn[:, list(f)]
            F.append(q); C.append(ids)
        print("      %-10s %9d" % (nom, len(ids)))
    F, C = np.concatenate(F), np.concatenate(C)

    # --- faces degenerees (noeud double) : a signaler plutot qu'a cacher
    # --- orientation : la normale doit sortir de la maille
    a, b, d = pts[F[:, 0]], pts[F[:, 1]], pts[F[:, 2]]
    tri = F[:, 3] < 0
    e = np.where(tri[:, None], a, pts[np.maximum(F[:, 3], 0)])
    normale = np.where(tri[:, None], np.cross(b - a, d - a), np.cross(d - a, e - b))
    cf = np.where(tri[:, None], (a + b + d) / 3, (a + b + d + e) / 4)
    mauvais = np.einsum("ij,ij->i", normale, cf - centre[C]) < 0
    G = F.copy()
    G[mauvais & tri, 1], G[mauvais & tri, 2] = F[mauvais & tri, 2], F[mauvais & tri, 1]
    G[mauvais & ~tri, 1], G[mauvais & ~tri, 3] = F[mauvais & ~tri, 3], F[mauvais & ~tri, 1]
    F = G
    del G, a, b, d, e, normale, cf, mauvais

    # --- appariement des faces internes
    K = cle(F)
    o = np.lexsort((C, K[:, 3], K[:, 2], K[:, 1], K[:, 0]))
    Ks = K[o]
    pareil = np.all(Ks[1:] == Ks[:-1], axis=1)
    i1 = np.nonzero(pareil)[0]
    if len(i1) > 1 and np.any(np.diff(i1) == 1):
        raise SystemExit("maillage non conforme : une face est partagée par plus de deux mailles")
    prop, vois = o[i1], o[i1 + 1]                     # C croissant : proprietaire = plus petit indice
    seul = np.ones(len(o), bool); seul[i1] = False; seul[i1 + 1] = False
    bord = o[seul]
    del K, Ks, o, pareil, seul, i1

    # --- vecteur aire et centre de chaque face (memes formules qu'OpenFOAM)
    a, b, d = pts[F[:, 0]], pts[F[:, 1]], pts[F[:, 2]]
    aire = 0.5 * np.cross(b - a, d - a)
    cf = (a + b + d) / 3
    del a, b, d
    q = np.nonzero(F[:, 3] >= 0)[0]
    if len(q):
        P = pts[F[q]]                                # quadrangles : 4 triangles autour du milieu
        m = P.mean(axis=1)
        n4 = [0.5 * np.cross(P[:, (k + 1) % 4] - P[:, k], m - P[:, k]) for k in range(4)]
        w4 = [np.linalg.norm(n, axis=1) for n in n4]
        aire[q] = sum(n4)
        cf[q] = sum(w[:, None] * (P[:, k] + P[:, (k + 1) % 4] + m) / 3 for k, w in enumerate(w4)) / np.maximum(sum(w4), 1e-300)[:, None]

    # --- fusion des quelques mailles ecrasees
    absorbees = 0
    for passe in range(4):                           # une fusion peut gener une voisine : on recontrole tout
        numero, n = reparer(C, prop, vois, bord, aire, cf, F, pts, ncell)
        if not n:
            break
        absorbees += n
        ncell -= n
        C = numero[C]
        garde = C[prop] != C[vois]
        prop, vois = prop[garde], vois[garde]
        inverse = C[prop] > C[vois]
        prop, vois = np.where(inverse, vois, prop), np.where(inverse, prop, vois)
    del aire, cf

    s = np.lexsort((C[vois], C[prop]))
    prop, vois = prop[s], vois[s]
    print("   %d faces internes, %d faces de bord" % (len(prop), len(bord)))

    # --- rangement des faces de bord dans les patchs (groupes SALOME)
    surf = med.getMeshAtLevel(-1)
    cs, ids = connectivite(surf)
    nf = len(ids) - 1
    taille = np.diff(ids) - 1
    S = np.full((nf, 4), -1, dtype=np.int64)
    for k in (3, 4):
        r = np.nonzero(taille == k)[0]
        S[np.ix_(r, np.arange(k))] = cs[ids[r][:, None] + 1 + np.arange(k)]
    num = {n: i for i, n in enumerate(ORDRE)}
    patch_surf = np.full(nf, -1)
    for g in med.getGroupsOnSpecifiedLev(-1):
        if g in num:
            patch_surf[med.getGroupArr(-1, g).toNumPyArray()] = num[g]
    # jointure par cle
    KS = cle(S); KB = cle(F[bord])
    tout = np.concatenate([KS, KB]); origine = np.concatenate([np.zeros(len(KS), int), np.ones(len(KB), int)])
    o2 = np.lexsort((origine, tout[:, 3], tout[:, 2], tout[:, 1], tout[:, 0]))
    ts = tout[o2]
    m = np.nonzero(np.all(ts[1:] == ts[:-1], axis=1) & (origine[o2][:-1] == 0) & (origine[o2][1:] == 1))[0]
    patch_bord = np.full(len(KB), -1)
    patch_bord[o2[m + 1] - len(KS)] = patch_surf[o2[m]]
    # un sommet peut se retrouver enferme dans une maille fusionnee : on l'enleve
    if absorbees:
        utiles = np.zeros(len(pts), bool)
        q = F[np.concatenate([prop, bord])]
        utiles[q[q >= 0]] = True
        if not utiles.all():
            nouveau = np.cumsum(utiles) - 1
            F = np.where(F >= 0, nouveau[np.maximum(F, 0)], -1)
            pts = pts[utiles]
    perdu = int((patch_bord < 0).sum())
    if perdu:
        raise SystemExit("%d faces de bord n'appartiennent à aucun groupe" % perdu)
    s = np.lexsort((C[bord], patch_bord))
    bord, patch_bord = bord[s], patch_bord[s]

    # --- ecriture
    rep = os.path.join(cas, "constant", "polyMesh")
    if not os.path.isdir(rep):
        os.makedirs(rep)
    for f in ("pointZones", "faceZones", "cellZones", "sets"):
        if os.path.exists(os.path.join(rep, f)) and not os.path.isdir(os.path.join(rep, f)):
            os.remove(os.path.join(rep, f))
    note = "nPoints: %d nCells: %d nFaces: %d nInternalFaces: %d" % (len(pts), ncell, len(prop) + len(bord), len(prop))
    with open(os.path.join(rep, "points"), "w") as f:
        f.write(entete("vectorField", "points") + "%d\n(\n" % len(pts))
        np.savetxt(f, pts, fmt="(%.10g %.10g %.10g)"); f.write(")\n")
    toutes = np.concatenate([prop, bord])
    with open(os.path.join(rep, "faces"), "w") as f:
        f.write(entete("faceList", "faces") + "%d\n(\n" % len(toutes))
        for i in range(0, len(toutes), 200000):
            f.write("".join("3(%d %d %d)\n" % (q[0], q[1], q[2]) if q[3] < 0 else "4(%d %d %d %d)\n" % tuple(q)
                            for q in F[toutes[i:i + 200000]].tolist()))
        f.write(")\n")
    for nom, v in (("owner", np.concatenate([C[prop], C[bord]])), ("neighbour", C[vois])):
        with open(os.path.join(rep, nom), "w") as f:
            f.write(entete("labelList", nom, note) + "%d\n(\n" % len(v))
            np.savetxt(f, v, fmt="%d"); f.write(")\n")
    with open(os.path.join(rep, "boundary"), "w") as f:
        presents = [i for i in range(len(ORDRE)) if (patch_bord == i).any()]             # une aile seule n'a ni stab, ni mat
        f.write(entete("polyBoundaryMesh", "boundary") + "%d\n(\n" % len(presents))
        debut = len(prop)
        for i in presents:
            nom, k = ORDRE[i], int((patch_bord == i).sum())
            f.write("    %s\n    {\n        type            %s;\n        nFaces          %d;\n        startFace       %d;\n    }\n"
                    % (nom, TYPES.get(nom, "patch"), k, debut))
            debut += k
        f.write(")\n")
    print("   écrit : %s (%.0f s)" % (rep, time.time() - t0))
    return ncell


if __name__ == "__main__":
    convertir(sys.argv[1], sys.argv[2])
