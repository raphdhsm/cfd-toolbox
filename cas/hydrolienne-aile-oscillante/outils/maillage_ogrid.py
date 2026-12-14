#!/usr/bin/env python3
"""
maillage_ogrid.py -- O-grid 2D structuré autour d'un profil NACA 00xx,
écrit directement au format polyMesh d'OpenFOAM (une maille d'épaisseur).

Principe
--------
* Peau : NACA 00tt à bord de fuite fermé (coefficient -0.1036), pivot
  (axe de tangage) placé à l'origine, à x_p = c/3 du bord d'attaque.
  Répartition des points par une densité continue rho(u) le long de
  l'abscisse curviligne de chaque face (resserrement BA et BF).
* Lignes j (couronnes) : courbes parallèles à la peau (marche à pas
  croissants le long de la normale locale). Le profil étant convexe,
  le front ne se recoupe jamais ; le coin du BF s'arrondit naturellement.
* Lignes i (rayons) : à chaque pas, les points sont redistribués le long
  du nouveau front (spline périodique) selon une fraction d'abscisse
  curviligne qui glisse de la répartition de peau (près de la paroi,
  orthogonalité) vers une répartition uniforme (champ lointain).
* Famille de maillages : toutes les longueurs caractéristiques sont
  multipliées par un facteur d'échelle s (s=1 moyen, s=1.5 grossier,
  s=1/1.5 fin) ; les fonctions de répartition restent identiques, d'où
  un raffinement systématique (N.ln(r) constant, cf. règle 5).

Usage
-----
    python3 maillage_ogrid.py <cas> --scale 1.0 [--R 40] [--info]
"""
import argparse
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

# --------------------------------------------------------------------------
# Paramètres de référence (niveau "moyen", s = 1)
# --------------------------------------------------------------------------
REF = dict(
    t=0.15,          # épaisseur relative (NACA 0015)
    x_pivot=1/3,     # position du pivot depuis le BA (en cordes)
    n_side=150,      # intervalles par face (peau entière : 2*n_side)
    A_le=2.5, lam_le=0.04,   # densité supplémentaire au BA
    A_te=1.5, lam_te=0.04,   # densité supplémentaire au BF
    d1=0.002,        # hauteur de première maille
    alpha1=0.08,     # croissance près paroi  (Delta = d1 + alpha1*d)
    d_near=0.025,    # pas radial du plateau (zone proche)
    d_plateau=1.5,   # distance jusqu'à laquelle le plateau est maintenu
    alpha2=0.10,     # croissance en champ lointain
    d_blend=1.5,     # distance de bascule vers la répartition uniforme
    span=1.0,        # envergure (épaisseur de la couche de mailles)
    Nr_ref=138,      # intervalles radiaux au niveau moyen (divisible par 6)
)


def naca00_half(x, t):
    """Demi-épaisseur NACA 4 chiffres symétrique, bord de fuite fermé."""
    return 5*t*(0.2969*np.sqrt(x) - 0.1260*x - 0.3516*x**2
                + 0.2843*x**3 - 0.1036*x**4)


def side_points(n, t, A_le, lam_le, A_te, lam_te):
    """n+1 points d'une face, du BA (u=0) au BF (u=1), en coordonnées profil."""
    beta = np.linspace(0, np.pi, 40001)
    xf = 0.5*(1 - np.cos(beta))
    yf = naca00_half(xf, t)
    ds = np.hypot(np.diff(xf), np.diff(yf))
    s = np.concatenate([[0], np.cumsum(ds)])
    u = s/s[-1]
    rho = 1 + A_le*np.exp(-u/lam_le) + A_te*np.exp(-(1 - u)/lam_te)
    C = np.concatenate([[0], np.cumsum(0.5*(rho[1:] + rho[:-1])*np.diff(u))])
    C /= C[-1]
    uk = np.interp(np.linspace(0, 1, n + 1), C, u)
    sk = uk*s[-1]
    return np.interp(sk, s, xf), np.interp(sk, s, yf), s[-1]


def surface(p):
    """Contour fermé, sens horaire : BF -> intrados -> BA -> extrados -> BF.
    Renvoie (x, y) de longueur 2*n_side (le BF n'est pas dupliqué)."""
    n = p["n_side"]
    xs, ys, _ = side_points(n, p["t"], p["A_le"], p["lam_le"],
                            p["A_te"], p["lam_te"])
    # intrados du BF au BA : indices n..0 ; extrados du BA au BF : 1..n-1
    x = np.concatenate([xs[::-1], xs[1:-1]])
    y = np.concatenate([-ys[::-1], ys[1:-1]])
    return x - p["x_pivot"], y


def spacing(d, p):
    """Pas radial souhaité au niveau moyen, fonction de la distance à la paroi."""
    d = np.asarray(d, dtype=float)
    near = np.minimum(p["d1"] + p["alpha1"]*d, p["d_near"])
    far = p["d_near"] + p["alpha2"]*(d - p["d_plateau"])
    return np.where(d <= p["d_plateau"], near, far)


R_REF = 40.0   # rayon du domaine de référence (cordes)


def _application(p, R, N):
    dd = np.linspace(0.0, R, 400001)
    inv = 1.0/spacing(dd, p)
    xi = np.concatenate([[0], np.cumsum(0.5*(inv[1:] + inv[:-1])*np.diff(dd))])
    K = xi[-1]
    return np.interp(np.linspace(0, 1, N + 1), xi/K, dd), K


def radial_layers(p, R, N=None):
    """Distances des couronnes : d(xi) défini une fois pour toutes par
    dxi/dd = 1/(K.Delta(d)), xi in [0,1], d(0)=0, d(1)=R_REF ; chaque niveau
    échantillonne la MEME application à xi_j = j/N (maillages emboîtés).

    Étude de domaine (R != R_REF) : on conserve EXACTEMENT les couronnes du
    domaine de référence au même niveau, et seule la frontière extérieure bouge :
      R < R_REF : troncature à la couronne la plus proche de R, ramenée sur R ;
      R > R_REF : prolongement géométrique depuis R_REF, raison <= raison des
                  dernières couronnes, ajustée pour tomber exactement sur R."""
    if N is None:
        N = int(round(p["Nr_ref"]/p["scale"]))
    d, K = _application(p, R_REF, N)
    if abs(R - R_REF) < 1e-9:
        return d, K
    if R < R_REF:
        j = int(np.argmin(np.abs(d - R)))
        d = d[:j + 1].copy()
        d[-1] = R
        return d, K
    s0 = d[-1] - d[-2]
    q_max = s0/(d[-2] - d[-3])
    n = 1
    while s0*sum(q_max**k for k in range(1, n + 1)) < R - R_REF:
        n += 1
    lo, hi = 1.0, q_max                       # raison q telle que la somme vaut R - R_REF
    for _ in range(200):
        q = 0.5*(lo + hi)
        if s0*sum(q**k for k in range(1, n + 1)) < R - R_REF:
            lo = q
        else:
            hi = q
    ext = R_REF + s0*np.cumsum([q**k for k in range(1, n + 1)])
    ext[-1] = R
    return np.concatenate([d, ext]), K


def smoothstep(x):
    x = np.clip(x, 0, 1)
    return x*x*(3 - 2*x)


def closed_arclength(X, Y):
    dx = np.diff(np.append(X, X[0]))
    dy = np.diff(np.append(Y, Y[0]))
    seg = np.hypot(dx, dy)
    return np.concatenate([[0], np.cumsum(seg)])  # longueur Ni+1


def normals(X, Y):
    """Normales sortantes d'un contour fermé parcouru en sens horaire."""
    tx = np.roll(X, -1) - np.roll(X, 1)
    ty = np.roll(Y, -1) - np.roll(Y, 1)
    # sens horaire : normale sortante = tangente tournée de +90 deg
    nx, ny = -ty, tx
    nn = np.hypot(nx, ny)
    return nx/nn, ny/nn


def build_grid(p, R):
    X0, Y0 = surface(p)
    Ni = X0.size
    sigma_surf = closed_arclength(X0, Y0)[:-1]
    sigma_surf /= closed_arclength(X0, Y0)[-1]
    sigma_unif = np.arange(Ni)/Ni
    d, K = radial_layers(p, R)
    p["K"] = K
    Nj = d.size
    X = np.zeros((Nj, Ni))
    Y = np.zeros((Nj, Ni))
    X[0], Y[0] = X0, Y0
    for j in range(1, Nj):
        step = d[j] - d[j - 1]
        nx, ny = normals(X[j - 1], Y[j - 1])
        Qx = X[j - 1] + step*nx
        Qy = Y[j - 1] + step*ny
        # redistribution le long du front (spline périodique)
        sQ = closed_arclength(Qx, Qy)
        L = sQ[-1]
        csx = CubicSpline(sQ, np.append(Qx, Qx[0]), bc_type="periodic")
        csy = CubicSpline(sQ, np.append(Qy, Qy[0]), bc_type="periodic")
        w = smoothstep(d[j]/p["d_blend"])
        sig = (1 - w)*sigma_surf + w*sigma_unif
        X[j] = csx(sig*L)
        Y[j] = csy(sig*L)
    return X, Y, d


# --------------------------------------------------------------------------
# Ecriture polyMesh
# --------------------------------------------------------------------------
HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  13
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       {cls};
    location    "constant/polyMesh";
    object      {obj};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""


def write_polymesh(X, Y, case, span):
    Nj, Ni = X.shape
    n2 = Ni*Nj
    pts = np.zeros((2*n2, 3))
    pts[:n2, 0], pts[:n2, 1], pts[:n2, 2] = X.ravel(), Y.ravel(), -span/2
    pts[n2:, 0], pts[n2:, 1], pts[n2:, 2] = X.ravel(), Y.ravel(), span/2

    def P(i, j, k):
        return k*n2 + j*Ni + (i % Ni)

    def C(i, j):
        return j*Ni + (i % Ni)

    ncells = Ni*(Nj - 1)
    I, J = np.meshgrid(np.arange(Ni), np.arange(Nj - 1))
    I, J = I.ravel(), J.ravel()
    # centres de cellules (pour l'orientation)
    cc = 0.25*(pts[P(I, J, 0)] + pts[P(I + 1, J, 0)] + pts[P(I + 1, J + 1, 0)]
               + pts[P(I, J + 1, 0)])
    cc[:, 2] = 0.0
    cell_centre = np.zeros((ncells, 3))
    cell_centre[C(I, J)] = cc

    faces, own, nei = [], [], []
    # faces i (radiales) : entre (i-1, j) et (i, j)
    for j in range(Nj - 1):
        for i in range(Ni):
            f = [P(i, j, 0), P(i, j + 1, 0), P(i, j + 1, 1), P(i, j, 1)]
            a, b = C(i - 1, j), C(i, j)
            faces.append(f); own.append(min(a, b)); nei.append(max(a, b))
    # faces j internes : entre (i, j-1) et (i, j)
    for j in range(1, Nj - 1):
        for i in range(Ni):
            f = [P(i, j, 0), P(i, j, 1), P(i + 1, j, 1), P(i + 1, j, 0)]
            faces.append(f); own.append(C(i, j - 1)); nei.append(C(i, j))
    faces = np.array(faces); own = np.array(own); nei = np.array(nei)

    def orient(F, owners, target):
        """Retourne les faces dont la normale ne pointe pas vers target."""
        p0, p1, p2 = pts[F[:, 0]], pts[F[:, 1]], pts[F[:, 2]]
        p3 = pts[F[:, 3]]
        nrm = np.cross(p2 - p0, p3 - p1)
        fc = 0.25*(p0 + p1 + p2 + p3)
        vec = target - cell_centre[owners] if target is not None else fc - cell_centre[owners]
        flip = np.einsum("ij,ij->i", nrm, vec) < 0
        F[flip] = F[flip][:, ::-1]
        return F, int(flip.sum())

    faces, nflip_int = orient(faces, own, cell_centre[nei])
    order = np.lexsort((nei, own))
    faces, own, nei = faces[order], own[order], nei[order]

    patches = []
    # paroi du profil (j = 0)
    i = np.arange(Ni)
    fw = np.stack([P(i, 0, 0), P(i, 0, 1), P(i + 1, 0, 1), P(i + 1, 0, 0)], axis=1)
    ow = C(i, 0)
    fw, _ = orient(fw, ow, None)
    patches.append(("foil", "wall", fw, ow))
    # champ lointain (j = Nj-1)
    ff = np.stack([P(i, Nj - 1, 0), P(i, Nj - 1, 1), P(i + 1, Nj - 1, 1),
                   P(i + 1, Nj - 1, 0)], axis=1)
    of = C(i, Nj - 2)
    ff, _ = orient(ff, of, None)
    patches.append(("farfield", "patch", ff, of))
    # faces avant / arrière (empty)
    fa = np.stack([P(I, J, 0), P(I + 1, J, 0), P(I + 1, J + 1, 0), P(I, J + 1, 0)], axis=1)
    fb = np.stack([P(I, J, 1), P(I + 1, J, 1), P(I + 1, J + 1, 1), P(I, J + 1, 1)], axis=1)
    oab = C(I, J)
    fa, _ = orient(fa, oab, None)
    fb, _ = orient(fb, oab, None)
    patches.append(("front", "empty", fa, oab))
    patches.append(("back", "empty", fb, oab))

    allfaces = [faces] + [pt[2] for pt in patches]
    allown = [own] + [pt[3] for pt in patches]
    F = np.concatenate(allfaces)
    O = np.concatenate(allown)

    d = os.path.join(case, "constant", "polyMesh")
    os.makedirs(d, exist_ok=True)
    for fn in os.listdir(d):
        os.remove(os.path.join(d, fn))
    with open(os.path.join(d, "points"), "w") as fh:
        fh.write(HEADER.format(cls="vectorField", obj="points"))
        fh.write(f"{len(pts)}\n(\n")
        fh.write("\n".join(f"({x:.12g} {y:.12g} {z:.12g})" for x, y, z in pts))
        fh.write("\n)\n")
    with open(os.path.join(d, "faces"), "w") as fh:
        fh.write(HEADER.format(cls="faceList", obj="faces"))
        fh.write(f"{len(F)}\n(\n")
        fh.write("\n".join(f"4({a} {b} {c} {e})" for a, b, c, e in F))
        fh.write("\n)\n")
    nint = len(faces)
    note = f"nPoints:{len(pts)}  nCells:{ncells}  nFaces:{len(F)}  nInternalFaces:{nint}"
    for name, arr in (("owner", O), ("neighbour", nei)):
        with open(os.path.join(d, name), "w") as fh:
            h = HEADER.format(cls="labelList", obj=name)
            h = h.replace('    object', f'    note        "{note}";\n    object')
            fh.write(h)
            fh.write(f"{len(arr)}\n(\n")
            fh.write("\n".join(str(v) for v in arr))
            fh.write("\n)\n")
    with open(os.path.join(d, "boundary"), "w") as fh:
        fh.write(HEADER.format(cls="polyBoundaryMesh", obj="boundary"))
        fh.write(f"{len(patches)}\n(\n")
        start = nint
        for name, typ, fp, _ in patches:
            extra = "        inGroups        List<word> 1(wall);\n" if typ == "wall" else ""
            fh.write(f"    {name}\n    {{\n        type            {typ};\n{extra}"
                     f"        nFaces          {len(fp)};\n        startFace       {start};\n    }}\n")
            start += len(fp)
        fh.write(")\n")
    return dict(nPoints=len(pts), nCells=ncells, nFaces=len(F), nInternal=nint,
                nflip=nflip_int)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("--scale", type=float, default=1.0,
                    help="facteur d'échelle des longueurs de maille (1 = moyen)")
    ap.add_argument("--R", type=float, default=40.0, help="rayon du domaine (cordes)")
    ap.add_argument("--Nr", type=int, default=None,
                    help="intervalles radiaux au niveau moyen pour R = 40 (défaut 138)")
    ap.add_argument("--info", action="store_true", help="n'écrit rien, affiche les métriques")
    a = ap.parse_args()
    p = dict(REF)
    p["scale"] = a.scale
    p["n_side"] = int(round(REF["n_side"]/a.scale))
    if a.Nr is not None:
        p["Nr_ref"] = a.Nr
    X, Y, d = build_grid(p, a.R)
    Nj, Ni = X.shape
    # métriques
    ds_wall = np.hypot(np.diff(np.append(X[0], X[0, 0])), np.diff(np.append(Y[0], Y[0, 0])))
    r_out = np.hypot(X[-1], Y[-1])
    info = dict(Ni=Ni, Nj=Nj, cells=Ni*(Nj - 1), K=p["K"], h1=d[1], ds_min=ds_wall.min(),
                ds_max=ds_wall.max(), ds_LE=ds_wall[Ni//2], ds_TE=ds_wall[0],
                R_min=r_out.min(), R_max=r_out.max())
    for k, v in info.items():
        print(f"{k:8s} = {v:.6g}" if isinstance(v, float) else f"{k:8s} = {v}")
    if a.info:
        return
    res = write_polymesh(X, Y, a.case, p["span"])
    np.savez_compressed(os.path.join(a.case, "constant", "ogrid.npz"), X=X, Y=Y, d=d)
    print("polyMesh écrit :", res)


if __name__ == "__main__":
    sys.exit(main())
