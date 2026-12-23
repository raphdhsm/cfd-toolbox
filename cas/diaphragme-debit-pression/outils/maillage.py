#!/usr/bin/env python3
"""
maillage.py -- maillage structuré axisymétrique d'un diaphragme en conduite, écrit directement en polyMesh.

Variables réduites : toutes les longueurs sont en diamètres de conduite (D = 1).
Le plan méridien (x, r) est un treillis (i, j) dont on retire les mailles de la plaque :

    r = 1/2  -------------------------- paroi -----------------------------
             |   anneau amont    |##plaque##|        anneau aval          |
    r = b/2  - - - - - - - - - - -- alésage - - - - - - - - - - - - - - - -
             |    coeur amont        coeur            coeur aval          |
    r = 0    -------------------------- axe --------------------------------
          x = -Lam              x = 0    x = e                         x = Lav

La taille de maille voulue h(x) est donnée en tout point ; les noeuds équirépartissent l'intégrale
de dx/h. Un facteur de raffinement f multiplie le nombre de mailles de chaque segment par f : les
maillages d'une même famille sont géométriquement semblables, ce que demande la méthode GCI.

L'arête amont peut être arrondie (rayon a) et la plaque chanfreinée à 45 degrés à l'aval.
"""
import os
import numpy as np


# ---------------------------------------------------------------------------
#  répartition des noeuds
# ---------------------------------------------------------------------------
def repartir(a, b, h, f=1.0, pair=2):
    """Noeuds de [a, b] équirépartissant l'intégrale de dx/h(x) ; nombre de mailles = f x (nombre de base)."""
    L = b - a
    g = np.geomspace(1e-7*L, 0.5*L, 6000)
    x = np.unique(np.r_[a, a + g, b - g, b])
    d = 1/h(x)
    I = np.r_[0, np.cumsum(0.5*(d[1:] + d[:-1])*np.diff(x))]
    n0 = max(pair, pair*int(round(I[-1]/pair)))              # nombre de mailles du maillage de référence
    n = max(1, int(round(f*n0)))
    return np.interp(np.linspace(0, I[-1], n + 1), I, x), n0


def tailles(p):
    """Tailles de maille de référence (f = 1), en diamètres D, selon le nombre de Reynolds."""
    Re = p["Re"]; s = p["beta"]/0.49468                               # la maille d'arête suit le diamètre du trou et Re_d
    if p["modele"] == "laminaire":
        dw, de = 4e-3, 5e-4*s
    else:
        fr = 0.316*Re**-0.25 if Re < 1e5 else 0.184*Re**-0.2          # frottement en conduite lisse
        dw = min(p.get("yplus", 0.5)*2/(Re*np.sqrt(fr/8)), 4e-3)      # hauteur telle que y+ = 1 au centre
        de = s*float(np.clip(2e-4*np.sqrt(1e5*s/Re), 5e-5, 5e-4))     # couche limite sur la face amont
    if p.get("loi_paroi"):                                            # maillage pour lois de paroi (y+ = 40)
        dw = 40*2/(Re*np.sqrt(fr/8))
    return dict(dw=p.get("dw") or dw, de=p.get("de") or de, dp=p.get("dp") or p.get("de") or de)


def noeuds(p):
    """Positions des noeuds (x_i, r_j) et indices des bords de la plaque."""
    t = tailles(p); dw, de, dp = t["dw"], t["de"], t["dp"]
    f, ro, R, e = p.get("f", 1.0), 0.5*p["beta"], 0.5, p["e"]
    g = 0.12
    hb, hc, ha = 0.010*ro, 0.05*ro, 0.015                              # bande cisaillée du jet, coeur, anneau

    def h_coeur(r):
        s = ro - r
        return np.minimum(np.minimum(de + g*s, hb + g*np.maximum(0, s - 0.3*ro)), hc)

    def h_anneau(r):
        s, q = r - ro, R - r
        return np.minimum(np.minimum(de + g*s, dw + g*q), ha)

    def h_amont(x):
        return np.minimum(dp + 0.08*(-x), 0.1)

    def h_alesage(x):
        return np.minimum(dp + g*np.minimum(x, e - x), 0.0025)

    lam = p["modele"] == "laminaire"

    def h_aval(x):
        s = x - e
        loin = np.minimum(0.010 + 0.015*s, 0.15) if not lam else np.minimum(0.012 + 0.02*s, 3.0)
        return np.minimum(dp + g*s, loin)

    rc, n1 = repartir(0, ro, h_coeur, f)
    ra, n2 = repartir(ro, R, h_anneau, f)
    xa, n3 = repartir(-p["Lam"], 0, h_amont, f)
    xb, n4 = repartir(0, e, h_alesage, f)
    xc, n5 = repartir(e, p["Lav"], h_aval, f)
    x = np.r_[xa, xb[1:], xc[1:]]; r = np.r_[rc, ra[1:]]
    return dict(x=x, r=r, i0=len(xa) - 1, i1=len(xa) + len(xb) - 2, j0=len(rc) - 1, base=[n1, n2, n3, n4, n5], **t)


def _chemin(s, pts):
    """Points d'abscisse curviligne s le long de la polyligne pts."""
    pts = np.asarray(pts, float)
    l = np.r_[0, np.cumsum(np.hypot(*np.diff(pts, axis=0).T))]
    return np.c_[np.interp(s, l, pts[:, 0]), np.interp(s, l, pts[:, 1])], l[-1]


def radial_lisse(p, n):
    """Répartition radiale sans resserrement à r = ro, avec le même nombre de mailles et la même maille de paroi."""
    from scipy.optimize import brentq
    N, N0, dw = len(n["r"]), n["base"][0] + n["base"][1], n["dw"]
    g = np.geomspace(1e-9, 0.5, 6000); x = np.unique(np.r_[0, 0.5 - g, 0.5])

    def integrale(hc):
        d = 1/np.minimum(dw + 0.12*(0.5 - x), hc)
        return np.r_[0, np.cumsum(0.5*(d[1:] + d[:-1])*np.diff(x))]
    I = integrale(brentq(lambda h: integrale(h)[-1] - N0, 1e-4, 0.5)) if integrale(0.5)[-1] < N0 else integrale(0.5)
    return np.interp(np.linspace(0, I[-1], N), I, x)


def eventail(x, e):
    """Poids de la répartition lisse : 0 près de la plaque, 1 au-delà de 1,5 D à l'amont et de 2 D à l'aval."""
    z = np.where(x < 0, (-x - 0.10)/1.4, (x - e - 0.15)/1.85); z = np.clip(z, 0, 1)
    return z**3*(10 - 15*z + 6*z**2)


def treillis(p):
    """Treillis (ni+1, nj+1, 2) des noeuds et masque des mailles fluides."""
    n = noeuds(p); x, r, i0, i1, j0 = n["x"], n["r"], n["i0"], n["i1"], n["j0"]
    ro, R, e = 0.5*p["beta"], 0.5, p["e"]
    P = np.stack(np.meshgrid(x, r, indexing="ij"), -1)
    P[..., 1] += eventail(x, e)[:, None]*(radial_lisse(p, n) - r)[None]
    d = np.zeros_like(P)

    def fondu(s, L):                                                   # 1 à la paroi, 0 à la distance L
        z = np.clip(s/L, 0, 1)
        return (1 - z)**2*(1 + 2*z)

    a = p.get("rayon", 0.0)*p["beta"]                                  # rayon d'arête : r/d -> r/D
    if a > 0:
        th = np.linspace(np.pi/4, 0, 60)                               # arc : du milieu M vers la face amont
        arc1 = np.c_[a - a*np.cos(th), ro + a - a*np.sin(th)]          # centre (a, ro + a)
        face = np.vstack([arc1, [0.0, R]])
        arc2 = np.c_[a - a*np.sin(th), ro + a - a*np.cos(th)]          # de M vers l'alésage
        bore = np.vstack([arc2, [e, ro]])
        _, L1 = _chemin([0], face); _, L2 = _chemin([0], bore)
        q1, _ = _chemin((r[j0:] - ro)/(R - ro)*L1, face)
        q2, _ = _chemin(x[i0:i1 + 1]/e*L2, bore)
        Lb = min(0.10, 0.45*ro)
        w = fondu(-x[:i0 + 1], Lb)
        d[:i0 + 1, j0:] = w[:, None, None]*(q1 - P[i0, j0:])[None]
        d[i0:i1 + 1, j0] = q2 - P[i0:i1 + 1, j0]
        v = fondu(ro - r[:j0 + 1], Lb)
        d[:i1 + 1, :j0 + 1] = d[:i1 + 1, j0][:, None]*v[None, :, None]
    E = p.get("E", e)
    if E > e:                                                          # chanfrein à 45 degrés, plaque d'épaisseur E
        pts = np.array([[e, ro], [E, ro + E - e], [E, R]])
        _, L3 = _chemin([0], pts)
        q3, _ = _chemin((r[j0:] - ro)/(R - ro)*L3, pts)
        w = fondu(x[i1:] - e, 0.4)
        d[i1:, j0:] += w[:, None, None]*(q3 - P[i1, j0:])[None]
    P = P + d
    ni, nj = len(x) - 1, len(r) - 1
    fluide = np.ones((ni, nj), bool); fluide[i0:i1, j0:] = False
    n.update(P=P, fluide=fluide, ni=ni, nj=nj)
    return n


# ---------------------------------------------------------------------------
#  écriture polyMesh (secteur axisymétrique)
# ---------------------------------------------------------------------------
def _entete(classe, objet, note=""):
    return ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n%s"
            "    location    \"constant/polyMesh\";\n    object      %s;\n}\n\n"
            % (classe, f'    note        "{note}";\n' if note else "", objet))


def ecrire(cas, tr, angle=5.0, cyclique=False):
    """
    Écrit le secteur de l'angle donné (degrés). L'axe de la conduite est l'axe z d'OpenFOAM.
    Retourne les rayons des centres des faces d'entrée (ordre du patch) et le nombre de mailles.
    Patches : avant, arriere (wedge), entree, sortie, paroi, face_amont, alesage, face_aval.
    """
    P, fl, ni, nj, i0, i1, j0 = (tr[k] for k in ("P", "fluide", "ni", "nj", "i0", "i1", "j0"))
    a = np.radians(angle/2)
    num = -np.ones((ni, nj), int); num[fl] = np.arange(fl.sum())      # mailles rangées par i puis par j
    # noeuds utiles
    util = np.zeros((ni + 1, nj + 1), bool)
    for di in (0, 1):
        for dj in (0, 1):
            util[di:ni + di, dj:nj + dj] |= fl
    axe = np.zeros_like(util); axe[:, 0] = True
    n1 = int(util.sum()); idv = -np.ones(util.shape, int); idv[util] = np.arange(n1)
    ida = idv.copy(); m = util & ~axe; ida[m] = n1 + np.arange(m.sum())
    X, Rr = P[..., 0], P[..., 1]
    pts = np.vstack([np.c_[Rr[util]*np.cos(a), -Rr[util]*np.sin(a), X[util]],
                     np.c_[Rr[m]*np.cos(a), Rr[m]*np.sin(a), X[m]]])
    I, J = np.meshgrid(np.arange(ni), np.arange(nj), indexing="ij")

    def quad(ia, ja, ib, jb):                                           # face portée par le segment (ia,ja)-(ib,jb)
        return np.stack([idv[ia, ja], idv[ib, jb], ida[ib, jb], ida[ia, ja]], -1)

    F, O, N = [], [], []
    # faces normales à i, entre (i-1, j) et (i, j) : orientées vers +x
    g, dr = num[:-1], num[1:]
    k = (g >= 0) & (dr >= 0); ii, jj = I[1:][k], J[1:][k]
    F.append(quad(ii, jj, ii, jj + 1)); O.append(g[k]); N.append(dr[k])
    # faces normales à j, entre (i, j-1) et (i, j) : orientées vers +r
    b, h = num[:, :-1], num[:, 1:]
    k = (b >= 0) & (h >= 0); ii, jj = I[:, 1:][k], J[:, 1:][k]
    F.append(quad(ii + 1, jj, ii, jj)); O.append(b[k]); N.append(h[k])
    F, O, N = np.vstack(F), np.concatenate(O), np.concatenate(N)
    s = np.lexsort((N, O)); F, O, N = F[s], O[s], N[s]

    bords = []

    def patch(nom, typ, fa, ow):
        o = np.argsort(ow, kind="stable"); bords.append((nom, typ, fa[o], ow[o]))
    c = fl
    ii, jj = I[c], J[c]
    patch("avant", "wedge", np.stack([idv[ii, jj], idv[ii, jj + 1], idv[ii + 1, jj + 1], idv[ii + 1, jj]], -1), num[c])
    patch("arriere", "wedge", np.stack([ida[ii, jj], ida[ii + 1, jj], ida[ii + 1, jj + 1], ida[ii, jj + 1]], -1), num[c])
    jj = np.arange(nj); z = np.zeros(nj, int)
    te = "cyclic" if cyclique else "patch"
    patch("entree", te, quad(z, jj + 1, z, jj), num[0])
    patch("sortie", te, quad(z + ni, jj, z + ni, jj + 1), num[-1])
    ii = np.flatnonzero(fl[:, -1]); t = np.full(len(ii), nj)
    patch("paroi", "wall", quad(ii + 1, t, ii, t), num[ii, nj - 1])
    if i1 > i0:
        jj = np.arange(j0, nj); u = np.ones(len(jj), int)
        patch("face_amont", "wall", quad(i0*u, jj, i0*u, jj + 1), num[i0 - 1, jj])
        ii = np.arange(i0, i1); t = np.full(len(ii), j0)
        patch("alesage", "wall", quad(ii + 1, t, ii, t), num[ii, j0 - 1])
        patch("face_aval", "wall", quad(i1*u, jj + 1, i1*u, jj), num[i1, jj])
    toutes = np.vstack([F] + [b[2] for b in bords]); owner = np.concatenate([O] + [b[3] for b in bords])

    d = os.path.join(cas, "constant", "polyMesh"); os.makedirs(d, exist_ok=True)
    M = int(fl.sum()); note = f"nPoints: {len(pts)} nCells: {M} nFaces: {len(toutes)} nInternalFaces: {len(F)}"
    with open(f"{d}/points", "w") as fh:
        fh.write(_entete("vectorField", "points") + f"{len(pts)}\n(\n")
        fh.write("".join("(%.15g %.15g %.15g)\n" % tuple(v) for v in pts.tolist()) + ")\n")
    for nom, arr in (("owner", owner), ("neighbour", N)):
        with open(f"{d}/{nom}", "w") as fh:
            fh.write(_entete("labelList", nom, note) + f"{len(arr)}\n(\n" + "\n".join(map(str, arr.tolist())) + "\n)\n")
    with open(f"{d}/faces", "w") as fh:
        fh.write(_entete("faceList", "faces") + f"{len(toutes)}\n(\n")
        out = []
        for q in toutes.tolist():                                       # noeuds répétés sur l'axe : triangles
            u = [v for n, v in enumerate(q) if v != q[n - 1]]
            out.append("%d(%s)\n" % (len(u), " ".join(map(str, u))))
        fh.write("".join(out) + ")\n")
    with open(f"{d}/boundary", "w") as fh:
        fh.write(_entete("polyBoundaryMesh", "boundary") + f"{len(bords)}\n(\n"); deb = len(F)
        for nom, typ, fa, _ in bords:
            plus = "        inGroups        List<word> 1(wall);\n" if typ == "wall" else ""
            if typ == "cyclic":
                plus = "        neighbourPatch  %s;\n" % ("sortie" if nom == "entree" else "entree")
            fh.write(f"    {nom}\n    {{\n        type            {typ};\n{plus}"
                     f"        nFaces          {len(fa)};\n        startFace       {deb};\n    }}\n")
            deb += len(fa)
        fh.write(")\n")
    return M


def centres(tr):
    """Centres (x, r) des mailles, tableau (ni, nj, 2) ; le centre radial tient compte de la révolution."""
    P = tr["P"]
    A, B, C, Dd = P[:-1, :-1], P[1:, :-1], P[1:, 1:], P[:-1, 1:]
    x = 0.25*(A + B + C + Dd)[..., 0]
    ra, rb = 0.5*(A + B)[..., 1], 0.5*(C + Dd)[..., 1]
    r = 2/3*(ra**2 + ra*rb + rb**2)/(ra + rb)
    return np.stack([x, r], -1)


if __name__ == "__main__":
    base = dict(Re=1e5, beta=0.49468, e=0.02, Lam=4.0, Lav=25.0, modele="kOmegaSST")
    for kw in ({}, dict(f=0.5), dict(f=2.0), dict(Re=1e6), dict(Re=1e4), dict(Re=100, modele="laminaire"),
               dict(beta=0.21653), dict(beta=0.74221), dict(rayon=0.01, de=1e-4), dict(E=0.031, e=0.01)):
        p = {**base, **kw}; t = treillis(p)
        print(kw, "mailles", int(t["fluide"].sum()), "ni", t["ni"], "nj", t["nj"], "base", t["base"],
              "de %.1e dw %.1e" % (t["de"], t["dw"]))
