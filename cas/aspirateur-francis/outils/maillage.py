#!/usr/bin/env python3
"""
maillage.py -- maillages structurés de révolution, écrits directement en polyMesh.

Principe : on construit une nappe de quadrangles dans le plan méridien (z, r),
axe de la machine = z, puis
  * secteur()     en fait un secteur axisymétrique de 5 degrés (« wedge ») ;
  * revolution()  en fait un corps de révolution 3D, avec un coeur « O-grid »
                  (bloc central carré arrondi) qui évite la singularité de l'axe.

Trois géométries :
  ercoftac(...)   diffuseur conique de Clausen et al. (1993), avec ou sans rejet libre
  flindt(...)     aspirateur FLINDT à charge partielle : cône de roue, section de
                  sortie de roue courbe, cône de 8,5 degrés, coude équivalent
  cone(...)       cône droit, entrée à la section de mesure S1 (balayages)

Longueurs en mètres. Toutes les cotes FLINDT viennent de donnees/reference/.
"""
import os
import numpy as np
from scipy.spatial import cKDTree

ICI = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(os.path.dirname(ICI), "donnees", "reference")


# ---------------------------------------------------------------------------
#  répartitions de noeuds
# ---------------------------------------------------------------------------
def geometrique(L, n, d0):
    """n mailles sur la longueur L, première maille d0, raison constante."""
    from scipy.optimize import brentq
    if abs(n*d0 - L) < 1e-12*L:
        return np.linspace(0, L, n + 1)
    f = lambda q: d0*(q**n - 1)/(q - 1) - L if abs(q - 1) > 1e-12 else d0*n - L
    q = brentq(f, 1 + 1e-9, 5) if n*d0 < L else brentq(f, 0.2, 1 - 1e-9)
    x = np.r_[0, np.cumsum(d0*q**np.arange(n))]
    return x*L/x[-1]


def bilaterale(L, n, d0, d1):
    """n mailles sur L, tailles imposées aux deux bouts (loi de Vinokur)."""
    from scipy.optimize import brentq
    s0, s1 = d0*n/L, d1*n/L
    A, B = np.sqrt(s1/s0), 1/np.sqrt(s0*s1)
    xi = np.linspace(0, 1, n + 1)
    if B > 1.0001:
        dy = brentq(lambda y: np.sinh(y)/y - B, 1e-6, 60)
        u = 0.5*(1 + np.tanh(dy*(xi - 0.5))/np.tanh(dy/2))
    elif B < 0.9999:
        dy = brentq(lambda y: np.sin(y)/y - B, 1e-6, np.pi - 1e-6)
        u = 0.5*(1 + np.tan(dy*(xi - 0.5))/np.tan(dy/2))
    else:
        u = xi*(1 + 2*(B - 1)*(xi - 0.5)*(1 - xi))
    return L*u/(A + (1 - A)*u)


# ---------------------------------------------------------------------------
#  écriture polyMesh
# ---------------------------------------------------------------------------
def _entete(classe, objet, note="", binaire=False):
    fmt = 'binary;\n    arch        "LSB;label=32;scalar=64"' if binaire else "ascii"
    return ("FoamFile\n{\n    version     2.0;\n    format      %s;\n    class       %s;\n%s"
            "    location    \"constant/polyMesh\";\n    object      %s;\n}\n\n"
            % (fmt, classe, f'    note        "{note}";\n' if note else "", objet))


def _liste(fh, a, binaire):
    """liste OpenFOAM (labels ou vecteurs)."""
    n = len(a)
    if binaire:
        fh.write(f"\n{n}\n(".encode()); fh.write(np.ascontiguousarray(a).tobytes()); fh.write(b")\n")
    else:
        fh.write(f"\n{n}\n(\n".encode())
        if a.ndim == 2:
            fh.write("".join("(%.15g %.15g %.15g)\n" % tuple(v) for v in a.tolist()).encode())
        else:
            fh.write(("\n".join(map(str, a.tolist())) + "\n").encode())
        fh.write(b")\n")


def ecrire_polymesh(cas, pts, hexa, classer, types, binaire=True):
    """
    pts (N,3), hexa (M,8) (ordre VTK, noeuds répétés admis sur l'axe).
    classer(centres, normales) -> indice de patch de chaque face de bord ;
    types : liste de (nom, type). Retourne un dictionnaire utile à la suite.
    """
    F = np.array([[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])
    M = len(hexa)
    # orientation : tous les hexaèdres directs
    p = pts[hexa]
    c = p.mean(1)
    vol = np.zeros(M)
    for f in F:
        q = p[:, f]
        n = 0.5*np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1])
        vol += np.einsum("ij,ij->i", q.mean(1) - c, n)/3
    neg = vol < 0
    if neg.any():
        hexa = hexa.copy()
        hexa[neg] = hexa[neg][:, [4, 5, 6, 7, 0, 1, 2, 3]]
    faces = hexa[:, F].reshape(-1, 4)
    own = np.repeat(np.arange(M), 6)
    # clé : noeuds distincts triés, complétés par -1
    k = np.sort(faces, axis=1)
    dup = np.zeros_like(k, bool)
    dup[:, 1:] = k[:, 1:] == k[:, :-1]
    k[dup] = -1
    k = np.sort(k, axis=1)
    nd = (k >= 0).sum(1)
    ok = nd >= 3
    faces, own, k = faces[ok], own[ok], k[ok]
    o = np.lexsort((own, k[:, 3], k[:, 2], k[:, 1], k[:, 0]))
    faces, own, k = faces[o], own[o], k[o]
    meme = np.all(k[1:] == k[:-1], axis=1)
    if np.any(meme[1:] & meme[:-1]):
        raise SystemExit("face partagée par plus de deux mailles")
    i1 = np.flatnonzero(meme)
    interne = np.zeros(len(k), bool); interne[i1] = interne[i1 + 1] = True
    Fi, Oi, Ni = faces[i1], own[i1], own[i1 + 1]
    s = np.lexsort((Ni, Oi)); Fi, Oi, Ni = Fi[s], Oi[s], Ni[s]
    Fb, Ob = faces[~interne], own[~interne]
    q = pts[Fb]; cb = q.mean(1); nb = 0.5*np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1])
    pid = np.asarray(classer(cb, nb/np.linalg.norm(nb, axis=1)[:, None]))
    if (pid < 0).any():
        raise SystemExit(f"{(pid < 0).sum()} faces de bord non classées, p. ex. {cb[pid < 0][:3]}")
    s = np.lexsort((Ob, pid)); Fb, Ob, pid, cb, nb = Fb[s], Ob[s], pid[s], cb[s], nb[s]
    toutes = np.vstack([Fi, Fb]); owner = np.r_[Oi, Ob]
    d = os.path.join(cas, "constant", "polyMesh"); os.makedirs(d, exist_ok=True)
    note = f"nPoints: {len(pts)} nCells: {M} nFaces: {len(toutes)} nInternalFaces: {len(Fi)}"
    with open(f"{d}/points", "wb") as fh:
        fh.write(_entete("vectorField", "points", binaire=binaire).encode()); _liste(fh, pts.astype(float), binaire)
    for nom, a in (("owner", owner), ("neighbour", Ni)):
        with open(f"{d}/{nom}", "wb") as fh:
            fh.write(_entete("labelList", nom, note, binaire).encode()); _liste(fh, a.astype(np.int32), binaire)
    # faces : on retire les noeuds répétés (triangles le long de l'axe)
    rep = toutes == np.roll(toutes, 1, axis=1)
    garde = ~rep
    taille = garde.sum(1)
    with open(f"{d}/faces", "wb") as fh:
        if binaire:
            fh.write(_entete("faceCompactList", "faces", binaire=True).encode())
            _liste(fh, np.r_[0, np.cumsum(taille)].astype(np.int32), True)
            _liste(fh, toutes[garde].astype(np.int32), True)
        else:
            fh.write(_entete("faceList", "faces").encode())
            fh.write(f"\n{len(toutes)}\n(\n".encode())
            fh.write("".join("%d(%s)\n" % (g.sum(), " ".join(map(str, t[g]))) for t, g in zip(toutes, garde)).encode())
            fh.write(b")\n")
    with open(f"{d}/boundary", "w") as fh:
        fh.write(_entete("polyBoundaryMesh", "boundary"))
        fh.write(f"{len(types)}\n(\n")
        deb = len(Fi)
        for j, (nom, typ) in enumerate(types):
            n = int((pid == j).sum())
            grp = "    inGroups        List<word> 1(wall);\n" if typ == "wall" else ""
            fh.write(f"    {nom}\n    {{\n        type            {typ};\n{grp}"
                     f"        nFaces          {n};\n        startFace       {deb};\n    }}\n")
            deb += n
        fh.write(")\n")
    bords = {nom: dict(centres=cb[pid == j], aires=nb[pid == j]) for j, (nom, _) in enumerate(types)}
    return dict(n=M, bords=bords, centres=c)


# ---------------------------------------------------------------------------
#  assemblage de blocs, secteur axisymétrique, révolution
# ---------------------------------------------------------------------------
def fusion(pts, tol):
    """Numérotation unique des noeuds coïncidents."""
    t = cKDTree(pts)
    pr = t.query_pairs(tol, output_type="ndarray")
    rep = np.arange(len(pts))
    if len(pr):
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        g = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(pts),)*2)
        _, lab = connected_components(g, directed=False)
        _, prem = np.unique(lab, return_index=True)
        rep = prem[lab]
    u, inv = np.unique(rep, return_inverse=True)
    return pts[u], inv


def nappe(blocs, tol):
    """blocs : tableaux (ni+1, nj+1, 2) de noeuds (z, r) -> noeuds, quadrangles."""
    P, Q, n0 = [], [], 0
    for b in blocs:
        ni, nj = b.shape[0] - 1, b.shape[1] - 1
        P.append(b.reshape(-1, 2))
        i, j = np.meshgrid(np.arange(ni), np.arange(nj), indexing="ij")
        a = n0 + i*(nj + 1) + j
        Q.append(np.stack([a, a + nj + 1, a + nj + 2, a + 1], -1).reshape(-1, 4))
        n0 += (ni + 1)*(nj + 1)
    P, inv = fusion(np.vstack(P), tol)
    return P, inv[np.vstack(Q)]


def secteur(cas, P, Q, classer2d, types, angle=5.0):
    """Nappe méridienne -> secteur « wedge ». classer2d(z, r, nz, nr) -> patch."""
    a = np.radians(angle/2)
    axe = P[:, 1] < 1e-12*max(1, np.abs(P).max())
    n = len(P)
    av = np.c_[P[:, 1]*np.cos(a), -P[:, 1]*np.sin(a), P[:, 0]]
    ar = np.c_[P[:, 1]*np.cos(a), P[:, 1]*np.sin(a), P[:, 0]]
    idar = np.where(axe, np.arange(n), n + np.cumsum(~axe) - 1)
    pts = np.vstack([av, ar[~axe]])
    hexa = np.hstack([Q, idar[Q]])

    def classer(c, nn):
        r = np.hypot(c[:, 0], c[:, 1]); th = np.arctan2(c[:, 1], c[:, 0])
        nt = nn[:, 1]
        # les faces du secteur : normale le long de +-y
        pid = np.where((np.abs(nt) > 0.9) & (th < -0.2*a), 0,
                       np.where((np.abs(nt) > 0.9) & (th > 0.2*a), 1, -1))
        m = pid < 0
        pid[m] = 2 + classer2d(c[m, 2], r[m]/np.cos(a), nn[m, 2], nn[m, 0])
        return pid
    return ecrire_polymesh(cas, pts, hexa, classer,
                           [("avant", "wedge"), ("arriere", "wedge")] + types, binaire=False)


def coeur(n, m, rc, f=0.62, w=0.45):
    """
    Disque de rayon 1 : bloc carré arrondi n x n et m couronnes jusqu'au cercle.
    Retourne carre (n+1, n+1, 2) et couronnes (m+1, 4n, 2).
    f : rayon moyen du bloc central ; w : 0 = cercle, 1 = carré.
    """
    th = 2*np.pi*np.arange(4*n)/(4*n) - 0.75*np.pi
    loc = (th + np.pi/4) % (np.pi/2) - np.pi/4
    rb = f*((1 - w) + w*(1/np.cos(loc))/1.1)
    bord = np.c_[rb*np.cos(th), rb*np.sin(th)]
    # côtés : bas (0..n), droite (n..2n), haut (2n..3n), gauche (3n..4n)
    b = np.vstack([bord, bord[:1]])
    bas, dro, hau, gau = b[0:n+1], b[n:2*n+1], b[2*n:3*n+1][::-1], b[3*n:4*n+1][::-1]
    x = np.linspace(0, 1, n + 1)
    X, Y = np.meshgrid(x, x, indexing="ij")
    X, Y = X[..., None], Y[..., None]
    C = ((1 - Y)*bas[:, None] + Y*hau[:, None] + (1 - X)*gau[None, :] + X*dro[None, :]
         - ((1 - X)*(1 - Y)*bas[0] + X*(1 - Y)*bas[-1] + (1 - X)*Y*hau[0] + X*Y*hau[-1]))
    cer = np.c_[np.cos(th), np.sin(th)]
    t = np.linspace(0, 1, m + 1)[:, None, None]
    K = (1 - t)*bord[None] + t*cer[None]
    return C*rc, K*rc


def revolution(cas, anneau, zc, rc, n, m, classer2d, types):
    """
    anneau (ni+1, nj+1, 2) : noeuds (z, r) de la couronne, j = 0 côté axe ;
    zc, rc (nk+1) : stations du coeur, qui doivent coïncider avec les nk+1
    dernières lignes i de la couronne en j = 0. n : mailles par quart de tour.
    """
    nt = 4*n
    th = 2*np.pi*np.arange(nt)/nt - 0.75*np.pi
    ni, nj = anneau.shape[0] - 1, anneau.shape[1] - 1
    nk = len(zc) - 1
    i0 = ni - nk
    assert np.allclose(anneau[i0:, 0, 0], zc) and np.allclose(anneau[i0:, 0, 1], rc)
    # couronne : noeuds (i, j, t)
    Z, R = anneau[..., 0], anneau[..., 1]
    A = np.stack([R[..., None]*np.cos(th), R[..., None]*np.sin(th),
                  np.repeat(Z[..., None], nt, -1)], -1)
    idA = np.arange(A[..., 0].size).reshape(ni + 1, nj + 1, nt)
    pts = [A.reshape(-1, 3)]
    n0 = idA.size
    # coeur
    C, K = coeur(n, m, 1.0)
    idK = np.empty((nk + 1, m + 1, nt), int)
    idK[:, m] = idA[i0:, 0]                       # cercle = couronne j=0
    PK = np.empty((nk + 1, m, nt, 3))
    PK[..., :2] = K[None, :m]*rc[:, None, None, None]
    PK[..., 2] = zc[:, None, None]
    idK[:, :m] = n0 + np.arange(PK[..., 0].size).reshape(nk + 1, m, nt)
    pts.append(PK.reshape(-1, 3)); n0 += PK[..., 0].size
    # bloc carré : bord = couronne 0 du coeur
    idC = np.full((nk + 1, n + 1, n + 1), -1)
    b = np.arange(nt)
    for q, (x, y) in enumerate([(np.arange(n), np.zeros(n, int)), (np.full(n, n), np.arange(n)),
                                (n - np.arange(n), np.full(n, n)), (np.zeros(n, int), n - np.arange(n))]):
        idC[:, x, y] = idK[:, 0, b[q*n:(q + 1)*n]]
    PC = np.empty((nk + 1, n - 1, n - 1, 3))
    PC[..., :2] = C[None, 1:-1, 1:-1]*rc[:, None, None, None]
    PC[..., 2] = zc[:, None, None]
    idC[:, 1:-1, 1:-1] = n0 + np.arange(PC[..., 0].size).reshape(nk + 1, n - 1, n - 1)
    pts.append(PC.reshape(-1, 3))
    pts = np.vstack(pts)

    def anneaux(idx):
        a = idx[:-1, :-1]; b_ = idx[:-1, 1:]; c = idx[1:, :-1]; d = idx[1:, 1:]
        r = lambda x: np.roll(x, -1, -1)
        return np.stack([a, b_, r(b_), r(a), c, d, r(d), r(c)], -1).reshape(-1, 8)
    H = []
    # numérotation par tranches axiales : bande étroite pour les solveurs
    h1, h2 = anneaux(idA), anneaux(idK)
    a, b_, c, d = idC[:, :-1, :-1], idC[:, 1:, :-1], idC[:, 1:, 1:], idC[:, :-1, 1:]
    h3 = np.stack([a[:-1], b_[:-1], c[:-1], d[:-1], a[1:], b_[1:], c[1:], d[1:]], -1).reshape(-1, 8)
    s1 = np.repeat(np.arange(ni), nj*nt); s2 = i0 + np.repeat(np.arange(nk), m*nt); s3 = i0 + np.repeat(np.arange(nk), n*n)
    H = np.vstack([h3, h2, h1]); s = np.r_[s3, s2, s1]
    H = H[np.argsort(s, kind="stable")]

    def classer(ce, nn):
        r = np.hypot(ce[:, 0], ce[:, 1]); rr = np.where(r > 1e-12, r, 1)
        nr = (nn[:, 0]*ce[:, 0] + nn[:, 1]*ce[:, 1])/rr
        return classer2d(ce[:, 2], r, nn[:, 2], nr)
    return ecrire_polymesh(cas, pts, H, classer, types, binaire=True)


# ---------------------------------------------------------------------------
#  1. diffuseur ERCOFTAC
# ---------------------------------------------------------------------------
R0E, XE, ANG = 0.130, 0.510, np.radians(10.0)          # m, m (le long de la paroi), rad


def ercoftac(cas, f=1.0, d1=1.6e-3, rejet=True, nr=None, demi_angle=10.0):
    """
    f : facteur de raffinement (nombre de mailles par direction x f) ;
    d1 : épaisseur de la première maille à la paroi, à l'entrée.
    """
    a = np.radians(demi_angle)
    n1, n2 = round(10*f), round(110*f)
    if nr is None:
        nr = round(64*f)
    # rayon : noeuds normalisés, resserrés à la paroi
    eta = 1 - bilaterale(1.0, nr, d1/R0E, 2.6e-3/f/R0E)[::-1]
    x = np.r_[np.linspace(-0.025, 0, n1 + 1)[:-1], geometrique(XE*np.cos(a), n2, 0.0025/f)]
    R = R0E + np.maximum(x, 0)*np.tan(a)
    B = [np.stack([np.repeat(x[:, None], nr + 1, 1), R[:, None]*eta[None]], -1)]
    xs, Rs = x[-1], R[-1]
    if rejet:
        n3, n4 = round(80*f), round(50*f)
        x2 = xs + geometrique(1.6, n3, x[-1] - x[-2])
        r2 = Rs + geometrique(0.80, n4, Rs*(eta[-1] - eta[-2]))
        B.append(np.stack([np.repeat(x2[:, None], nr + 1, 1), np.repeat(Rs*eta[None], n3 + 1, 0)], -1))
        B.append(np.stack(np.meshgrid(x2, r2, indexing="ij"), -1))
    P, Q = nappe(B, 1e-7)
    zmax, rmax = P[:, 0].max(), P[:, 1].max()

    def cl(z, r, nz, nr_):
        pid = np.full(len(z), -1)
        pid[z < -0.025 + 1e-9] = 0
        pid[(pid < 0) & (z > zmax - 1e-9)] = 1
        if rejet:
            pid[(pid < 0) & (r > rmax - 1e-6)] = 3
            pid[(pid < 0) & (np.abs(z - xs) < 1e-9)] = 3
        pid[(pid < 0)] = 2
        return pid
    t = [("entree", "patch"), ("sortie", "patch"), ("paroi", "wall")]
    if rejet:
        t.append(("ambiance", "patch"))
    info = secteur(cas, P, Q, cl, t)
    info.update(xs=xs, Rs=Rs, nr=nr, nz=n1 + n2)
    return info


# ---------------------------------------------------------------------------
#  2. aspirateur FLINDT
# ---------------------------------------------------------------------------
RCOL = 0.200                                            # rayon au col (m)
A_, C_, B_ = (0.3545, 0.3054), (0.6147, 0.1700), (1.1580, 1.0234)
ZS1, ZS2, ZCONE, ZFIN = 1.427, 2.210, 2.7247, 7.275     # sections (en rayons de col)


def paroi_flindt():
    """Rayon de paroi R(z) (rayons de col) : cône exact, puis coude équivalent lissé."""
    from scipy.interpolate import UnivariateSpline
    d = np.loadtxt(os.path.join(REF, "flindt_paroi.csv"), delimiter=",")
    t85 = np.tan(np.radians(8.5))
    rc = B_[1] + (ZCONE - B_[0])*t85
    rfin = d[-1, 1]
    z, r = d[(d[:, 0] > ZCONE + 0.02) & (d[:, 0] < ZFIN - 0.01)].T
    z, r = np.r_[ZCONE, z, ZFIN], np.r_[rc, r, rfin]
    w = np.ones(len(z)); w[0] = w[-1] = 50
    s = UnivariateSpline(z, r, w=w, k=4, s=len(z)*(0.0025)**2)
    return lambda x: np.where(x <= ZCONE, B_[1] + (x - B_[0])*t85, s(np.minimum(x, ZFIN)))


def entree_flindt():
    """Section de sortie de roue z(r), polynôme de degré 5 ajusté sur la figure."""
    d = np.loadtxt(os.path.join(REF, "flindt_section_entree.csv"), delimiter=",")
    r, z = np.r_[A_[1], d[1:-1, 2], B_[1]], np.r_[A_[0], d[1:-1, 1], B_[0]]
    w = np.ones(len(r)); w[0] = w[-1] = 100
    c = np.polyfit(r, z, 5, w=w)
    return lambda x: np.polyval(c, x)


def tfi(G, D, B, H):
    """Interpolation transfinie : G (i=0), D (i=ni), B (j=0), H (j=nj)."""
    def absc(c):
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
        return s/s[-1]
    ni, nj = len(B) - 1, len(G) - 1
    sb, sh, sg, sd = absc(B), absc(H), absc(G), absc(D)
    # abscisses locales qui raccordent les répartitions des côtés opposés
    e = np.linspace(0, 1, nj + 1)[None]; x = np.linspace(0, 1, ni + 1)[:, None]
    xi = sb[:, None]*(1 - sg[None]) + sh[:, None]*sg[None]
    et = sg[None]*(1 - xi) + sd[None]*xi
    xi, et = xi[..., None], et[..., None]
    return ((1 - xi)*G[None] + xi*D[None] + (1 - et)*B[:, None] + et*H[:, None]
            - ((1 - xi)*(1 - et)*G[0] + (1 - xi)*et*G[-1] + xi*(1 - et)*D[0] + xi*et*D[-1]))


def nappe_flindt(f=1.0, d1=0.004, zfin=ZFIN, zE=1.22, bombe=0.35, n1=9, zs=2.05):
    """
    Couronne (ni+1, nj+1, 2) et coeur (zc, rc), en rayons de col.
    i = 0 : sortie de roue ; j = 0 : cône de roue puis cercle de raccord ; j = nj : paroi.
    """
    Rp, zent = paroi_flindt(), entree_flindt()
    nj = round(34*f)
    # zE : pied, à la paroi, de la ligne issue du moyeu ; bombe : fraction du bombé
    # de la section d'entrée transmise à cette ligne ; zs : première section plane
    n1, n2, n3 = round(n1*f), round(58*f), round(48*f)
    rcs = 0.35                                        # cercle de raccord en zs
    ech = lambda n_, d_, p0: bilaterale(1.0, n_, p0/f, d_)
    # 1. section d'entrée, répartie en abscisse curviligne
    rr = np.linspace(A_[1], B_[1], 4001); zz = zent(rr)
    s = np.r_[0, np.cumsum(np.hypot(np.diff(zz), np.diff(rr)))]
    r_ = np.interp(ech(nj, d1/s[-1], 0.022)*s[-1], s, rr); G = np.c_[zent(r_), r_]
    G[0], G[-1] = A_, B_
    # 2. ligne issue du bord du moyeu : corde + fraction du bombé de l'entrée
    E = np.array([zE, float(Rp(zE))]); C0 = np.array(C_)
    u = ech(nj, d1/np.hypot(*(E - C0)), 0.020)[:, None]
    sg = (s/s[-1]); ch = (1 - sg)[:, None]*np.array(A_) + sg[:, None]*np.array(B_)
    dev = np.c_[zz, rr] - ch
    M_ = (1 - u)*C0 + u*E + bombe*np.c_[np.interp(u[:, 0], sg, dev[:, 0]), np.interp(u[:, 0], sg, dev[:, 1])]
    # 3. première section plane
    D = np.c_[np.full(nj + 1, zs), rcs + (float(Rp(zs)) - rcs)*ech(nj, d1/0.75, 0.030)]
    # côtés
    ac = np.linspace(0, 1, n1 + 1)[:, None]
    zp1 = np.linspace(B_[0], zE, n1 + 1)
    b1 = tfi(G, M_, (1 - ac)*np.array(A_) + ac*C0, np.c_[zp1, Rp(zp1)])
    zcoeur = C_[0] + bilaterale(zs - C_[0], n2, 0.016/f, 0.026/f)
    t = (zcoeur - C_[0])/(zs - C_[0])
    rcoeur = C_[1] + (rcs - C_[1])*(0.5*t + 0.5*(3*t**2 - 2*t**3))
    zp2 = zE + bilaterale(zs - zE, n2, (zp1[-1] - zp1[-2]), 0.026/f)
    b2 = tfi(M_, D, np.c_[zcoeur, rcoeur], np.c_[zp2, Rp(zp2)])
    amont = np.vstack([b1, b2[1:]])
    # 4. aval : sections planes
    zav = zs + geometrique(zfin - zs, n3, 0.026/f)
    rav = rcs*Rp(zav)/Rp(zs)
    eg = (D[:, 1] - rcs)/(D[-1, 1] - rcs)
    aval = np.stack([np.repeat(zav[:, None], nj + 1, 1), rav[:, None] + (Rp(zav) - rav)[:, None]*eg[None]], -1)
    ann = np.vstack([amont, aval[1:]])
    zc = np.r_[zcoeur, zav[1:]]; rc = np.r_[rcoeur, rav[1:]]
    return ann, zc, rc


def classer_flindt(zfin, rjet=None):
    zent, Rp = entree_flindt(), paroi_flindt()
    tc = (C_[1] - A_[1])/(C_[0] - A_[0])

    def cl(z, r, nz, nr):
        z, r = z/RCOL, r/RCOL
        pid = np.full(len(z), -1)
        pid[z > zfin - 1e-4] = 1
        m = (pid < 0) & (np.abs(z - C_[0]) < 1e-4) & (r < C_[1]*1.001)
        pid[m] = 3
        if rjet:
            pid[m & (r < rjet)] = 4
        moy = (pid < 0) & (r < A_[1]) & (np.abs(r - (A_[1] + tc*(z - A_[0]))) < 4e-3) & (nr < 0)
        pid[moy] = 3
        # paroi avant l'entrée : la première face de ceinture est à moins de 0,006 R de la section d'entrée
        pid[(pid < 0) & (np.abs(r - Rp(z)) < 2.5e-3) & (nr > 0.9)] = 2
        ent = (pid < 0) & (np.abs(z - zent(np.clip(r, A_[1], B_[1]))) < 6e-3) & (nz < 0)
        pid[ent] = 0
        pid[pid < 0] = 2
        return pid
    return cl


TYPES_F = [("entree", "patch"), ("sortie", "patch"), ("paroi", "wall"), ("moyeu", "wall")]


def flindt(cas, dim=3, f=1.0, d1=0.004, n=None, m=None, zfin=ZFIN, rjet=None):
    """Aspirateur FLINDT complet. rjet : rayon de la buse percée dans le moyeu (rayons de col)."""
    ann, zc, rc = nappe_flindt(f, d1, zfin)
    t = TYPES_F + ([("buse", "patch")] if rjet else [])
    cl = classer_flindt(zfin, rjet)
    if dim == 3:
        n = n or round(20*f); m = m or max(3, round(4*f))
        return revolution(cas, ann*RCOL, zc*RCOL, rc*RCOL, n, m, cl, t)
    # 2D : le coeur est une simple bande radiale
    nc = round(12*f)
    e = np.linspace(0, 1, nc + 1)
    bande = np.stack([np.repeat(zc[:, None], nc + 1, 1), rc[:, None]*e[None]], -1)
    P, Q = nappe([ann*RCOL, bande*RCOL], 1e-7)
    return secteur(cas, P, Q, cl, t)


# ---------------------------------------------------------------------------
#  3. cône droit, entrée en S1
# ---------------------------------------------------------------------------
def cone(cas, demi_angle=8.5, L=ZCONE - ZS1, f=1.0, d1=0.004, aval="flindt", Laval=4.0):
    """
    Entrée : section de mesure S1 (R = 1,0636 rayon de col).
    aval = "flindt"  : cône FLINDT puis coude équivalent (demi_angle et L ignorés) ;
    aval = "tube"    : cône (demi_angle, L) prolongé par un tube droit de longueur Laval.
    """
    nj = round(60*f)
    R1 = B_[1] + (ZS1 - B_[0])*np.tan(np.radians(8.5))
    eta = 1 - geometrique(1.0, nj, d1/R1)[::-1]
    if aval == "flindt":
        Rp = paroi_flindt()
        z = ZS1 + geometrique(ZFIN - ZS1, round(150*f), 0.020/f)
        R = Rp(z)
    else:
        n1 = round(max(60, 60*(L/1.3)**0.6)*f)
        z1 = ZS1 + np.linspace(0, L, n1 + 1)
        z2 = z1[-1] + geometrique(Laval, round(50*f), L/n1)
        z = np.r_[z1, z2[1:]]
        R = R1 + np.minimum(z - ZS1, L)*np.tan(np.radians(demi_angle))
    B = np.stack([np.repeat(z[:, None], nj + 1, 1), R[:, None]*eta[None]], -1)*RCOL
    P, Q = nappe([B], 1e-7)
    z0, z1_ = z[0]*RCOL, z[-1]*RCOL

    def cl(zz, r, nz, nr):
        return np.where(zz < z0 + 1e-7, 0, np.where(zz > z1_ - 1e-7, 1, 2))
    info = secteur(cas, P, Q, cl, TYPES_F[:3])
    info.update(R1=R1*RCOL, z=z*RCOL, R=R*RCOL)
    return info
