#!/usr/bin/env python3
"""peau.py -- lecture des resultats : pression et frottement sur la peau, coupes du champ, repartitions en envergure."""
import json
import os
import re
import warnings

import numpy as np
import pyvista as pv

from style import RACINE, PIECES

warnings.filterwarnings("ignore")
RHO = 1000.0


def cas(config, alpha=0.0, suffixe="", dossier="calcul"):
    return os.path.join(RACINE, "calculs", config, dossier, "a%+.2f" % alpha + suffixe)


def parametres(config):
    return json.load(open(os.path.join(RACINE, "calculs", config, "cao", "parametres.json")))


def peau(c, piece):
    """faces de la peau d'une piece : centres, vecteur surface sortant du solide [m2], pression [m2/s2], frottement sur la paroi, y+"""
    base = os.path.join(c, "postProcessing", "peau")
    t = max(os.listdir(base), key=float)
    m = pv.read(os.path.join(base, t, piece + ".vtk"))
    m = m if isinstance(m, pv.PolyData) else m.extract_surface()
    n = m.compute_normals(cell_normals=True, point_normals=False, auto_orient_normals=False, consistent_normals=False,
                          flip_normals=False, split_vertices=False)
    A = np.asarray(m.compute_cell_sizes(length=False, volume=False)["Area"])
    S = np.asarray(n.cell_data["Normals"]) * A[:, None]
    x = np.asarray(m.cell_centers().points)
    # un volume ferme (piece + plan de symetrie) a un flux de x positif quand les normales sortent
    if (S * (x - x.mean(0))).sum() < 0:
        S = -S
    return dict(x=x, S=S, A=A, p=np.asarray(m.cell_data["p"]), tau=-np.asarray(m.cell_data["wallShearStress"]),
                yplus=np.asarray(m.cell_data["yPlus"]), faces=m)


def efforts(d):
    """effort par face [N] : (pression, frottement)"""
    return -RHO * d["p"][:, None] * d["S"], RHO * d["tau"] * d["A"][:, None]


def repere(F, alpha):
    """(portance, trainee) dans le repere de l'eau"""
    a = np.radians(alpha)
    return F[..., 2] * np.cos(a) - F[..., 0] * np.sin(a), F[..., 0] * np.cos(a) + F[..., 2] * np.sin(a)


def par_tranches(d, valeurs, bornes):
    """integrale par tranche d'envergure ; chaque face est repartie sur l'etendue en y qu'elle couvre"""
    P, F = np.asarray(d["faces"].points), d["faces"].faces
    n = d["faces"].n_cells
    lo, hi = np.empty(n), np.empty(n)
    i = 0
    for k in range(n):
        m = F[i]; y = P[F[i + 1:i + 1 + m], 1]; lo[k], hi[k] = y.min(), y.max(); i += m + 1
    hi = np.maximum(hi, lo + 1e-7)
    r = np.zeros((len(bornes) - 1,) + valeurs.shape[1:])
    for j in range(len(bornes) - 1):
        w = np.clip(np.minimum(hi, bornes[j + 1]) - np.maximum(lo, bornes[j]), 0, None) / (hi - lo)
        r[j] = (valeurs * (w[:, None] if valeurs.ndim > 1 else w)).sum(0)
    return r


def plan(d, bornes):
    """bord d'attaque et corde par tranche d'envergure"""
    P = np.asarray(d["faces"].points)
    ba, co = [], []
    for a, b in zip(bornes[:-1], bornes[1:]):
        x = P[(P[:, 1] >= a) & (P[:, 1] <= b), 0]
        ba.append(x.min() if len(x) else np.nan); co.append(x.max() - x.min() if len(x) else np.nan)
    return np.array(ba), np.array(co)


def cp_mini(d, U, aire=2e-6):
    """Cp minimal, en ecartant les 2 mm2 les plus depressifs (une ou deux mailles d'arete vive)"""
    cp = d["p"] / (0.5 * U * U)
    o = np.argsort(cp)
    return float(cp[o][np.searchsorted(np.cumsum(d["A"][o]), aire)]), d["x"][o][np.searchsorted(np.cumsum(d["A"][o]), aire)]


def champ(c):
    """maillage volumique et derniers champs"""
    f = os.path.join(c, "x.foam")
    open(f, "w").close()
    r = pv.OpenFOAMReader(f)
    r.set_active_time_value(r.time_values[-1])
    m = r.read()["internalMesh"]
    os.remove(f)
    return m


def polygones(coupe, axes):
    """sommets 2D des polygones d'une coupe pyvista"""
    F, P, r, i = coupe.faces, np.asarray(coupe.points)[:, axes], [], 0
    while i < len(F):
        r.append(P[F[i + 1:i + 1 + F[i]]]); i += F[i] + 1
    return r


def journal(c):
    """(iterations, secondes) d'un calcul"""
    s = open(os.path.join(c, "log.foamRun"), errors="replace").read()
    return len(re.findall(r"^Time = ", s, re.M)), float(re.findall(r"ExecutionTime = ([\d.]+)", s)[-1])
