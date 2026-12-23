#!/usr/bin/env python3
"""
releve_article.py -- relève les mesures et les courbes publiées dans le PDF de l'article
Wibron, Ljung et Lundström, Energies 2018, 11(3), 644 (CC BY 4.0).

Les figures 3, 6, 7 et 8 y sont vectorielles : les valeurs sont lues dans les tracés eux-mêmes
(coordonnées des symboles et des courbes, graduations des axes), pas sur une image.

    python3 releve_article.py article.pdf          (dépendance : pymupdf)

Écrit donnees/lulea/ : vitesses.csv, temperatures.csv, profils_publies.csv, profils_decales.csv,
maillages_publies.csv.
"""
import csv
import os
import sys

import numpy as np
import pymupdf

SORTIE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "donnees", "lulea")
GRIS = {0.8: 0, 0.5: 1, 0.0: 2}


def sommets(g):
    """Sommets d'une ligne brisée."""
    P = [g["items"][0][1]] + [it[2] for it in g["items"] if it[0] == "l"]
    return np.array([[p.x, p.y] for p in P])


def centre(g):
    r = g["rect"]
    return np.array([(r.x0 + r.x1)/2, (r.y0 + r.y1)/2])


def cadres(dessins, wmin, hmin):
    """Rectangles blancs des axes (les fonds de figure, plus grands, sont dessinés deux fois)."""
    R = [g["rect"] for g in dessins if g["type"] == "f" and len(g["items"]) == 1 and g["fill"] == (1.0, 1.0, 1.0)]
    R = [r for r in R if r.width > 40 and r.height > 40]
    R = [r for r in R if not any(r != s and r.contains(s) for s in R)]
    return [r for r in R if r.width > wmin and r.height > hmin]


def graduations(dessins, r, axe):
    """Positions des graduations d'un axe (0 : abscisses, 1 : ordonnées) du cadre r."""
    v = []
    for g in dessins:
        q = g["rect"]
        if g["type"] == "s" and len(g["items"]) == 1:
            if axe == 0 and q.width < 1e-3 and 0.5 < q.height < 3 and abs(q.y1 - r.y1) < 0.05 and r.x0 - .1 <= q.x0 <= r.x1 + .1:
                v.append(q.x0)
            if axe == 1 and q.height < 1e-3 and 0.5 < q.width < 3 and abs(q.x0 - r.x0) < 0.05 and r.y0 - .1 <= q.y0 <= r.y1 + .1:
                v.append(q.y0)
    return np.array(sorted(set(np.round(v, 3)), reverse=(axe == 1)))


def echelle(pos, pas):
    """Fonction position -> valeur, ajustée sur les graduations 0, pas, 2 pas..."""
    val = pas*np.arange(len(pos))
    a, b = np.polyfit(pos, val, 1)
    assert np.abs(a*pos + b - val).max() < 2e-3*val.max(), "graduations irrégulières"
    return lambda p: a*np.asarray(p) + b


def lire(page, pas_x, pas_y, wmin, hmin):
    """Pour chaque cadre : (points de mesure, courbes triées du gris clair au noir)."""
    D = page.get_drawings()
    res = []
    for r in cadres(D, wmin, hmin):
        fx, fy = echelle(graduations(D, r, 0), pas_x), echelle(graduations(D, r, 1), pas_y)
        dedans = [g for g in D if r.x0 - 1 <= g["rect"].x0 and g["rect"].x1 <= r.x1 + 1 and r.y0 - 1 <= g["rect"].y0 and g["rect"].y1 <= r.y1 + 1]
        pts = [centre(g) for g in dedans if g["fill"] == (0.0, 0.0, 0.0) and len(g["items"]) == 8 and abs(g["rect"].width - g["rect"].height) < 0.05]
        crb = [(GRIS.get(round(g["color"][0], 1)), g) for g in dedans if g["type"] == "s" and len(g["items"]) > 100]
        res.append(([(float(fx(p[0])), float(fy(p[1]))) for p in pts],
                    [(i, np.c_[fx(sommets(g)[:, 0]), fy(sommets(g)[:, 1])], g) for i, g in crb], r, D, fx, fy))
    return res


def ecrire(nom, entete, lignes):
    os.makedirs(SORTIE, exist_ok=True)
    with open(os.path.join(SORTIE, nom), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(entete)
        w.writerows(lignes)
    print(f"{nom} : {len(lignes)} lignes")


def main(pdf):
    doc = pymupdf.open(pdf)

    # figure 7 : vitesses mesurées et profils calculés par les auteurs (CFX)
    fig7 = [f for f in lire(doc[10], 0.5, 0.5, 50, 100) if f[2].y1 < 400]
    fig7.sort(key=lambda f: f[2].x0)
    assert len(fig7) == 5
    vit, prof = [], []
    for n, (pts, crb, *_) in enumerate(fig7):
        for v, z in sorted(pts, key=lambda q: q[1]):
            u = 0.02*v + 0.02 if v <= 1 else 0.05*v            # incertitude de la sonde (article, 3.5)
            vit.append([f"L{n+1}", round(z*2)/2, f"{v:.3f}", f"{u:.3f}"])
            assert abs(z - round(z*2)/2) < 0.03, z
        for i, c, _ in crb:
            prof += [[f"L{n+1}", ("k-epsilon", "RSM", "DES")[i], f"{z:.4f}", f"{v:.4f}"] for v, z in c]
    ecrire("vitesses.csv", ["ligne", "z_m", "vitesse_m_s", "incertitude_m_s"], vit)
    ecrire("profils_publies.csv", ["ligne", "modele", "z_m", "vitesse_m_s"], prof)

    # figure 8 : profils RSM aux lignes L1 et L2 décalées vers le centre du couloir chaud
    fig8 = [f for f in lire(doc[10], 0.2, 0.5, 100, 100) if f[2].y0 > 400]
    fig8.sort(key=lambda f: f[2].x0)
    lig = []
    for n, (pts, crb, *_) in enumerate(fig8):
        for i, c, _ in crb:
            lig += [[f"L{n+1}", (5, 10, 15)[i], f"{z:.4f}", f"{v:.4f}"] for v, z in c]
    ecrire("profils_decales.csv", ["ligne", "decalage_cm", "z_m", "vitesse_m_s"], lig)

    # figure 3a : profil de vitesse en L1 sur les trois maillages des auteurs
    fig3 = sorted(lire(doc[6], 0.2, 0.5, 100, 100), key=lambda f: f[2].x0)[0]
    lig = []
    for i, c, g in fig3[1]:
        if i is not None and g.get("dashes", "[] 0") in ("[] 0", "", None):
            lig += [[("grossier", "moyen", "fin")[i], f"{z:.4f}", f"{v:.4f}"] for v, z in c]
    ecrire("maillages_publies.csv", ["maillage", "z_m", "vitesse_m_s"], lig)

    # figure 6 : températures à l'avant et à l'arrière des baies (barres)
    D = doc[9].get_drawings()
    axes = sorted(cadres(D, 100, 100), key=lambda r: r.x0)
    T = {}
    for face, r in zip(("avant", "arriere"), axes):
        gx, fy = graduations(D, r, 0), echelle(graduations(D, r, 1), 5)
        for g in D:
            q = g["rect"]
            if not (r.x0 - 1 <= q.x0 and q.x1 <= r.x1 + 1 and abs(q.y1 - r.y1) < 0.3 and 3 < q.height < r.height - 1 and 1 < q.width < 15):
                continue
            xc = (q.x0 + q.x1)/2
            b = int(np.argmin(np.abs(gx - xc)))             # barre CFX à gauche de la graduation, mesure à droite
            cle = "cfx" if xc < gx[b] else "mesure"
            vu = T.setdefault((face, b + 1), {}).setdefault(cle, float(fy(q.y0)))
            assert abs(vu - fy(q.y0)) < 0.05, (face, b + 1, cle, vu, fy(q.y0))      # remplissage et contour concordent
    lig = [[f"R{b}", f, f"{v['mesure']:.2f}" if "mesure" in v else "", f"{v['cfx']:.2f}" if "cfx" in v else ""]
           for (f, b), v in sorted(T.items(), key=lambda k: (k[0][0] != "avant", k[0][1]))]
    ecrire("temperatures.csv", ["baie", "face", "mesure_C", "cfx_rsm_C"], lig)


if __name__ == "__main__":
    main(sys.argv[1])
