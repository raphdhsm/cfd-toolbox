#!/usr/bin/env python3
"""
climat.py -- climatologie de vent de Lille-Lesquin (Météo-France, 2010-2024, données horaires)
et indicateurs de confort NEN 8100.

Transfert station -> site par la hauteur de mélange (60 m), au-dessus de laquelle le vent ne
dépend plus de la rugosité locale :
    U_site(2 m) = U10 . ln(60/z0)/ln(10/z0) . U(2 m)/U(60 m),   z0 = 0,03 m (aérodrome),
le second rapport étant lu sur le profil d'approche mesuré en soufflerie (échelle 1/100).

Symétrie : l'îlot est invariant par les 8 symétries du carré. Les 16 directions de vent
(pas de 22,5°) se ramènent donc aux trois directions calculées (et mesurées) : 0, 22,5 et 45°.
"""
import gzip
import os

import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FICHIER = os.path.join(RACINE, "donnees", "meteo", "lesquin_2010_2024_brut.csv.gz")
ECH = 100.0                     # échelle : D = 0,2 m <-> 20 m
SEUIL, SEUIL_DANGER = 5.0, 15.0
CLASSES = "ABCDE"
BORNES = np.array([2.5, 5.0, 10.0, 20.0])       # % du temps au-dessus de 5 m/s


def facteur_transfert(z0_station=0.03, h=60.0, z=2.0):
    from profil import Profil
    p = Profil("C")
    return np.log(h/z0_station)/np.log(10/z0_station)*float(p.U(z/ECH))/float(p.U(h/ECH))


def observations(annees=None):
    """(FF m/s, DD degrés, année) des heures valides ; DD = 0 : vent calme."""
    ff, dd, an = [], [], []
    with gzip.open(FICHIER, "rt") as fh:
        for l in fh:
            c = l.rstrip("\n").split(";")
            if c[1] and c[3]:
                ff.append(float(c[1]))
                dd.append(float(c[3]))
                an.append(int(c[0][:4]))
    ff, dd, an = np.array(ff), np.array(dd), np.array(an)
    if annees is not None:
        m = np.isin(an, annees)
        ff, dd, an = ff[m], dd[m], an[m]
    return ff, dd, an


class Climat:
    """Probabilités de dépassement par direction « vers » laquelle souffle le vent, n x 22,5°
    (angle trigonométrique depuis l'axe x de l'îlot). orientation : angle de l'axe x de l'îlot
    par rapport à l'est, multiple de 22,5°."""
    u = np.arange(0, 40.01, 0.05)

    def __init__(self, orientation=0.0, annees=None, z0_station=0.03):
        ff, dd, _ = observations(annees)
        self.c = facteur_transfert(z0_station)
        self.n = len(ff)
        self.E = np.zeros((16, len(self.u)))
        self.p = np.zeros(16)
        self.calme = float(np.mean(dd == 0))
        for d in range(10, 361, 10):
            f = ff[dd == d]
            if not len(f):
                continue
            h, _ = np.histogram(f, np.arange(-0.05, 40.1, 0.1))         # FF est arrondi à 0,1 m/s
            cum = np.concatenate([[len(f)], len(f) - np.cumsum(h)])
            dep = np.interp(self.u, np.arange(-0.05, 40.1, 0.1)[:len(cum)], cum)/self.n
            # l'observation couvre [d-5 ; d+5] : répartition sur les secteurs de 22,5°
            to = (270.0 - (d + np.arange(-4.75, 5, 0.5)) - orientation) % 360
            for s, w in zip(*np.unique(np.round(to/22.5).astype(int) % 16, return_counts=True)):
                self.E[s] += w/20*dep
                self.p[s] += w/20*len(f)/self.n

    def par_secteur(self, R, seuil=SEUIL):
        """R : rapports de vitesse (16, npts) -> part de chaque secteur dans le % du temps au-dessus de `seuil`."""
        return 100*np.array([np.interp(seuil/np.maximum(self.c*R[s], 1e-6), self.u, self.E[s], right=0.0) for s in range(16)])

    def depassement(self, R, seuil=SEUIL):
        """R : rapports de vitesse (16, npts) -> % du temps où la vitesse locale dépasse `seuil`."""
        return self.par_secteur(R, seuil).sum(0)

    def vitesse_moyenne(self, R):
        """Vitesse locale moyenne annuelle (m/s)."""
        m = np.array([np.trapezoid(self.E[s], self.u) for s in range(16)])
        return self.c*(m[:, None]*R).sum(0)


def classe(P):
    return np.searchsorted(BORNES, P, side="right")         # 0 = A ... 4 = E


# ---------------------------------------------------------------- symétries du carré
D4 = [np.array(m, float) for m in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]],
                                   [[1, 0], [0, -1]], [[-1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1], [-1, 0]])]


def decompose(n):
    """Direction n x 22,5° = g . (direction de base a) ; renvoie (a, g)."""
    t = np.deg2rad(22.5*n)
    for a in (0.0, 22.5, 45.0):
        b = np.array([np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))])
        for g in D4:
            if np.allclose(g @ b, [np.cos(t), np.sin(t)], atol=1e-9):
                return a, g
    raise ValueError(n)


def seize_directions(rapport, pts):
    """rapport(angle, pts2d) -> rapports de vitesse pour la direction de base ; renvoie (16, npts)."""
    R = np.zeros((16, len(pts)))
    for n in range(16):
        a, g = decompose(n)
        R[n] = rapport(a, pts @ g)          # g^-1 x = g^T x, soit x^T g en lignes
    return R


def mesures_seize(M, pts, config):
    """Idem à partir des 120 points mesurés (le vent de l'essai tourne en sens horaire : y -> -y)."""
    idx = {(round(p[0], 4) + 0.0, round(p[1], 4) + 0.0): i for i, p in enumerate(pts)}

    def rapport(a, q):
        i = [idx[(round(x, 4) + 0.0, round(-y, 4) + 0.0)] for x, y in q]
        return M[(config, a)][i]
    return seize_directions(rapport, pts[:, :2])


if __name__ == "__main__":
    c = Climat()
    print(f"{c.n} heures ; facteur de transfert U(2 m, site)/U10 = {c.c:.4f} ; calmes {100*c.calme:.1f} %")
    noms = ["O", "OSO", "SO", "SSO", "S", "SSE", "SE", "ESE", "E", "ENE", "NE", "NNE", "N", "NNO", "NO", "ONO"]
    for n in range(16):
        print(f"  vers {22.5*n:5.1f}° (vent de {noms[n]:3s}) : {100*c.p[n]:5.2f} %  U10 moyen "
              f"{np.trapezoid(c.E[n], c.u)/c.p[n]:.2f} m/s")
    print("  somme des fréquences + calmes :", c.p.sum() + c.calme)
    for R in (0.5, 0.8, 1.0, 1.2, 1.5):
        P = c.depassement(np.full((16, 1), R))[0]
        print(f"  R = {R} dans toutes les directions : P(U > 5 m/s) = {P:.2f} % -> classe {CLASSES[classe(P)]}")
    from mesures import CONFIGS, mesures
    M, pts = mesures()
    for cfg in CONFIGS:
        P = c.depassement(mesures_seize(M, pts, cfg))
        k = np.bincount(classe(P), minlength=5)
        print(f"  mesures {cfg:9s}: P moyen {P.mean():5.2f} %, max {P.max():5.2f} %, classes "
              + " ".join(f"{a}:{b}" for a, b in zip(CLASSES, k)))
