"""
J4 - Mouvement de cuve irrégulier pour OpenFOAM (sixDoFMotion)
===============================================================
Reprend la chaîne du J2 : spectre JONSWAP -> série de houle -> RAO de roulis,
puis écrit le roulis dans constant/6DoF.dat au format OpenFOAM.

Cas choisi : navire "raide" (période de roulis 9 s) dans une mer Tp = 9 s.
C'est volontairement un cas défavorable : la houle, le roulis du navire et
le ballottement de la cuve (8,8 s à 33 %) sont accordés -> on veut des impacts.

Usage : python3 generer_mouvement.py   (depuis le dossier du cas)
Format OpenFOAM 13 : fonction sixDoFMotion, rotation donnée en table (en degrés).
"""
import numpy as np

# --- Paramètres -------------------------------------------------
Hs, Tp, gamma = 6.0, 9.0, 3.3    # état de mer
T_roulis, zeta = 9.0, 0.05       # navire raide, amortissement 5 %
duree = 1800.0                   # durée simulée [s] (30 min)
dt = 0.1                         # pas de temps du fichier [s]
graine = 1
roulis_ecart_type = 4.0       # roulis visé [°] : le RAO est illustratif, on le calibre sur un roulis réaliste
fichier = "constant/mouvement"   # inclus dans dynamicMeshDict

# --- Spectre JONSWAP --------------------------------------------
def jonswap(w, Hs, Tp, gamma):
    wp = 2 * np.pi / Tp
    sigma = np.where(w <= wp, 0.07, 0.09)
    S = (5/16) * Hs**2 * wp**4 / w**5 * np.exp(-1.25 * (wp/w)**4) \
        * gamma ** np.exp(-(w - wp)**2 / (2 * sigma**2 * wp**2))
    return S * (Hs**2 / 16) / np.trapezoid(S, w)

N = 2000
w = np.linspace(0.2, 2.5, N)
dw = w[1] - w[0]                 # 2*pi/dw > durée : pas de répétition
S = jonswap(w, Hs, Tp, gamma)
a = np.sqrt(2 * S * dw)
phi = np.random.default_rng(graine).uniform(0, 2*np.pi, N)

# --- RAO de roulis (1 ddl), excitation par la pente de houle ----
r = w / (2*np.pi / T_roulis)
H = 1 / ((1 - r**2) + 2j * zeta * r)
pente_deg = np.degrees(w**2 / 9.81 * a)

t = np.arange(0, duree + 10, dt)
roulis = np.zeros_like(t)
for ai, wi, pi_, Hi, si in zip(a, w, phi, H, pente_deg):
    roulis += np.abs(Hi) * si * np.cos(wi * t + pi_ + np.angle(Hi))

# Calibrage de l'amplitude (le RAO simplifié ne donne pas des degrés réalistes)
roulis *= roulis_ecart_type / roulis.std()

# Montée progressive sur 30 s pour ne pas démarrer brutalement
rampe = np.clip(t / 30.0, 0, 1)
roulis *= rampe

print(f"Roulis : écart-type {roulis.std():.2f}°, max {np.abs(roulis).max():.2f}°")

# --- Écriture au format OpenFOAM 13 (sixDoFMotion) --------------
# translation et rotation sont des fonctions du temps (Function1).
# rotation : table de (temps (rx ry rz)), en degrés ; roulis = rotation autour de x.
with open(fichier, "w") as f:
    f.write("translation constant (0 0 0);\n\n")
    f.write("rotation table\n(\n")
    for ti, ri in zip(t, roulis):
        f.write(f"    ({ti:.2f} ({ri:.5f} 0 0))\n")
    f.write(");\n")
print(f"Fichier écrit : {fichier} ({len(t)} lignes)")
