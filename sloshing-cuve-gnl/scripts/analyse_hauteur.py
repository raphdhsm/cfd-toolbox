"""
J3 - Analyse de la sonde de surface libre (interfaceHeight)
Usage : python3 analyse_hauteur.py height.dat
Trace la hauteur d'eau contre les parois et mesure la période d'oscillation.
"""
import sys
import numpy as np
import matplotlib.pyplot as plt

fichier = sys.argv[1] if len(sys.argv) > 1 else "postProcessing/interfaceHeight1/0/height.dat"
T_theorie = 8.84            # période propre calculée à la main [s]

# Colonnes : temps, puis (hB, hL) pour chaque sonde. hL = élévation par rapport au repos.
d = np.loadtxt(fichier, comments="#")
t = d[:, 0]
eta_gauche, eta_centre, eta_droite = d[:, 2], d[:, 4], d[:, 6]

# Rééchantillonnage à pas constant (le pas de temps du solveur varie)
dt = 0.05
tu = np.arange(t[0], t[-1], dt)
eg = np.interp(tu, t, eta_gauche)
ed = np.interp(tu, t, eta_droite)

# Période dominante par FFT sur le signal de la paroi gauche
spectre = np.abs(np.fft.rfft(eg - eg.mean()))
freqs = np.fft.rfftfreq(len(eg), dt)
f_pic = freqs[np.argmax(spectre[1:]) + 1]
T_fft = 1 / f_pic

# Période moyenne par passages à zéro montants (plus précise)
montants = np.where((eg[:-1] < 0) & (eg[1:] >= 0))[0]
t_zeros = tu[montants] - eg[montants] * dt / (eg[montants + 1] - eg[montants])
T_zeros = np.mean(np.diff(t_zeros))

print(f"Période théorique         : {T_theorie:.2f} s")
print(f"Période mesurée (FFT)     : {T_fft:.2f} s")
print(f"Période mesurée (zéros)   : {T_zeros:.2f} s  (écart {100*(T_zeros/T_theorie-1):+.1f} %)")
print(f"Élévation max paroi gauche: {eta_gauche.max():+.2f} m / min {eta_gauche.min():+.2f} m")
print(f"Élévation max paroi droite: {eta_droite.max():+.2f} m / min {eta_droite.min():+.2f} m")

fig, ax = plt.subplots(2, 1, figsize=(10, 7))
ax[0].plot(t, eta_gauche, label="Paroi gauche (y = -19,5 m)")
ax[0].plot(t, eta_droite, label="Paroi droite (y = +19,5 m)", alpha=0.8)
ax[0].plot(t, eta_centre, label="Centre (y = 0)", color="grey", lw=0.8)
ax[0].set_xlabel("Temps [s]"); ax[0].set_ylabel("Élévation de la surface [m]")
ax[0].set_title("Cuve 40 m, 10 m d'eau, excitation à la période propre théorique (8,84 s)")
ax[0].legend(); ax[0].grid(alpha=0.3)

ax[1].plot(1 / freqs[1:], spectre[1:] / spectre[1:].max())
ax[1].axvline(T_theorie, color="red", ls="--", label=f"Théorie : {T_theorie} s")
ax[1].set_xlim(2, 20); ax[1].set_xlabel("Période [s]"); ax[1].set_ylabel("Amplitude FFT (normalisée)")
ax[1].legend(); ax[1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("analyse_hauteur.png", dpi=120)
print("Figure enregistrée : analyse_hauteur.png")
