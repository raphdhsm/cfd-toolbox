"""
J3 - Courbe de réponse de la cuve (balayage en fréquence)
A lancer depuis ~/OpenFOAM/raphd-13/run après balayage.sh
Usage : python3 analyse_balayage.py
"""
import glob
import numpy as np
import matplotlib.pyplot as plt

g, L, h = 9.81, 40.0, 10.0
k = np.pi / L
T_theorie = 2 * np.pi / np.sqrt(g * k * np.tanh(k * h))   # période propre théorique

periodes, reponses = [], []
for dossier in sorted(glob.glob("balayage/T_*")):
    T = float(dossier.split("T_")[1])
    fichiers = glob.glob(f"{dossier}/postProcessing/interfaceHeight1/*/height.dat")
    if not fichiers:
        print(f"Pas de données pour {dossier}, ignoré")
        continue
    d = np.loadtxt(fichiers[0], comments="#")
    eta_gauche, eta_droite = d[:, 2], d[:, 6]
    # Réponse = plus grande élévation (en valeur absolue) contre les deux parois
    reponses.append(max(np.abs(eta_gauche).max(), np.abs(eta_droite).max()))
    periodes.append(T)

ordre = np.argsort(periodes)
periodes = np.array(periodes)[ordre]
reponses = np.array(reponses)[ordre]
T_pic = periodes[np.argmax(reponses)]

print(f"Période propre théorique : {T_theorie:.2f} s")
print(f"Pic de réponse mesuré à : {T_pic:.2f} s")
for T, r in zip(periodes, reponses):
    print(f"  T = {T:5.2f} s  ->  élévation max {r:5.2f} m")

plt.figure(figsize=(9, 5))
plt.plot(periodes, reponses, "o-", label="OpenFOAM (élévation max contre la paroi)")
plt.axvline(T_theorie, color="red", ls="--", label=f"Théorie linéaire : {T_theorie:.2f} s")
plt.xlabel("Période d'excitation [s]")
plt.ylabel("Élévation maximale de la surface [m]")
plt.title("Courbe de réponse - cuve 40 m, 10 m d'eau, excitation 0,1 m sur 100 s")
plt.legend(); plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("courbe_reponse.png", dpi=120)
print("Figure enregistrée : courbe_reponse.png")
