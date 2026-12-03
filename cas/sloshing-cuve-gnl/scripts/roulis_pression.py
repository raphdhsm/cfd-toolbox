"""
Roulis imposé et pression au coin haut sur le même graphique.
Montre que les impacts arrivent pendant les paquets de grands roulis.

Usage (depuis le dossier du cas sloshingIrreg) :
    python3 ../../scripts/roulis_pression.py postProcessing/probes/0/p
"""
import sys, os
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal

fichier = sys.argv[1] if len(sys.argv) > 1 else "postProcessing/probes/0/p"

# Roulis : on rejoue generer_mouvement.py sans écrire le fichier (même graine -> même roulis)
script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "generer_mouvement.py")
ns = {}
exec(open(script).read().split("# --- Écriture")[0], ns)
t_r, roulis = ns["t"], ns["roulis"]
enveloppe = np.abs(signal.hilbert(roulis))          # enveloppe = amplitude des paquets

# Pression au coin haut (sonde 3), en bar relatif
d = np.loadtxt(fichier, comments="#")
t_p, i = np.unique(d[:, 0], return_index=True)
p = (d[i, 4] - 1e6) / 1e5

# Impacts : mêmes paramètres que traitement_pression.py
pics, _ = signal.find_peaks(p, height=0.5, prominence=0.2)
impacts = []
for k in pics:
    if t_p[k] < 30:
        continue
    if impacts and t_p[k] - t_p[impacts[-1]] < 3:
        if p[k] > p[impacts[-1]]:
            impacts[-1] = k
    else:
        impacts.append(k)
impacts = np.array(impacts)

mediane = np.median(enveloppe[(t_r > 30) & (t_r < t_p[-1])])
env_impacts = np.interp(t_p[impacts], t_r, enveloppe)
forts = p[impacts] > 2
print(f"{len(impacts)} impacts ; {100*np.mean(env_impacts > mediane):.0f} % pendant un roulis au-dessus de l'enveloppe médiane")
print(f"Impacts forts (> 2 bar) : {forts.sum()} ; {100*np.mean(env_impacts[forts] > mediane):.0f} % au-dessus de la médiane")

fig, ax = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True)
w = (t_r > 300) & (t_r < 600)
ax[0].plot(t_r[w], roulis[w], color="C1", lw=1, label="Roulis")
ax[0].plot(t_r[w], enveloppe[w], color="C1", lw=0.8, ls="--", alpha=0.7, label="Enveloppe (paquets)")
ax[0].axhline(mediane, color="grey", ls=":", lw=0.8, label="Enveloppe médiane")
ax[0].set_ylabel("Roulis [°]"); ax[0].legend(loc="upper right", fontsize=9); ax[0].grid(alpha=0.3)
wp = (t_p > 300) & (t_p < 600)
ax[1].plot(t_p[wp], p[wp], color="grey", lw=0.5)
e = impacts[(t_p[impacts] > 300) & (t_p[impacts] < 600)]
ax[1].plot(t_p[e], p[e], "o", color="C3", ms=4, label="Impacts détectés")
ax[1].set_ylabel("Pression coin haut [bar]"); ax[1].set_xlabel("Temps [s]")
ax[1].legend(fontsize=9); ax[1].grid(alpha=0.3)
ax[0].set_title("Les impacts arrivent pendant les paquets de grands roulis (extrait 300–600 s)")
plt.tight_layout()
plt.savefig("roulis_pression.png", dpi=130)
print("Figure enregistrée : roulis_pression.png")
