"""
J2 - De la houle au mouvement du navire
=======================================
1. On construit un spectre de houle JONSWAP (Hs, Tp).
2. On en tire une série temporelle de houle (somme de sinusoïdes à phases aléatoires).
3. On fait passer la houle dans un RAO de roulis (modèle 1 degré de liberté).
4. On vérifie : le Hs retrouvé dans la série doit être proche du Hs demandé.
"""

import numpy as np
import matplotlib.pyplot as plt

# ---------------------------------------------------------------
# 0. Paramètres (c'est ici qu'on joue)
# ---------------------------------------------------------------
Hs = 4.0          # hauteur significative [m]
Tp = 18.0         # période du pic [s]
gamma = 3.3       # facteur de pic JONSWAP (3.3 = valeur standard)

T_roulis = 20.0   # période propre de roulis du navire [s]
zeta = 0.05       # amortissement = 5 % de l'amortissement critique
RAO_statique = 1.0  # réponse en degrés de roulis par degré de pente de houle (valeur illustrative)

duree = 3 * 3600  # durée simulée : 3 h [s]
dt = 0.5          # pas de temps de la série [s]
graine = 42       # graine du tirage aléatoire (même graine = même série)

# ---------------------------------------------------------------
# 1. Spectre JONSWAP S(w) [m² s/rad]
# ---------------------------------------------------------------
def jonswap(w, Hs, Tp, gamma):
    wp = 2 * np.pi / Tp                       # pulsation du pic
    sigma = np.where(w <= wp, 0.07, 0.09)     # largeur du pic, côté gauche / droit
    pm = (5 / 16) * Hs**2 * wp**4 / w**5 * np.exp(-1.25 * (wp / w)**4)   # Pierson-Moskowitz
    pic = gamma ** np.exp(-(w - wp)**2 / (2 * sigma**2 * wp**2))          # renforcement du pic
    S = pm * pic
    # Normalisation : on force l'aire du spectre à valoir Hs²/16 (car Hs = 4 * sqrt(m0))
    m0 = np.trapezoid(S, w)
    return S * (Hs**2 / 16) / m0

N = 4000                                  # nombre de composantes (assez pour que la série ne se répète pas sur 3 h)
w = np.linspace(0.15, 2.0, N)             # pulsations étudiées [rad/s]
dw = w[1] - w[0]
S_houle = jonswap(w, Hs, Tp, gamma)

# ---------------------------------------------------------------
# 2. Série temporelle de houle eta(t)
#    Chaque composante : amplitude a_i = sqrt(2 S(w_i) dw), phase aléatoire
# ---------------------------------------------------------------
rng = np.random.default_rng(graine)
phases = rng.uniform(0, 2 * np.pi, N)
amplitudes = np.sqrt(2 * S_houle * dw)

t = np.arange(0, duree, dt)
eta = np.zeros_like(t)
for a_i, w_i, phi_i in zip(amplitudes, w, phases):
    eta += a_i * np.cos(w_i * t + phi_i)

# ---------------------------------------------------------------
# 3. RAO de roulis (oscillateur à 1 ddl) et mouvement du navire
# ---------------------------------------------------------------
wn = 2 * np.pi / T_roulis
r = w / wn                                               # fréquence rapportée à la fréquence propre
H = RAO_statique / ((1 - r**2) + 2j * zeta * r)          # RAO complexe : amplitude ET phase
k = w**2 / 9.81                                          # nombre d'onde (eau profonde)
# La houle excite le roulis par sa pente k*a ; on convertit en degrés
roulis = np.zeros_like(t)
for a_i, w_i, phi_i, H_i, k_i in zip(amplitudes, w, phases, H, k):
    pente_deg = np.degrees(k_i * a_i)
    roulis += np.abs(H_i) * pente_deg * np.cos(w_i * t + phi_i + np.angle(H_i))

# ---------------------------------------------------------------
# 4. Vérifications
# ---------------------------------------------------------------
Hs_retrouve = 4 * np.std(eta)
print(f"Hs demandé  : {Hs:.2f} m")
print(f"Hs retrouvé : {Hs_retrouve:.2f} m  (écart {100*(Hs_retrouve/Hs-1):+.1f} %)")
print(f"Roulis : écart-type {np.std(roulis):.2f}°, maximum {np.max(np.abs(roulis)):.2f}° sur 3 h")

# ---------------------------------------------------------------
# 5. Graphiques
# ---------------------------------------------------------------
fig, ax = plt.subplots(3, 1, figsize=(10, 10))

ax[0].plot(2 * np.pi / w, S_houle / S_houle.max(), label="Spectre de houle (normalisé)")
ax[0].plot(2 * np.pi / w, np.abs(H)**2 / np.max(np.abs(H)**2), label="|RAO roulis|² (normalisé)")
ax[0].set_xlabel("Période [s]"); ax[0].set_xlim(4, 30); ax[0].legend(); ax[0].grid(alpha=0.3)
ax[0].set_title(f"JONSWAP Hs = {Hs} m, Tp = {Tp} s  /  roulis propre {T_roulis} s")

fen = t < 600   # on n'affiche que les 10 premières minutes
ax[1].plot(t[fen], eta[fen]); ax[1].set_ylabel("Houle η [m]"); ax[1].grid(alpha=0.3)
ax[2].plot(t[fen], roulis[fen], color="C1"); ax[2].set_ylabel("Roulis [°]")
ax[2].set_xlabel("Temps [s]"); ax[2].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("houle_jonswap.png", dpi=120)
print("Figure enregistrée : houle_jonswap.png")
