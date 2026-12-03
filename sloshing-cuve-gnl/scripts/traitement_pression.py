"""
J5 - Traitement d'un signal de pression de ballottement
=======================================================
Suit les 5 étapes de l'exercice type :
  1. Lire les données, contrôler le pas de temps et les anomalies
  2. Tracer le signal brut, calculer moyenne, écart-type, RMS
  3. Estimer une PSD (méthode de Welch)
  4. Détecter les impacts (seuil + proéminence + séparation temporelle)
  5. Statistiques : probabilité de dépassement, loi de Weibull, extrapolation

Usage : python3 traitement_pression.py postProcessing/probes/0/p
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal, stats

fichier = sys.argv[1] if len(sys.argv) > 1 else "postProcessing/probes/0/p"

# --- Paramètres d'analyse (à justifier, et à faire varier) -----
p_ref = 1e6          # pression de référence du calcul [Pa]
t_debut = 30.0       # on ignore la montée progressive du mouvement [s]
sonde = 3            # 3 = coin haut gauche (zone d'impact au plafond)
seuil = 0.5          # seuil de détection d'un impact [bar]
proeminence = 0.2    # un pic doit dépasser son voisinage d'au moins ça [bar]
separation = 3.0     # deux impacts à moins de 3 s = un seul événement [s]
duree_cible = 3 * 3600   # durée de référence pour l'extrapolation : 3 h [s]
noms = ["Paroi bas", "Paroi niveau repos", "Paroi mi-hauteur air",
        "Coin haut", "Plafond centre"]

# =================================================================
# 1. Lecture et contrôle qualité
# =================================================================
d = np.loadtxt(fichier, comments="#")
t_brut = d[:, 0]
print("=== 1. Contrôle des données ===")
print(f"{len(t_brut)} lignes, de {t_brut[0]:.1f} à {t_brut[-1]:.1f} s")

# Instants en double (pas de temps nul) : on les retire
n_avant = len(t_brut)
t_brut, idx = np.unique(t_brut, return_index=True)
d = d[idx]
print(f"Instants en double retirés : {n_avant - len(t_brut)}")

# Valeurs invalides (sonde hors du maillage)
invalides = (d[:, 1:] < -1e300).sum()
print(f"Valeurs invalides (sonde hors maillage) : {invalides}")

dt = np.diff(t_brut)
print(f"Pas de temps : min {dt.min()*1000:.2f} ms, médian {np.median(dt)*1000:.2f} ms, max {dt.max()*1000:.0f} ms")
print("  -> pas variable (le solveur s'adapte au nombre de Courant) : on rééchantillonne pour la PSD,")
print("     mais on détecte les pics sur le signal BRUT pour ne pas les écrêter.")

garde = t_brut >= t_debut
t = t_brut[garde]
P = (d[garde, 1:] - p_ref) / 1e5          # pression relative en bar

# =================================================================
# 2. Signal brut et indicateurs
# =================================================================
print("\n=== 2. Indicateurs (après t = 30 s) ===")
print(f"{'Sonde':<22}{'moyenne':>9}{'écart-type':>12}{'RMS':>8}{'max':>8}  [bar]")
for j, nom in enumerate(noms):
    x = P[:, j]
    rms = np.sqrt(np.mean(x**2))
    print(f"{nom:<22}{x.mean():9.3f}{x.std():12.3f}{rms:8.3f}{x.max():8.2f}")
print("  RMS = écart-type seulement pour un signal centré : ici la moyenne (hydrostatique) n'est pas nulle.")

# =================================================================
# 3. PSD de Welch (sur signal rééchantillonné à pas constant)
# =================================================================
fe = 20.0                                   # fréquence d'échantillonnage du rééchantillonnage [Hz]
tu = np.arange(t[0], t[-1], 1 / fe)
x_niveau = np.interp(tu, t, P[:, 1])        # sonde au niveau du repos : signal continu, bon pour la PSD
nperseg = int(200 * fe)                     # segments de 200 s : ~20 périodes de 9 s par segment
f, psd = signal.welch(x_niveau - x_niveau.mean(), fs=fe, nperseg=nperseg)
f_pic = f[np.argmax(psd[1:]) + 1]
print("\n=== 3. PSD (sonde au niveau de repos) ===")
print(f"Segments de {nperseg/fe:.0f} s -> résolution {f[1]*1000:.1f} mHz, {len(tu)//nperseg} segments moyennés")
print(f"Pic de la PSD : {f_pic:.3f} Hz, soit une période de {1/f_pic:.2f} s")

# =================================================================
# 4. Détection des impacts (sur le signal brut)
# =================================================================
def detecter(t, x, seuil, proeminence, separation):
    """Pics au-dessus du seuil, assez proéminents, regroupés s'ils sont trop proches."""
    i_pics, _ = signal.find_peaks(x, height=seuil, prominence=proeminence)
    evenements = []
    for i in i_pics:
        if evenements and t[i] - t[evenements[-1]] < separation:
            if x[i] > x[evenements[-1]]:     # même événement : on garde le plus fort
                evenements[-1] = i
        else:
            evenements.append(i)
    return np.array(evenements, dtype=int)

x = P[:, sonde]
imp = detecter(t, x, seuil, proeminence, separation)
pics = x[imp]
duree = t[-1] - t[0]
print(f"\n=== 4. Impacts sur la sonde '{noms[sonde]}' ===")
print(f"Seuil {seuil} bar, proéminence {proeminence} bar, séparation {separation} s")
print(f"{len(imp)} impacts sur {duree/60:.1f} min, soit {len(imp)/duree*3600:.0f} par heure")
n_sans_regroupement = len(signal.find_peaks(x, height=seuil, prominence=proeminence)[0])
print(f"(sans regroupement on en aurait compté {n_sans_regroupement} : double comptage évité)")

print("Sensibilité au seuil :")
for s in [0.3, 0.5, 1.0, 2.0]:
    n = len(detecter(t, x, s, proeminence, separation))
    print(f"  seuil {s:.1f} bar -> {n:4d} impacts")

# =================================================================
# 5. Statistiques et extrapolation
# =================================================================
print("\n=== 5. Statistiques ===")
pics_tries = np.sort(pics)
prob_dep = 1 - np.arange(1, len(pics_tries) + 1) / (len(pics_tries) + 1)   # probabilité de dépassement empirique

# Loi de Weibull ajustée sur les excès au-dessus du seuil
c, loc, echelle = stats.weibull_min.fit(pics - seuil, floc=0)
print(f"Weibull ajustée sur les excès : forme {c:.2f}, échelle {echelle:.2f} bar")

# Valeur la plus probable du maximum sur 3 h : quantile de probabilité 1 - 1/N(3 h)
taux = len(pics) / duree
N_cible = taux * duree_cible
def quantile_3h(c, e):
    return seuil + stats.weibull_min.ppf(1 - 1 / N_cible, c, 0, e)
p_3h = quantile_3h(c, echelle)

# Incertitude par bootstrap : on refait l'ajustement sur des tirages des impacts
rng = np.random.default_rng(0)
boot = []
for _ in range(500):
    tirage = rng.choice(pics, size=len(pics), replace=True)
    cb, _, eb = stats.weibull_min.fit(tirage - seuil, floc=0)
    boot.append(quantile_3h(cb, eb))
ic = np.percentile(boot, [5, 95])

print(f"Maximum observé sur {duree/60:.0f} min : {pics.max():.2f} bar")
print(f"Maximum le plus probable extrapolé sur 3 h (~{N_cible:.0f} impacts) : {p_3h:.2f} bar")
print(f"Intervalle 90 % par bootstrap : [{ic[0]:.2f} ; {ic[1]:.2f}] bar")
print("Rappel : maillage de 0,5 m -> pics d'impact NON résolus, valeurs indicatives (exercice de méthode).")

# =================================================================
# Figures
# =================================================================
fig, ax = plt.subplots(2, 2, figsize=(13, 9))

ax[0, 0].plot(t, x, lw=0.4, color="grey", label="Signal brut")
ax[0, 0].plot(t[imp], pics, "o", ms=3, color="C3", label=f"Impacts détectés ({len(imp)})")
ax[0, 0].axhline(seuil, color="C3", ls="--", lw=0.8, label=f"Seuil {seuil} bar")
ax[0, 0].set_xlabel("Temps [s]"); ax[0, 0].set_ylabel("Pression relative [bar]")
ax[0, 0].set_title(f"1-2. Sonde '{noms[sonde]}' sur 30 min"); ax[0, 0].legend(); ax[0, 0].grid(alpha=0.3)

i_max = imp[np.argmax(pics)]
zoom = (t > t[i_max] - 20) & (t < t[i_max] + 20)
ax[0, 1].plot(t[zoom], x[zoom], ".-", ms=2, lw=0.6)
ax[0, 1].plot(t[i_max], x[i_max], "o", color="C3")
ax[0, 1].set_xlabel("Temps [s]"); ax[0, 1].set_ylabel("Pression relative [bar]")
ax[0, 1].set_title("Zoom sur l'impact le plus fort (points = pas de temps)"); ax[0, 1].grid(alpha=0.3)

ax[1, 0].semilogy(1 / f[1:], psd[1:])
ax[1, 0].set_xlim(1, 30); ax[1, 0].set_xlabel("Période [s]"); ax[1, 0].set_ylabel("PSD [bar²/Hz]")
ax[1, 0].set_title(f"3. PSD de Welch, sonde niveau de repos (pic à {1/f_pic:.1f} s)"); ax[1, 0].grid(alpha=0.3, which="both")

xs = np.linspace(seuil, max(pics.max(), p_3h) * 1.1, 200)
ax[1, 1].semilogy(pics_tries, prob_dep, "o", ms=3, label="Impacts (empirique)")
ax[1, 1].semilogy(xs, stats.weibull_min.sf(xs - seuil, c, 0, echelle), label="Weibull ajustée")
ax[1, 1].axvline(p_3h, color="C3", ls="--", lw=0.8, label=f"Max probable 3 h : {p_3h:.1f} bar")
ax[1, 1].axvspan(ic[0], ic[1], color="C3", alpha=0.1, label="IC 90 % (bootstrap)")
ax[1, 1].set_xlabel("Pression de pic [bar]"); ax[1, 1].set_ylabel("Probabilité de dépassement")
ax[1, 1].set_title("5. Statistique des impacts et extrapolation"); ax[1, 1].legend(); ax[1, 1].grid(alpha=0.3, which="both")

plt.tight_layout()
plt.savefig("traitement_pression.png", dpi=120)
print("\nFigure enregistrée : traitement_pression.png")
