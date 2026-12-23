#!/usr/bin/env python3
"""
energie.py -- consommation annuelle du refroidissement selon le débit et la température de soufflage.

Traduction énergétique des résultats de la CFD, avec un modèle volontairement simple :
  - ventilateurs des climatiseurs : puissance proportionnelle au cube du débit ;
  - groupe froid : fraction ETA du COP de Carnot entre évaporateur (soufflage - 8 K) et condenseur
    (extérieur + 15 K, au moins 30 °C) ;
  - refroidissement gratuit par aéroréfrigérant dès que l'air extérieur est assez froid ;
  - pompes et ventilateurs extérieurs : 3 % de la chaleur évacuée.
ETA est calé sur le rendement d'un groupe froid à condensation par air publié par Rahmani et al.
(arXiv:1804.00703, tableau I, eau glacée à 7,2 °C).
"""
import gzip
import os

import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLIMATS = {"Paris": "paris_montsouris", "Marseille": "marignane", "Luleå": "lulea_kallax"}
P_IT = 43.433                   # kW, chaleur des baies
V_REF = 4.392                   # m3/s, débit d'air mesuré dans la salle
SFP = 1.0                       # kW par m3/s au débit mesuré
D_BATTERIE, D_EVAP = 6.0, 2.0   # K : air soufflé - eau froide ; eau froide - évaporation
D_COND, T_COND_MIN = 15.0, 30.0
D_AERO, D_EAU = 5.0, 6.0        # K : eau froide - air extérieur (aéroréfrigérant) ; échauffement de l'eau
AUX = 0.03
TABLE = np.array([(41, 2.66), (35, 3.12), (30, 3.52), (25, 3.93), (20, 4.34), (15, 4.74), (10, 5.13), (5, 5.49), (0, 5.82)])


def carnot(T_eau, T_ext):
    Te = T_eau - D_EVAP + 273.15
    Tc = np.maximum(np.asarray(T_ext) + D_COND, T_COND_MIN) + 273.15
    return Te/(Tc - Te)


ETA = float((TABLE[:, 1]*carnot(7.2, TABLE[:, 0])).sum()/(carnot(7.2, TABLE[:, 0])**2).sum())


def climat(ville):
    f = os.path.join(RACINE, "donnees", "meteo", CLIMATS[ville] + "_2010_2024.csv.gz")
    return np.array([float(l.split(";")[1]) for l in gzip.open(f, "rt")])


def ventilateurs(facteur):
    """kW ; facteur = débit / débit mesuré."""
    return SFP*V_REF*facteur**3


def gratuit(T_souf, T_ext):
    """Part de la chaleur évacuée sans compresseur (0 à 1)."""
    T_eau = T_souf - D_BATTERIE
    return np.clip((T_eau + D_EAU - (np.asarray(T_ext) + D_AERO))/D_EAU, 0, 1)


def annuel(facteur, T_souf, T_ext, p_it=P_IT):
    """Énergies annuelles en MWh : ventilateurs, compresseurs, auxiliaires ; heures de froid gratuit total."""
    pv = ventilateurs(facteur)
    q = p_it + pv
    g = gratuit(T_souf, T_ext)
    comp = (1 - g)*q/(ETA*carnot(T_souf - D_BATTERIE, T_ext))
    h = 8.766
    return dict(ventilateurs=pv*h, compresseurs=float(comp.mean())*h, auxiliaires=AUX*q*h,
                total=(pv + float(comp.mean()) + AUX*q)*h, heures_gratuites=float((g >= 1).mean())*8766,
                gratuit=float(g.mean()))


def sensibilite(cas, reference=(1.0, 20.0), villes=("Paris",)):
    """Économie (%) de chaque cas (facteur de débit, soufflage) par rapport à la référence, hypothèse par hypothèse."""
    g = globals()
    essais = [("référence", {})]
    essais += [("ventilateurs, 0,5 kW/(m3/s)", dict(SFP=0.5)), ("ventilateurs, 1,5 kW/(m3/s)", dict(SFP=1.5)),
               ("batterie, écart de 4 K", dict(D_BATTERIE=4.0)), ("batterie, écart de 9 K", dict(D_BATTERIE=9.0)),
               ("condenseur, écart de 10 K", dict(D_COND=10.0)), ("condenseur, écart de 20 K", dict(D_COND=20.0)),
               ("groupe froid, rendement -20 %", dict(ETA=0.8*ETA)), ("groupe froid, rendement +20 %", dict(ETA=1.2*ETA)),
               ("sans froid gratuit", dict(D_AERO=1e3)), ("auxiliaires, 6 %", dict(AUX=0.06))]
    R = {}
    for nom, kw in essais:
        avant = {k: g[k] for k in kw}
        g.update(kw)
        try:
            for v in villes:
                T = climat(v)
                ref = annuel(*reference, T)["total"]
                R[nom, v] = (ref, {n: annuel(*c, T)["total"] for n, c in cas.items()})
        finally:
            g.update(avant)
    return R


if __name__ == "__main__":
    print(f"ETA = {ETA:.3f}")
    for t, e in TABLE:
        print(f"  extérieur {t:4.0f} °C : COP publié {e:.2f}, modèle {ETA*float(carnot(7.2, t)):.2f}")
    for v in CLIMATS:
        T = climat(v)
        for f, ts in ((1, 20), (1, 25), (0.67, 20), (0.67, 25)):
            r = annuel(f, ts, T)
            print(f"{v:10s} débit {f:.2f} soufflage {ts} : ventil. {r['ventilateurs']:.1f}, compr. {r['compresseurs']:.1f}, "
                  f"total {r['total']:.1f} MWh/an ; froid gratuit {r['heures_gratuites']:.0f} h")
