# -*- coding: utf-8 -*-
"""
estimation.py -- traînée d'un foil à la main, pour situer le calcul.

Frottement de plaque plane turbulente (Schoenherr), facteurs de forme et culots de bord de fuite épais (Hoerner, 1965).
Couche limite turbulente partout ; ni jonctions, ni embruns. La traînée induite s'ajoute à part.
"""
import math


def frottement(Re):
    """Cf moyen d'une plaque plane turbulente (Schoenherr)"""
    cf = 0.004
    for _ in range(50):
        cf = (0.242 / math.log10(Re * cf)) ** 2
    return cf


def culot(Cf, bf):
    """traînée d'un bord de fuite épais, rapportée à la corde ; bf = épaisseur / corde"""
    return bf * 0.135 / (2 * Cf / bf) ** (1 / 3.0) if bf > 0 else 0.0


def profil(Re, t, bf):
    """traînée d'un profil sans portance, turbulent partout ; t et bf : épaisseurs relatives du profil et du bord de fuite"""
    Cf = frottement(Re)
    return 2.05 * Cf * (1 + 2 * t + 60 * t ** 4) + culot(Cf, bf)


def parasite(P, U, nu=1.1e-6, rho=1000.0):
    """traînée sans portance de chaque pièce [N], foil complet ; P : parametres.json"""
    q, d = 0.5 * rho * U ** 2, {}
    for p in ("aile", "stab"):
        d[p] = q * P[p + "_S"] * 1e-4 * profil(U * P[p + "_cma"] / 1000 / nu, P[p + "_t"] / 100, P[p + "_bf"] / 100)
    c = P["mat_corde"] / 1000
    h = (P["immersion"] - P["fus_dessous"] - P["fus_haut"]) / 1000              # longueur mouillée
    d["mat"] = q * c * h * profil(U * c / nu, P["mat_t"] / 100, P["mat_bf"] / 100)
    L = P["fus_long"] / 1000
    mouillee = 2 * (0.9 * P["fus_larg"] + 0.75 * P["fus_haut"]) / 1000 * L * 0.9
    D = (P["fus_larg"] + P["fus_haut"]) / 2000
    d["fuselage"] = q * mouillee * frottement(U * L / nu) * (1 + 1.5 * (D / L) ** 1.5 + 7 * (D / L) ** 3)
    return d
