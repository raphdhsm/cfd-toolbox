#!/usr/bin/env python3
"""
salle.py -- la salle de serveurs : géométrie, conditions mesurées et variantes.

Salle « Module 1 » de SICS ICE à Luleå (Suède), décrite par Wibron, Ljung et Lundström,
Energies 2018, 11(3), 644. L'article donne les trois cotes de la salle, les vitesses de soufflage,
les débits et les puissances des baies. Les autres cotes viennent de sa figure 1, une projection
isométrique (releve_geometrie.py) : elles sont connues à 1 cm près, et recalées ici de 2 cm au plus
pour tomber sur des lignes de grille communes (5 cm pour le haut de l'armoire électrique).

Axes : x de 0 (mur du tableau électrique) à 5,084 m (mur du fond du couloir) ; y de 0
(climatiseurs C1 et C2) à 6,484 m (C3 et C4) ; z vertical. Les deux rangées de baies tournent le dos
au couloir chaud, fermé par une porte à son extrémité libre (x = 2,084 m).
"""
import numpy as np

LX, LY, LZ = 5.084, 6.484, 3.150
CP, RAIR, P0 = 1004.4, 287.05, 101325.0

# baies : 5 par rangée, 0,60 m x 1,00 m x 2,15 m ; rangée A (R6 à R10) et rangée B (R5 à R1)
XBAIES, HBAIE = 2.084, 2.150            # extrémité libre des rangées, hauteur
YA, YB = (1.79, 2.79), (3.69, 4.69)     # rangée A : façade puis arrière ; rangée B : arrière puis façade
RANG = {6: (0, "A"), 7: (1, "A"), 8: (2, "A"), 9: (3, "A"), 10: (4, "A"),
        5: (0, "B"), 4: (1, "B"), 3: (2, "B"), 2: (3, "B"), 1: (4, "B")}
ZPLEIN, Z6, Z5 = (0.09, 1.69), (0.49, 1.05), (0.09, 0.27)

# climatiseurs : 1,225 m x 0,60 m x 2,55 m, soufflage en façade (1,00 m x 1,80 m), reprise par le dessus
HCLIM, PCLIM, ZCLIM = 2.55, 0.60, (0.09, 1.89)
XCLIM = {1: (1.634, 2.859), 2: (3.259, 4.484), 3: (1.634, 2.859), 4: (3.259, 4.484)}
XSOUF = {1: (1.759, 2.759), 2: (3.359, 4.359), 3: (1.759, 2.759), 4: (3.359, 4.359)}
MUR = {1: "y0", 2: "y0", 3: "y1", 4: "y1"}
AIRE_CLIM = 1.00*1.80

# mesures servant de conditions aux limites (tableaux 1 et 2 de l'article)
V_CLIM = {1: 0.61, 2: 0.62, 3: 0.59, 4: 0.62}               # m/s, en façade
T_CLIM = {1: 19.7, 2: 20.0, 3: 19.8, 4: 19.9}               # °C
V_BAIE = {1: 0.40, 2: 0.46, 3: 0.47, 4: 0.45, 5: 0.26, 6: 0.41, 7: 0.38, 8: 0.43, 9: 0.42, 10: 0.39}    # m/s, à l'arrière
P_BAIE = {1: 5180, 2: 5194, 3: 5161, 4: 5152, 5: 0, 6: 1762, 7: 5194, 8: 5266, 9: 5326, 10: 5198}       # W

# lignes de mesure de vitesse (figure 2 de l'article : 135,1 px/m)
LIGNES = {"L1": (3.663, 2.968), "L2": (3.019, 3.531), "L3": (2.449, 2.968), "L4": (1.849, 3.242), "L5": (4.137, 1.214)}


def rho(T):
    """Masse volumique de l'air sec à la pression atmosphérique ; T en °C."""
    return P0/(RAIR*(np.asarray(T) + 273.15))


def ouverture(b):
    """Ouverture d'une baie : (xmin, xmax, zmin, zmax)."""
    n, _ = RANG[b]
    x1 = LX - 0.075 - 0.6*n
    z = Z6 if b == 6 else Z5 if b == 5 else ZPLEIN
    return x1 - 0.45, x1, z[0], z[1]


def aire(b):
    x0, x1, z0, z1 = ouverture(b)
    return (x1 - x0)*(z1 - z0)


def debits_clims(facteur=1.0, arret=()):
    """Débit massique soufflé par chaque climatiseur (kg/s) : vitesse mesurée à la température de soufflage."""
    return {c: 0.0 if c in arret else facteur*float(rho(T_CLIM[c]))*V_CLIM[c]*AIRE_CLIM for c in V_CLIM}


def debits_baies(facteur=1.0, chaud=True):
    """Débit massique de chaque baie (kg/s). La vitesse a été mesurée à l'arrière, dans l'air chaud : la masse
    volumique est celle de l'air rejeté (point fixe : m = rho(Tav + P/(m cp)) V A). Avec chaud=False, c'est
    celle de l'air à 20 °C, comme dans le calcul publié (retrouvé à 0,1 % près par ses écarts de température)."""
    d = {}
    for b in V_BAIE:
        m = float(rho(20.0))*V_BAIE[b]*aire(b)
        if chaud:
            for _ in range(50):
                m = float(rho(20.0 + P_BAIE[b]/(m*CP)))*V_BAIE[b]*aire(b)
        d[b] = facteur*m
    return d


if __name__ == "__main__":
    mc, mb, mf = debits_clims(), debits_baies(), debits_baies(chaud=False)
    print("climatiseurs :", {c: round(v, 4) for c, v in mc.items()}, f"total {sum(mc.values()):.3f} kg/s,",
          f"{sum(V_CLIM[c]*AIRE_CLIM for c in V_CLIM)*3600:.0f} m3/h")
    print("baie  aire   m(chaud)  m(20 °C)   dT(chaud)  dT(20 °C)")
    for b in sorted(mb):
        print(f"R{b:<3d} {aire(b):.4f}  {mb[b]:.4f}   {mf[b]:.4f}    {P_BAIE[b]/(mb[b]*CP):6.2f}    {P_BAIE[b]/(mf[b]*CP):6.2f}")
    print(f"total baies {sum(mb.values()):.3f} kg/s ; puissance {sum(P_BAIE.values())} W ; "
          f"rapport des débits {sum(mc.values())/sum(mb.values()):.3f}")
    print(f"échauffement moyen des climatiseurs {sum(P_BAIE.values())/(sum(mc.values())*CP):.2f} K, "
          f"des baies {sum(P_BAIE.values())/(sum(mb.values())*CP):.2f} K")
