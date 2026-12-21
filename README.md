# cfd-toolbox

Cas de validation et outils CFD (OpenFOAM) de **Raphaël Duhesme**, ingénieur en mécanique des fluides
(INSA Hauts-de-France, spécialité mécanique et énergétique).

Chaque cas suit la même démarche : un benchmark avec données de référence, un maillage paramétré en
Python, une validation chiffrée contre les mesures, une étude de convergence en maillage.

## Outils

- [OpenFOAM 13](https://openfoam.org) : solveur
- [classy_blocks](https://github.com/damogranlabs/classy_blocks) : maillages structurés paramétrés en Python
- [foamlib](https://github.com/gerlero/foamlib) : pilotage des cas en Python (clonage, paramètres, lancement)
- [pyvista](https://github.com/pyvista/pyvista) : post-traitement automatisé
- ParaView : visualisation

## Cas

| Cas | Domaine | Résultat clé |
| --- | --- | --- |
| [Pièce ventilée de Nielsen (IEA Annex 20)](cas/piece_nielsen_IEA_annex20) | Ventilation / HVAC | k-ε : écart moyen 3 à 7 % de U₀ aux mesures ; k-ω SST 1,7 à 2,9 fois moins précis ; GCI 2 à 3 % |
| [Profil NACA 0012 à Re = 6×10⁶ (NASA TMR)](cas/naca0012) | Aéronautique / aérodynamique externe | k-ω SST : portance à ≈ 1 % et traînée à quelques % des essais de Ladson de 0 à 12° ; Cd ≈ 0,0081 à 0°, comme CFL3D et FUN3D ; GCI ±0,7 % (Cl) et ±1,8 % (Cd) ; décrochage non capté |
| [Ballottement dans une cuve de GNL](cas/sloshing-cuve-gnl) | Naval / surface libre (VOF) | résonance retrouvée à la période propre théorique (8,84 s) ; 86 impacts en 30 min de mer irrégulière ; maximum sur 3 h extrapolé à 9,0 bar (intervalle à 90 % : 7,0 – 11,5 bar), pressions indicatives |
| [Hydrolienne à aile oscillante (Kinsey & Dumas, 2008)](cas/hydrolienne-aile-oscillante) | Énergies marines / hydrodynamique instationnaire | η = 33,6 % ± 1,4 pt contre ≈ 34 % publié ; bilan d'incertitude complet (maillage, pas de temps, cycles, domaine) sur maillage mobile |
| [Confort au vent au pied d'une tour (AIJ, cas C)](cas/confort-vent-tour) | Bâtiment / vent urbain | classe de confort NEN 8100 exacte en 77 % des points mesurés autour de la tour, jamais plus d'une classe d'écart ; vitesse sous-estimée de 9,5 % sur 1080 mesures ; quatre protections comparées : abaisser la tour de 40 à 30 m ramène le temps au-dessus de 5 m/s de 5,9 à 3,3 %, un auvent ou un socle de 5 m à 4,5 et 4,3 % ; 9 critères tenus sur 11 |
