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
- [FreeCAD](https://www.freecad.org) et [SALOME](https://www.salome-platform.org) : géométrie paramétrique et maillage non structuré
- ParaView : visualisation

## Cas

| Cas | Domaine | Résultat clé |
| --- | --- | --- |
| [Pièce ventilée de Nielsen (IEA Annex 20)](cas/piece_nielsen_IEA_annex20) | Ventilation / HVAC | k-ε : écart moyen 3 à 7 % de U₀ aux mesures ; k-ω SST 1,7 à 2,9 fois moins précis ; GCI 2 à 3 % |
| [Profil NACA 0012 à Re = 6×10⁶ (NASA TMR)](cas/naca0012) | Aéronautique / aérodynamique externe | k-ω SST : portance à ≈ 1 % et traînée à quelques % des essais de Ladson de 0 à 12° ; Cd ≈ 0,0081 à 0°, comme CFL3D et FUN3D ; GCI ±0,7 % (Cl) et ±1,8 % (Cd) ; décrochage non capté |
| [Ballottement dans une cuve de GNL](cas/sloshing-cuve-gnl) | Naval / surface libre (VOF) | résonance retrouvée à la période propre théorique (8,84 s) ; 86 impacts en 30 min de mer irrégulière ; maximum sur 3 h extrapolé à 9,0 bar (intervalle à 90 % : 7,0 – 11,5 bar), pressions indicatives |
| [Hydrolienne à aile oscillante (Kinsey & Dumas, 2008)](cas/hydrolienne-aile-oscillante) | Énergies marines / hydrodynamique instationnaire | η = 33,6 % ± 1,4 pt contre ≈ 34 % publié ; bilan d'incertitude complet (maillage, pas de temps, cycles, domaine) sur maillage mobile |
| [Confort au vent au pied d'une tour (AIJ, cas C)](cas/confort-vent-tour) | Bâtiment / vent urbain | classe de confort NEN 8100 exacte en 77 % des points mesurés autour de la tour, jamais plus d'une classe d'écart ; vitesse sous-estimée de 9,5 % sur 1080 mesures ; quatre protections comparées : abaisser la tour de 40 à 30 m ramène le temps au-dessus de 5 m/s de 5,9 à 3,3 %, un auvent ou un socle de 5 m à 4,5 et 4,3 % ; 9 critères tenus sur 11 |
| [Aspirateur de turbine Francis (FLINDT)](cas/aspirateur-francis) | Hydroélectricité / turbomachines | diffuseur ERCOFTAC 60 : récupération de pression à 0,5 % des mesures, GCI 0,3 % ; torche de charge partielle en 3D (SST-SAS) : fréquence 0,33 n contre 0,30 n, trajectoire à 0,06 R de la PIV, pulsations 2 à 3 fois trop faibles ; sur 195 000 mailles, elle s'éteint si l'intégration en temps est plus précise ; sur 389 000, elle tient ; jet axial de 8 % du débit : pulsations divisées par 6 à 9 sur les deux maillages, sans gain de rendement |
| [Foil de wing complet : de la CAO au vol](cas/foil-wing) | Naval / hydrofoil | chaîne automatique FreeCAD → SALOME → OpenFOAM ; aile d'essai de la NACA (1955) : pente de portance à 3,4 % des mesures loin de la surface et à 0,1 % près d'elle ; traînée surestimée de 22 à 56 %, car le calcul est turbulent partout ; foil de 800 cm² pour 81,5 kg : décollage dès 4,7 m/s, 83 N de traînée à 8 m/s (environ 62 N s'il est lisse), cavitation vers 17 m/s ; 5 critères tenus sur 7 |
| [Courbe débit-pression d'un diaphragme (NIST, ISO 5167-2)](cas/diaphragme-debit-pression) | Débitmétrie / écoulements internes | courbe calculée de Re_D = 1 à 10⁶ en axisymétrique (laminaire, puis k-ω SST) ; 30 essais du NIST retrouvés à 0,24 % (écart quadratique), tous dans l'incertitude de la norme ; sous son domaine, C culmine à 0,707 vers Re_D = 200 (+17 %) et la formule prolongée surestime le débit de 26 % ; perte de charge à 1,1 % de la norme jusqu'à β = 0,649 ; arête usée, alésage, 11 modèles de turbulence ; facteur de détente de l'air à 0,35 % de la norme |
| [Refroidissement d'une salle de serveurs (SICS ICE)](cas/refroidissement-salle-serveurs) | Centres de données / thermique | salle réelle de 43 kW : 17 vitesses à 0,15 m/s et températures devant les baies à 0,3 K des mesures ; elle souffle 1,8 fois l'air utile ; débit et soufflage réglés ensemble : énergie du froid −54 % à Paris avec la porte existante, −64 % en confinement complet ; des rideaux partiels font moins bien que la porte seule ; sans eau glacée, 32 °C dépassés en 12 s |
