#!/usr/bin/env python3
"""
animation.py -- animation de la page GitHub : pression sur le foil et trajectoires de l'eau (figures/foil.gif).

    python3 outils/etude/animation.py [configuration] [incidence]

Les traits lumineux suivent les lignes de courant du calcul a la vitesse locale de l'eau, tres ralentie. La boucle est
sans raccord : chaque trait parcourt un nombre entier de periodes. Camera fixe : le fichier reste leger.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pyvista as pv

import peau as pe
from style import DIV, PIECES, RACINE

U, N, IPS = 8.0, 36, 12                                          # vitesse, nombre d'images, images par seconde
DUREE = 0.30                                                     # temps d'ecoulement couvert par une boucle [s]


def lignes(c):
    """lignes de courant parties en amont des bouts d'aile, de l'aile et du large ; rend [(points, temps, genre)]"""
    m = pe.champ(c).cell_data_to_point_data()
    g = np.random.default_rng(3)
    b = 0.374
    n = lambda k: g.random(k)
    bout = np.c_[np.full(34, -0.35), b - 0.004 + 0.022 * (2 * n(34) - 1), 0.030 * (2 * n(34) - 1) - 0.045]
    aile = np.c_[np.full(56, -0.35), n(56) * 0.36, 0.045 * (2 * n(56) - 1) - 0.050]
    large = np.c_[np.full(36, -0.35), n(36) * 0.62, n(36) * 0.62 - 0.25]
    r = []
    for genre, s in enumerate((bout, aile, large)):
        l = m.streamlines_from_source(pv.PolyData(s), vectors="U", integration_direction="forward", max_length=2.2,
                                      initial_step_length=0.5, max_step_length=1.0, integrator_type=45)
        i = 0
        while i < len(l.lines):
            k = l.lines[i + 1:i + 1 + l.lines[i]]; i += l.lines[i] + 1
            if len(k) > 20:
                r.append((np.asarray(l.points[k]), np.asarray(l["IntegrationTime"][k]), genre))
    return r


def main(config="foil_moyen", alpha=8.0, images=N, taille=(1280, 640)):
    c, a = pe.cas(config, alpha), np.radians(alpha)
    L = lignes(c)
    g = np.random.default_rng(5)
    points, phase, tours, genres, segments, n = [], [], [], [], [], 0
    for x, t, genre in L:
        for signe in (1, -1):                                    # l'autre moitie du foil par symetrie
            q = np.arange(t[0], t[-1], 0.0012)                   # echantillonnage regulier en temps
            k = int(g.integers(2, 4))                            # periodes parcourues pendant la boucle
            points.append(np.c_[np.interp(q, t, x[:, 0]), signe * np.interp(q, t, x[:, 1]), np.interp(q, t, x[:, 2])])
            phase.append(q * k / DUREE + g.random()); tours.append(np.full(len(q), k)); genres.append(np.full(len(q), genre))
            segments.append(np.r_[len(q), np.arange(n, n + len(q))]); n += len(q)
    phase, tours = np.concatenate(phase), np.concatenate(tours)
    tourne = lambda m: m.rotate_y(-np.degrees(a), point=(0, 0, 0))              # l'eau arrive a l'horizontale
    traits = tourne(pv.PolyData(np.concatenate(points), lines=np.concatenate(segments)))
    genres = np.concatenate(genres)
    teinte = np.array([[232, 88, 24], [23, 87, 172], [120, 143, 168]], np.uint8)[genres]      # bouts d'aile, aile, large
    force = np.array([1.0, 0.85, 0.6])[genres]
    peaux = []
    for p in PIECES:
        m = pe.peau(c, p)["faces"].copy()
        m["Cp"] = m["p"] / (0.5 * U * U)
        m = m.cell_data_to_point_data()
        for q in (m, m.reflect((0, 1, 0), point=(0, 0, 0))):
            peaux.append(tourne(q.compute_normals(auto_orient_normals=True, split_vertices=True, feature_angle=50)))
    with tempfile.TemporaryDirectory() as d:
        for i in range(images):
            f = (phase - tours * i / N) % 1.0                                   # tete nette, queue qui s'efface
            o = force * (0.07 + 0.93 * np.where(f > 0.95, (1 - f) / 0.05, f ** 3.0))
            traits["rgba"] = np.c_[teinte, (255 * o).astype(np.uint8)]
            az, el, r = np.radians(-52), np.radians(37), 1.42
            cible = np.array([0.40, -0.01, 0.045])
            pl = pv.Plotter(off_screen=True, window_size=taille); pl.set_background("white")
            for m in peaux:
                pl.add_mesh(m, scalars="Cp", cmap=DIV, clim=(-1.1, 1.1), smooth_shading=True, show_scalar_bar=False, ambient=0.4, diffuse=0.7, specular=0.2, specular_power=25)
            pl.add_mesh(traits, scalars="rgba", rgba=True, line_width=2.4, lighting=False)
            pl.camera_position = [cible + r * np.array([np.cos(az) * np.cos(el), np.sin(az) * np.cos(el), np.sin(el)]), cible, (0, 0, 1)]
            pl.camera.view_angle = 30; pl.enable_anti_aliasing("ssaa")
            pl.screenshot(os.path.join(d, "%03d.png" % i)); pl.close()
        sortie = os.path.join(RACINE, "figures", "foil.gif")
        if images == 1:
            os.replace(os.path.join(d, "000.png"), "essai.png"); return
        subprocess.run(["ffmpeg", "-v", "error", "-y", "-framerate", str(IPS), "-i", os.path.join(d, "%03d.png"), "-vf",
                        "scale=760:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=64[p];[b][p]paletteuse=dither=none:diff_mode=rectangle", sortie], check=True)
        print(sortie, "%.1f Mo" % (os.path.getsize(sortie) / 1e6))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0] if a else "foil_moyen", float(a[1]) if len(a) > 1 else 8.0, int(a[2]) if len(a) > 2 else N)
