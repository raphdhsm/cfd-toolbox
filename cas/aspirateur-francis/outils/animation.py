#!/usr/bin/env python3
"""
animation.py -- animations de la torche du calcul 3D (GIF pour le README, WebM et MP4 pour une page web, image fixe en
WebP), écrites dans figures/.

    python3 animation.py [calcul] [--tours 6.4]                 coupes du plan méridien et de la section S1
    python3 animation.py --3d <cas> <images> <début> <fin> -9   isosurface de basse pression, une image par instant
    python3 animation.py --torche <images T_SAS> 23             -> torche_3d.*  : vue de côté et vue de dessus
    python3 animation.py --jet <images T_SAS> <images T_J08> 23 -> torche_jet.* : sans jet, avec un jet de 8 %

Les vues 3D partent d'une copie du cas (liens vers constant, system et processor*) où la pression des derniers instants
est reconstruite par reconstructPar -fields '(p)' -time '<début>:'.
"""
import json
import os
import shutil
import subprocess
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
from style import *                                                   # noqa: E402,F403
import entrees as E                                                   # noqa: E402
import maillage as M                                                  # noqa: E402
import torche as T                                                    # noqa: E402

R = E.RCOL
NIVEAUX = np.linspace(-3.0, 1.0, 41)                                  # Cp ; le cœur de la torche descend à -4


def palette():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("pression", [(0, RAMPE[700]), (0.35, RAMPE[450]), (0.6, RAMPE[250]), (0.8, "#e3eefb"), (1, "#fbfbfb")])


def animer(nom="T_SAS", tours=6.4, largeur=800, hauteur=506):      # dimensions paires (H.264)
    from matplotlib.tri import Triangulation
    from PIL import Image
    plt.rcParams["savefig.bbox"] = "standard"                            # images de taille fixe
    d = json.load(open(os.path.join(RACINE, "donnees", f"torche_{nom}.json"))); cm2 = d["haut"]["cm2"]; t0 = d["haut"]["t0"]
    c, s = T.coupe(nom, "meridienne"), T.coupe(nom, "S1")
    t = c["t"]/T.TN; k = np.flatnonzero(t > t[-1] - tours)
    p0 = c["p"][t > t0].mean()                                         # pression de référence : moyenne du plan
    xm, zm = c["c"][:, 0]/R, c["c"][:, 2]/R; zone = zm < 3.4
    tm = Triangulation(xm[zone], zm[zone]); xs, ys = s["c"][:, 0]/R, s["c"][:, 1]/R; ts = Triangulation(xs, ys)
    zs = float(s["c"][0, 2]/R)
    # masque des triangles hors du domaine (le contour de la paroi est concave près du moyeu)
    Rp = M.paroi_flindt()
    for tri, X, Z in ((tm, xm[zone], zm[zone]),):
        xc, zc = X[tri.triangles].mean(1), Z[tri.triangles].mean(1)
        tri.set_mask(np.abs(xc) > Rp(np.clip(zc, M.B_[0], 3.4)) + 0.01)
    rs = np.hypot(xs, ys); ts.set_mask(np.hypot(xs[ts.triangles].mean(1), ys[ts.triangles].mean(1)) > rs.max() + 0.01)
    cmap = palette(); dossier = os.path.join(RACINE, "figures", "_torche_images"); os.makedirs(dossier, exist_ok=True)
    zz = np.linspace(M.B_[0], 3.4, 120); th = np.linspace(0, 2*np.pi, 200)
    images = []
    for i, j in enumerate(k):
        fig = plt.figure(figsize=(largeur/100, hauteur/100), dpi=100)
        a = fig.add_axes([0.035, 0.13, 0.42, 0.74]); b = fig.add_axes([0.52, 0.17, 0.40, 0.66])
        cp = (c["p"][j][zone] - p0)/cm2
        a.tricontourf(tm, cp, levels=NIVEAUX, cmap=cmap, extend="both")
        for sg in (1, -1):
            a.plot(sg*Rp(zz), zz, color=ENCRE, lw=1.0)
        a.plot([-Rp(zs), Rp(zs)], [zs, zs], color=ORANGE, lw=1.0, ls=(0, (4, 2)))
        a.text(Rp(zs) + 0.05, zs, "S1", color=ORANGE, fontsize=8, va="center")
        a.set_xlim(-1.45, 1.45); a.set_ylim(3.4, 0.55); a.set_aspect("equal"); a.axis("off")
        a.set_title("plan méridien (roue en haut)", fontsize=9, loc="center", color=ENCRE)
        cs = (s["p"][j] - p0)/cm2
        tc = b.tricontourf(ts, cs, levels=NIVEAUX, cmap=cmap, extend="both")
        b.plot(rs.max()*np.cos(th), rs.max()*np.sin(th), color=ENCRE, lw=1.0)
        b.set_aspect("equal"); b.axis("off"); b.set_xlim(-1.08, 1.08); b.set_ylim(-1.08, 1.08)
        b.set_title(f"section S1, z = {fr(zs, 2)} R, vue de dessus", fontsize=9, loc="center", color=ENCRE)
        cb = fig.colorbar(tc, ax=b, orientation="horizontal", fraction=0.05, pad=0.04, ticks=[-3, -2, -1, 0, 1])
        cb.ax.tick_params(labelsize=7.5); cb.outline.set_linewidth(0.4); cb.ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: fr(v, 0)))
        cb.set_label("pression, $C_p$", fontsize=8)
        fig.text(0.5, 0.955, "Torche de charge partielle dans le cône d'aspirateur, φ = 0,26 (calcul 3D SST-SAS)", ha="center", va="top", fontsize=10.5, color=ENCRE)
        fig.text(0.98, 0.03, f"t = {fr(t[j] - t[k[0]], 1)} tours de roue", ha="right", fontsize=8.5, color=ENCRE2)
        f = os.path.join(dossier, f"i{i:03d}.png"); fig.savefig(f, dpi=100, bbox_inches=None, pad_inches=0); plt.close(fig)
        images.append(f)
    encoder(images, os.path.join(RACINE, "figures", "torche_animation"))
    shutil.rmtree(dossier)


VUES = {"cote": dict(position=(1.30, -0.60, 0.33), cible=(0.0, 0.0, 0.33), haut=(0, 0, -1), zoom=1.25),
        "dessus": dict(position=(0.0, 0.0, -1.35), cible=(0.0, 0.0, 0.40), haut=(0, 1, 0), zoom=1.75)}


def encoder(images, base, ips=12.5, gif_l=640, couleurs=255):
    """Images PNG (même taille, dimensions paires) -> GIF (gif_l px de large), affiche WebP, WebM et MP4 si ffmpeg est là."""
    from PIL import Image
    I = [Image.open(f).convert("RGB") for f in images]; l, h = I[0].size
    I[0].save(base + ".webp", quality=88)                              # image fixe (affiche de la vidéo)
    g = [im.resize((gif_l, round(gif_l*h/l)), Image.LANCZOS).convert("P", palette=Image.ADAPTIVE, colors=couleurs) for im in I]
    g[0].save(base + ".gif", save_all=True, append_images=g[1:], duration=round(1000/ips), loop=0, optimize=True)
    ff = shutil.which("ffmpeg")
    if ff:
        liste = base + "_liste.txt"
        open(liste, "w").write("".join(f"file '{f}'\nduration {1/ips:.4f}\n" for f in images) + f"file '{images[-1]}'\n")
        commun = [ff, "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", liste, "-r", str(ips), "-pix_fmt", "yuv420p"]
        subprocess.run(commun + ["-c:v", "libvpx-vp9", "-b:v", "0", "-crf", "30", base + ".webm"], check=True)
        subprocess.run(commun + ["-c:v", "libx264", "-crf", "22", "-preset", "slow", "-movflags", "+faststart", base + ".mp4"], check=True)
        os.remove(liste)
    for e in (".gif", ".webp", ".webm", ".mp4"):
        if os.path.exists(base + e):
            print(base + e, f"{os.path.getsize(base + e)/1e6:.2f} Mo")


def assembler3d(panneaux, base, titre, n=None, tours_par_image=8*6/360, largeur=800, hauteur=506):
    """
    Vues 3D (images3d) réunies côte à côte, avec titre et temps, en boucle d'une période.
    panneaux : (dossier, vue, sous-titre) ; base : nom du fichier, écrit dans figures/ en GIF, WebP, WebM et MP4.
    """
    import tempfile
    import matplotlib.image as mpimg
    plt.rcParams["savefig.bbox"] = "standard"; img = lambda d, v, i: os.path.join(d, f"{v}_{i:03d}.png")
    nums = sorted(set.intersection(*[{int(f[-7:-4]) for f in os.listdir(d) if f.startswith(v + "_")} for d, v, _ in panneaux]))[:n]
    cadre = []
    for d, v, _ in panneaux:                                           # même recadrage pour toutes les images d'un panneau
        k = np.vstack([np.argwhere(mpimg.imread(img(d, v, i))[..., :3].min(-1) < 0.985) for i in nums[::4]])
        (y0, x0), (y1, x1) = k.min(0), k.max(0); cadre.append((max(0, y0 - 6), y1 + 6, max(0, x0 - 6), x1 + 6))
    with tempfile.TemporaryDirectory() as dossier:
        images = []
        for j, i in enumerate(nums):
            fig = plt.figure(figsize=(largeur/100, hauteur/100), dpi=100); l = 1/len(panneaux)
            for q, ((d, v, st), (y0, y1, x0, x1)) in enumerate(zip(panneaux, cadre)):
                a = fig.add_axes([q*l + 0.025, 0.06, l - 0.05, 0.80]); a.axis("off")
                a.imshow(mpimg.imread(img(d, v, i))[y0:y1, x0:x1], interpolation="lanczos"); a.set_title(st, fontsize=9.5, loc="center", color=ENCRE)
            fig.text(0.5, 0.965, titre, ha="center", va="top", fontsize=10, color=ENCRE)
            fig.text(0.98, 0.03, f"t = {fr(j*tours_par_image, 1)} tour{'s' if j*tours_par_image >= 2 else ''} de roue", ha="right", fontsize=8.5, color=ENCRE2)
            f = os.path.join(dossier, f"c{j:03d}.png"); fig.savefig(f, dpi=100, bbox_inches=None, pad_inches=0); plt.close(fig); images.append(f)
        encoder(images, os.path.join(RACINE, "figures", base))


def images3d(dossier, sortie, debut=0, fin=None, piso=None, taille=700):
    """
    Isosurface de basse pression, vue de côté et de dessus, pour chaque instant d'un cas qui ne contient que p
    (reconstruit depuis processor* avec reconstructPar -fields '(p)'). Écrit sortie/<vue>_<i>.png.
    """
    import pyvista as pv
    os.makedirs(sortie, exist_ok=True); f = os.path.join(dossier, "rendu.foam"); open(f, "a").close()
    r = pv.OpenFOAMReader(f); r.cell_to_point_creation = True; ts = [t for t in r.time_values if t > 0]
    for i, t in enumerate(ts):
        if i < debut or (fin is not None and i >= fin):
            continue
        r.set_active_time_value(t); m = r.read()["internalMesh"]; m = m.clip_box((-1, 1, -1, 1, 0.0, 3.0*R), invert=False)
        p = np.asarray(m.cell_data["p"]); zc = m.cell_centers().points[:, 2]
        if piso is None:
            piso = float(np.percentile(p[(zc > 0.65*R) & (zc < 2.6*R)], 3.5))
        iso = m.contour([piso], scalars="p")
        peau = m.extract_surface(algorithm="dataset_surface").compute_normals(cell_normals=True, point_normals=False)
        peau = peau.extract_cells(np.flatnonzero(np.abs(peau.cell_data["Normals"][:, 2]) < 0.97))
        aretes = peau.extract_feature_edges(boundary_edges=True, feature_angle=25)
        for vue, v in VUES.items():
            pl = pv.Plotter(off_screen=True, window_size=(taille, taille)); pl.set_background("white")
            pl.add_mesh(peau, color="#c9d6e3", opacity=0.14, smooth_shading=True)
            pl.add_mesh(iso, color=BLEU, smooth_shading=True, specular=0.25, ambient=0.25)
            pl.add_mesh(aretes, color="#8aa4c0", line_width=1.2)
            pl.camera_position = [v["position"], v["cible"], v["haut"]]; pl.camera.zoom(v["zoom"]); pl.enable_anti_aliasing("ssaa")
            pl.screenshot(os.path.join(sortie, f"{vue}_{i:03d}.png")); pl.close()
        print(f"image {i} t = {t/T.TN:.2f} tours, p_iso {piso:.3f}", flush=True)
    return piso


if __name__ == "__main__":
    if "--torche" in sys.argv:                                         # python3 animation.py --torche <images T_SAS> <nombre d'images>
        i = sys.argv.index("--torche"); d = sys.argv[i + 1]
        assembler3d([(d, "cote", "vue de côté (roue en haut)"), (d, "dessus", "vue de dessus, dans le sens de l'écoulement")], "torche_3d",
                    "Torche de charge partielle dans l'aspirateur, φ = 0,26 : cœur de basse pression (calcul 3D SST-SAS)", int(sys.argv[i + 2])); sys.exit()
    if "--jet" in sys.argv:                                            # python3 animation.py --jet <images T_SAS> <images T_J08> <nombre d'images>
        i = sys.argv.index("--jet"); d, e = sys.argv[i + 1:i + 3]
        assembler3d([(d, "cote", "sans jet"), (e, "cote", "jet axial, 8 % du débit")], "torche_jet",
                    "Cœur de basse pression sous la roue, φ = 0,26 (calcul 3D SST-SAS)", int(sys.argv[i + 3])); sys.exit()
    if "--3d" in sys.argv:                                             # python3 animation.py --3d <cas p seul> <sortie> <début> <fin> [p_iso]
        i = sys.argv.index("--3d"); d, s, i0, i1 = sys.argv[i + 1:i + 5]
        images3d(d, s, int(i0), int(i1), float(sys.argv[i + 5]) if len(sys.argv) > i + 5 else None); sys.exit()
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    animer(a[0] if a else "T_SAS", float(sys.argv[sys.argv.index("--tours") + 1]) if "--tours" in sys.argv else 6.4)
