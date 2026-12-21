#!/usr/bin/env python3
"""
iteration.py -- erreur d'itération des calculs 2D stationnaires : des copies sont prolongées avec un critère d'arrêt
très serré, puis comparées aux calculs d'origine.

    python3 iteration.py [--iterations 3000] <calcul> [<calcul> ...]

Les copies vont dans calculs/_iteration/ ; une copie déjà prolongée n'est que relue.
"""
import os
import re
import shutil
import subprocess
import sys

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import cas as K                                                       # noqa: E402
import exploitation as X                                              # noqa: E402
import foam as F                                                      # noqa: E402

COPIES = os.path.join(K.CALCULS, "_iteration")


def prolonger(nom, n):
    """Copie un calcul et le prolonge de n itérations."""
    d = os.path.join(COPIES, nom)
    if os.path.exists(os.path.join(d, "log.suite")) and "\nEnd" in open(os.path.join(d, "log.suite")).read()[-3000:]:
        return
    shutil.rmtree(d, ignore_errors=True); shutil.copytree(os.path.join(K.CALCULS, nom), d)
    fin = max(int(t) for t in os.listdir(d) if t.isdigit()) + n
    for k in ("endTime", "writeInterval"):
        K.poser(os.path.join(d, "system", "controlDict"), k, fin)
    f = os.path.join(d, "system", "fvSolution"); s = open(f).read()
    s, m = re.subn(r"residualControl\s*\{[^}]*\}", 'residualControl { p 1e-10; U 1e-10; "(k|epsilon|omega|R)" 1e-10; }', s, count=1)
    assert m == 1, f"{f} : residualControl introuvable"
    open(f, "w").write(s)
    subprocess.run(["bash", "-c", K.FOAM + f"cd '{d}' && nice -n 10 foamRun > log.suite 2>&1"], check=True)


def bilan(nom, base):
    origine, F.CALCULS = F.CALCULS, base
    try:
        d = (X.bilan_cone if F.params(nom)["type"] == "cone" else X.bilan_flindt)(nom)
    finally:
        F.CALCULS = origine
    if "cone" in d:
        return {"chi_p": d["cone"]["chi_p"], "chi_m": d["cone"]["chi_m"], "axe min.": d["axe_min"], "zone morte (R)": d["axe_L"]}
    return {"h1 (% gH)": 100*d["h1"], "buse (% gH)": 100*d["hjet"], "recirculation (R)": d["recirc"]}


if __name__ == "__main__":
    a = sys.argv[1:]; n = int(a.pop(a.index("--iterations") + 1)) if "--iterations" in a else 3000
    noms = [v for v in a if not v.startswith("--")]
    if not noms:
        sys.exit(__doc__)
    for nom in noms:
        prolonger(nom, n); u, v = bilan(nom, F.CALCULS), bilan(nom, COPIES)
        print(f"{nom:16s} +{n} it : " + ", ".join(f"{k} {u[k]:.4f} -> {v[k]:.4f}" for k in u), flush=True)
