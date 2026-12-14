#!/usr/bin/env python3
"""
banc_cout.py -- coût par cycle de quatre réglages en temps, sur le maillage grossier.

Les temps CPU lus dans les journaux des calculs de production dépendent de la charge de la
machine au moment où ils ont tourné (jusqu'à 11 calculs simultanés). Ce banc les mesure à
nouveau, un par un, sur la machine au repos : chaque réglage part de l'état du calcul de
référence à 6T et calcule 0,1 cycle sur un cœur. Le coût par pas est tiré de la pente de
ExecutionTime, ce qui exclut l'initialisation.

    python3 banc_cout.py          -> donnees/banc_cout.json
"""
import json
import os
import re
import shutil
import subprocess
import sys

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(ICI)
CALC = os.path.join(RACINE, "calculs")
FOAM = "source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; "
sys.path.insert(0, ICI)
from cas import poser  # noqa: E402

# (nom, pas par cycle, boucles externes PIMPLE)
REGLAGES = [("B_n1333_o1", 1333, 1), ("B_n3000_o1", 3000, 1),
            ("B_n667_o3", 667, 3), ("B_n1333_o3", 1333, 3)]
FRACTION = 0.1


def mesurer(nom, n, nouter):
    case = os.path.join(CALC, nom)
    if os.path.isdir(case):
        shutil.rmtree(case)
    subprocess.run([sys.executable, os.path.join(ICI, "cas.py"), "creer", nom, "--scale", "1.5",
                    "--nsteps", str(n), "--ncycles", "7", "--nouter", str(nouter),
                    "--depuis", "V4_grossier_n1333", "--cycle", "6"], check=True,
                   stdout=subprocess.DEVNULL)
    p = json.load(open(os.path.join(case, "parametres.json")))
    T, dt = p["T"], p["dt"]
    npas = int(round(FRACTION*n))
    ctrl = os.path.join(case, "system", "controlDict")
    poser(ctrl, "endTime", f"{6*T + npas*dt:.15g}")
    poser(ctrl, "writeInterval", str(10*n))
    subprocess.run(["bash", "-c", FOAM + f"cd '{case}' && foamRun > log.banc 2>&1"], check=True)
    txt = open(os.path.join(case, "log.banc"), errors="ignore").read()
    ex = [float(x) for x in re.findall(r"ExecutionTime = ([0-9.eE+-]+) s", txt)]
    s_pas = (ex[-1] - ex[0])/(len(ex) - 1)
    shutil.rmtree(case)
    return dict(n=n, nouter=nouter, pas_mesures=len(ex), s_par_pas=s_pas, s_par_cycle=s_pas*n)


def main():
    res = {}
    for nom, n, no in REGLAGES:
        res[nom] = mesurer(nom, n, no)
        r = res[nom]
        print(f"{nom:12s} n={n:5d} boucles={no}  {r['s_par_pas']*1000:7.1f} ms/pas  {r['s_par_cycle']:7.1f} s/cycle")
    with open(os.path.join(RACINE, "donnees", "banc_cout.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
