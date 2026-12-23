#!/usr/bin/env python3
"""bilan.py -- tableau des calculs terminés : python3 bilan.py [motif ...] (motifs façon shell)."""
import fnmatch
import json
import os
import sys

CALC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calculs")
motifs = sys.argv[1:] or ["*"]
print("%-22s %7s %9s %9s %9s %8s %8s %6s %5s %7s %8s" % ("calcul", "mailles", "C_D-D/2", "C_bride", "C_coin", "K", "Cc", "xrec", "it", "conv", "cycle dp"))
for nom in sorted(os.listdir(CALC)):
    f = os.path.join(CALC, nom, "resultats.json")
    if not os.path.exists(f) or not any(fnmatch.fnmatch(nom, m) for m in motifs):
        continue
    r = json.load(open(f)); p = json.load(open(os.path.join(CALC, nom, "parametres.json")))
    if "C_DD2" in r:
        print("%-22s %7d %9.5f %9.5f %9.5f %8.3f %8.4f %6.2f %5d %7s %8.1e" % (nom, p["ncell"], r["C_DD2"], r["C_bride"], r["C_coin"], r["K"],
              r.get("Cc") or 0, r.get("x_recol") or 0, r["iterations"], r["converge"], r.get("cycle_dp") or 0))
    else:
        print("%-22s %7d Ceps %.5f %.5f %.5f dp/p1 %.4f Re %.4g Ma %.2f it %d %s" % (nom, p["ncell"], r["Ceps_DD2"], r["Ceps_bride"], r["Ceps_coin"], r["dpp1_DD2"], r["Re"], r["Mach_max"], r["iterations"], r["converge"]))
