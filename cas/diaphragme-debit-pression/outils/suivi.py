#!/usr/bin/env python3
"""suivi.py -- avancement de calculs : python3 suivi.py nom [nom...] ; historique de C (D-D/2) et de la perte."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cas as K

for nom in sys.argv[1:]:
    c = os.path.join(K.CALC, nom); p = json.load(open(os.path.join(c, "parametres.json"))); h = K.suivi(c)
    if len(h) < 2:
        print(nom, "pas encore de sonde"); continue
    b = p["beta"]; C = np.sqrt(1 - b**4)/(b**2*np.sqrt(2*np.maximum(h[:, 1] - h[:, 2], 1e-9))); Kt = 2*(h[:, 5] - h[:, 6])
    i = np.unique(np.r_[np.linspace(0.25, 1, 7)*(len(h) - 1)].astype(int))
    w = h[h[:, 0] > h[-1, 0] - 1000]; d = w[:, 1] - w[:, 2]
    print(f"{nom:14s} it {h[-1, 0]:.0f}  C: " + " ".join(f"{h[k, 0]:.0f}:{C[k]:.5f}" for k in i) + "  perte: " + " ".join(f"{Kt[k]:.3f}" for k in i[-4:])
          + f"  derive {np.ptp(d)/abs(d.mean()):.1e}" + ("  FINI" if os.path.exists(os.path.join(c, "resultats.json")) else ""))
