#!/usr/bin/env python3
"""
reference2d.py -- profil NACA 0013 a bord de fuite pointu sur le maillage structure en C du cas naca0012 de ce depot.

    python3 outils/validation/reference2d.py <cas/naca0012> <copie de cas_base>

Adapte la copie : maillage, Reynolds, turbulence amont du foil (0,5 %, nut/nu = 3) et loi de paroi de Spalding a y+ = 35.
"""
import os
import re
import subprocess
import sys

RE, Y_PLUS = 8.0 * 0.120 / 1.1e-6, 35                             # le mat a 8 m/s
FORCES = """    forces
    {
        type            forces;
        libs            ("libforces.so");
        writeControl    timeStep;
        writeInterval   20;
        patches         (airfoil);
        rho             rhoInf;
        rhoInf          1;
        CofR            (0.25 0 0);
    }
"""


def changer(f, *regles):
    s = open(f).read()
    for motif, texte in regles:
        s, n = re.subn(motif, texte, s)
        if not n:
            sys.exit("%s : « %s » introuvable" % (f, motif))
    open(f, "w").write(s)


def main(source, cas):
    subprocess.run([sys.executable, source + "/naca_cmesh.py", "--naca", "0013", "--re", "%g" % RE, "--yplus", str(Y_PLUS), "--farfield", "12",
                    "--wake-length", "25", "--no-tmr", "--out", "."], cwd=cas, check=True, stdout=open(cas + "/log.maillage", "w"), stderr=subprocess.STDOUT)
    k, nu = 1.5 * 0.005 ** 2, 1 / RE
    changer(cas + "/0/U", (r"Uinf\s+\(.*?\);", "Uinf (1 0 0);"))
    changer(cas + "/0/k", (r"kInf\s+[\d.e+-]+;.*", "kInf %g;" % k), (r"(?s)airfoil\s*\{.*?\}", "airfoil\n    {\n        type            kqRWallFunction;\n        value           uniform %g;\n    }" % k))
    changer(cas + "/0/omega", (r"omegaInf\s+[\d.e+-]+;.*", "omegaInf %g;" % (k / (3 * nu))))
    changer(cas + "/0/nut", (r"nut\w+WallFunction", "nutUSpaldingWallFunction"))
    changer(cas + "/constant/physicalProperties", (r"\] [\d.e+-]+;", "] %.8g;" % nu))
    changer(cas + "/system/controlDict", (r"dragDir\s+\(.*?\);", "dragDir (1 0 0);"), (r"liftDir\s+\(.*?\);", "liftDir (0 1 0);"), (r"endTime\s+\d+", "endTime 1500"),
            (r".*#includeFunc.*\n", ""), (r"functions\s*\{", "functions\n{\n" + FORCES))
    os.remove(cas + "/constant/fvModels")                          # maintenait la turbulence amont du cas TMR
    f = cas + "/system/fvSolution"
    s = open(f).read()
    open(f, "w").write(s[:s.rindex("relaxationFactors")] + 'relaxationFactors\n{\n    fields { p 0.4; }\n    equations { U 0.7; "(k|omega)" 0.5; }\n}\n')


if __name__ == "__main__":
    main(*[a.rstrip("/") for a in sys.argv[1:3]])
