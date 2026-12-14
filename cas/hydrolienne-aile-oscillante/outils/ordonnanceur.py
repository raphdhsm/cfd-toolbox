#!/usr/bin/env python3
"""
ordonnanceur.py -- crée et lance une liste de calculs en respectant un budget
de coeurs (remplissage glouton avec « backfilling »).
Le budget peut être modifié à chaud dans calculs/_budget.

    python3 ordonnanceur.py plan.json [--coeurs 16] [--global]

--global : le budget porte sur TOUTE la machine (processus foamRun en cours,
quel que soit l'ordonnanceur qui les a lancés), et non sur ce seul plan.

plan.json : liste de {"nom":..., "np":..., "args": "--fstar 0.14 ..."}.
Les calculs déjà terminés (log contenant 'End' et parametres.json identiques)
sont sautés. Journal : calculs/_ordonnanceur.log
"""
import json, os, shlex, subprocess, sys, time

ICI = os.path.dirname(os.path.abspath(__file__))
CALC = os.path.join(os.path.dirname(ICI), "calculs")
LOG = os.path.join(CALC, "_ordonnanceur.log")


def log(msg):
    line = time.strftime("%H:%M:%S ") + msg
    print(line, flush=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


def termine(nom):
    c = os.path.join(CALC, nom)
    for lf in ("log.foamRun2", "log.foamRun"):
        p = os.path.join(c, lf)
        if os.path.isfile(p):
            with open(p) as fh:
                tail = fh.read()[-2000:]
            return "\nEnd" in tail and "FOAM FATAL" not in tail
    return False


def foamrun_actifs():
    """Nombre de processus foamRun en cours sur la machine (rangs MPI compris)."""
    n = 0
    for pid in os.listdir("/proc"):
        if pid.isdigit():
            try:
                with open(f"/proc/{pid}/comm") as fh:
                    n += fh.read().strip() == "foamRun"
            except OSError:
                pass
    return n


def main():
    plan = json.load(open(sys.argv[1]))
    machine = "--global" in sys.argv
    coeurs = int(sys.argv[sys.argv.index("--coeurs") + 1]) if "--coeurs" in sys.argv else 16
    attente = [j for j in plan if not termine(j["nom"])]
    actifs = {}
    log(f"début : {len(attente)} calculs, budget {coeurs} coeurs")
    while attente or actifs:
        for nom, (proc, npj, t0) in list(actifs.items()):
            if proc.poll() is not None:
                del actifs[nom]
                ok = termine(nom)
                log(f"fin {nom} ({'OK' if ok else 'ECHEC code %s' % proc.returncode}) en {(time.time()-t0)/60:.1f} min")
        fb = os.path.join(CALC, "_budget_" + os.path.splitext(os.path.basename(sys.argv[1]))[0])
        if os.path.isfile(fb):
            try:
                coeurs = int(open(fb).read().strip())
            except ValueError:
                pass
        if machine:
            # lancés depuis moins d'une minute : foamRun peut ne pas être encore démarré
            recents = sum(v[1] for v in actifs.values() if time.time() - v[2] < 60)
            libres = coeurs - foamrun_actifs() - recents
        else:
            libres = coeurs - sum(v[1] for v in actifs.values())
        for j in list(attente):
            if j["np"] <= libres:
                subprocess.run([sys.executable, os.path.join(ICI, "cas.py"), "creer", j["nom"]]
                               + shlex.split(j["args"]), check=True, stdout=subprocess.DEVNULL)
                out = open(os.path.join(CALC, j["nom"] + ".out"), "w")
                proc = subprocess.Popen([sys.executable, os.path.join(ICI, "cas.py"), "lancer",
                                         j["nom"], "--np", str(j["np"])], stdout=out, stderr=out)
                actifs[j["nom"]] = (proc, j["np"], time.time())
                attente.remove(j)
                libres -= j["np"]
                log(f"lance {j['nom']} np={j['np']} {j['args']}")
        time.sleep(20)
    log("tous les calculs sont terminés")


if __name__ == "__main__":
    main()
