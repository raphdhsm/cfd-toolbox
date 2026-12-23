#!/usr/bin/env python3
"""
ordonnanceur.py -- crée et lance une liste de calculs sous un budget de coeurs et de mémoire
portant sur TOUTE la machine (les foamRun des autres études comptent aussi).

    python3 ordonnanceur.py plan.json

plan.json : liste de {"nom", "params", "np": 1}. Le plan est relu à chaque tour : on peut y
ajouter ou en retirer des calculs pendant l'exécution. Un calcul terminé avec les mêmes paramètres
est sauté ; un calcul déjà en cours est adopté. Un calcul initialisé par un autre ("init") attend
que celui-ci soit terminé. Le budget se change à chaud dans calculs/_budget (« coeurs max »).
"""
import json
import os
import subprocess
import sys
import time

ICI = os.path.dirname(os.path.abspath(__file__))
CALC = os.path.join(os.path.dirname(ICI), "calculs")
OCTETS_PAR_MAILLE = 1800


def log(msg):
    print(time.strftime("%H:%M:%S ") + msg, flush=True)


def termine(nom, params=None):
    """Calcul achevé proprement (et avec ces paramètres, s'ils sont donnés)."""
    c = os.path.join(CALC, nom)
    try:
        p = json.load(open(os.path.join(c, "parametres.json")))
        if any(p.get(k) != v for k, v in (params or {}).items()):
            return False
        logs = sorted((f for f in os.listdir(c) if f.startswith("log.foamRun")),
                      key=lambda f: int(f[11:] or 1))
        with open(os.path.join(c, logs[-1]), "rb") as f:            # la fin seulement : un journal fait plusieurs Mo
            f.seek(max(0, os.path.getsize(f.name) - 1500))
            fin = f.read().decode(errors="ignore")
        return "\nEnd" in fin and "FATAL" not in fin and not os.path.isdir(os.path.join(c, "processor0"))
    except (OSError, IndexError, ValueError):
        return False


def processus():
    """(nombre de foamRun sur la machine, noms des calculs de cette étude pilotés par cas.py)."""
    n, noms = 0, {}
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            if open(f"/proc/{pid}/comm").read().strip() == "foamRun":
                n += 1
            a = open(f"/proc/{pid}/cmdline").read().split("\0")
            for i, v in enumerate(a[:-2]):
                if v == os.path.join(ICI, "cas.py") and a[i + 1] in ("lancer", "prolonger"):
                    np_ = int(a[a.index("--np") + 1]) if "--np" in a else 1
                    noms[a[i + 2]] = np_
        except (OSError, ValueError):
            pass
    return n, noms


def memoire_libre():
    for l in open("/proc/meminfo"):
        if l.startswith("MemAvailable"):
            return int(l.split()[1])*1024


def main():
    fichier, t00 = sys.argv[1], time.time()
    vus, echecs, lances, plan = set(), set(), {}, []
    log(f"début : {fichier}")
    while True:
        try:
            plan = json.load(open(fichier))
        except ValueError:
            pass                                # plan en cours de réécriture
        total, enc = processus()
        for nom in list(lances):
            if nom not in enc and lances[nom][0].poll() is not None:
                _, t0 = lances.pop(nom)
                j = next((j for j in plan if j["nom"] == nom), None)
                if termine(nom, j["params"] if j else None):
                    log(f"fin {nom} en {(time.time() - t0)/60:.1f} min")
                else:
                    echecs.add(nom)
                    log(f"ECHEC {nom}")
        faits = {j["nom"] for j in plan if j["nom"] not in enc and termine(j["nom"], j["params"])}
        for nom in sorted(set(enc) & {j["nom"] for j in plan} - set(lances) - vus):
            log(f"adopte {nom} (déjà en cours)")
            vus.add(nom)
        for nom in sorted(vus & faits):
            vus.discard(nom)
            log(f"fin {nom} (adopté)")
        attente = [j for j in plan if j["nom"] not in faits | echecs | set(enc) | set(lances)]
        if not attente and not enc and not lances:
            break
        coeurs, maxi = (int(v) for v in open(os.path.join(CALC, "_budget")).read().split())
        recents = sum(enc.get(n, 1) for n, v in lances.items() if time.time() - v[1] < 20)
        libres = min(coeurs - total - recents, maxi - sum(enc.values()))
        lance = False
        for j in attente:
            dep = j["params"].get("init")
            if dep in echecs:
                echecs.add(j["nom"])
                log(f"abandon {j['nom']} (dépend de {dep}, en échec)")
                continue
            if lance or j.get("np", 1) > libres or (dep and (dep in enc or not termine(dep))):
                continue
            try:
                subprocess.run([sys.executable, os.path.join(ICI, "cas.py"), "creer", j["nom"], json.dumps(j["params"])],
                               check=True, stdout=subprocess.DEVNULL)
            except subprocess.CalledProcessError:
                echecs.add(j["nom"])
                log(f"ECHEC création {j['nom']}")
                continue
            nc = json.load(open(os.path.join(CALC, j["nom"], "parametres.json")))["ncell"]
            if nc*OCTETS_PAR_MAILLE > memoire_libre() - 1.2e9:
                continue                        # on réessaiera quand de la mémoire se libère
            out = open(os.path.join(CALC, j["nom"] + ".out"), "w")
            proc = subprocess.Popen([sys.executable, os.path.join(ICI, "cas.py"), "lancer", j["nom"],
                                     "--np", str(j.get("np", 1))], stdout=out, stderr=out)
            lances[j["nom"]] = (proc, time.time())
            log(f"lance {j['nom']} np={j.get('np', 1)} ({nc} mailles)")
            lance = True                        # un lancement par tour : les compteurs se mettent à jour
        time.sleep(3 if lance else 6)
    log(f"terminé en {(time.time() - t00)/60:.1f} min ; échecs : {sorted(echecs) or 'aucun'}")
    sys.exit(bool(echecs))


if __name__ == "__main__":
    main()
