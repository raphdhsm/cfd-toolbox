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
import signal
import subprocess
import sys
import time

ICI = os.path.dirname(os.path.abspath(__file__))
CALC = os.path.join(os.path.dirname(ICI), "calculs")
OCTETS_PAR_MAILLE = 2500
PETITS = 3


def log(msg):
    print(time.strftime("%H:%M:%S ") + msg, flush=True)


def termine(nom, params=None):
    """Calcul achevé et dépouillé (et avec ces paramètres, s'ils sont donnés)."""
    c = os.path.join(CALC, nom)
    try:
        p = json.load(open(os.path.join(c, "parametres.json")))
        if any(p.get(k) != v for k, v in (params or {}).items()):
            return False
        return bool(json.load(open(os.path.join(c, "resultats.json"))))
    except (OSError, ValueError):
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
                if v == os.path.join(ICI, "cas.py") and a[i + 1] == "lancer":
                    np_ = int(a[a.index("--np") + 1]) if "--np" in a else 1
                    noms[a[i + 2]] = np_
        except (OSError, ValueError):
            pass
    return n, noms


def reguler(maxi, noms=None):
    """
    Ne laisse actifs que les maxi plus anciens calculs du plan ; les autres sont suspendus, puis
    repris dès qu'une place se libère. La mémoire du poste sature : 8 calculs simultanés avancent, au
    total, moins vite que 4.
    """
    L = []
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            rep = os.readlink(f"/proc/{pid}/cwd") if open(f"/proc/{pid}/comm").read().strip() == "foamRun" else ""
            if rep.startswith(CALC + "/") and (noms is None or os.path.basename(rep) in noms):
                s = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()
                L.append((int(s[19]), int(pid), s[0]))
        except OSError:
            pass
    for i, (_, pid, etat) in enumerate(sorted(L)):
        try:
            if i < maxi and etat == "T":
                os.kill(pid, signal.SIGCONT)
            elif i >= maxi and etat != "T":
                os.kill(pid, signal.SIGSTOP)
        except ProcessLookupError:
            pass


def arreter_stables(noms):
    """Arrête proprement (écriture puis fin) les calculs dont les grandeurs utiles ne bougent plus."""
    import cas
    for nom in noms:
        c = os.path.join(CALC, nom)
        try:
            p = json.load(open(os.path.join(c, "parametres.json"))); h = cas.suivi(c); f = os.path.join(c, "system", "controlDict"); s = open(f).read()
            if not p.get("transitoire") and len(h) and h[-1, 0] >= p["nmin"] and "stopAt          endTime;" in s and cas.stable(h):
                cas.ecrire(f, s.replace("stopAt          endTime;", "stopAt          writeNow;"))
                log(f"stable : {nom} à l'itération {h[-1, 0]:.0f}")
            elif p.get("transitoire") and len(h) > 50 and h[-1, 0] >= 2.0 and "stopAt          endTime;" in s:
                # instationnaire devenu stationnaire : dp(D, D/2) constant à 2e-4 près d'une demi-unité de temps à l'autre, sans fluctuation
                t = h[:, 0]; q = h[:, 1] - h[:, 2]; a, b = q[t > t[-1] - 0.5], q[(t > t[-1] - 1.0) & (t <= t[-1] - 0.5)]
                if len(a) > 5 and len(b) > 5 and abs(a.mean()/b.mean() - 1) < 2e-4 and a.std()/a.mean() < 1e-3:
                    cas.ecrire(f, s.replace("stopAt          endTime;", "stopAt          writeNow;"))
                    log(f"stationnaire : {nom} à t = {t[-1]:.2f}")
        except (OSError, ValueError, KeyError, IndexError):
            pass


def memoire_libre():
    for l in open("/proc/meminfo"):
        if l.startswith("MemAvailable"):
            return int(l.split()[1])*1024


def main():
    fichier, t00 = sys.argv[1], time.time()
    vus, echecs, lances, plan, tour = set(), set(), {}, [], 0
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
        reguler(maxi, {j["nom"] for j in plan}); tour += 1
        if tour % 10 == 1:
            arreter_stables(sorted(set(enc) & {j["nom"] for j in plan}))
        recents = sum(enc.get(n, 1) for n, v in lances.items() if time.time() - v[1] < 20)
        libres = min(coeurs - total - recents, maxi - sum(enc.values()))
        lance = False
        demandes = {j["nom"]: j["params"] for j in plan}
        petit = lambda nom: nom.endswith("_g")  # les petits maillages tiennent dans le cache : en garder PETITS en route à côté des gros
        attente.sort(key=lambda j: petit(j["nom"]) != (sum(petit(n) for n in enc) < PETITS))
        for j in attente:
            dep = j["params"].get("init")
            if dep in echecs:
                echecs.add(j["nom"])
                log(f"abandon {j['nom']} (dépend de {dep}, en échec)")
                continue
            if lance or j.get("np", 1) > libres or (dep and (dep in enc or not termine(dep, demandes.get(dep)))):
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
    try:
        main()
    finally:
        reguler(10**6)                          # ne laisse aucun calcul suspendu
