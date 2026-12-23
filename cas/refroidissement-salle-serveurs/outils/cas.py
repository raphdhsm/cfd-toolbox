#!/usr/bin/env python3
"""
cas.py -- crée, lance et prolonge un calcul de la salle.

    python3 cas.py creer  <nom> '{"h": 0.075, "config": "porte"}'
    python3 cas.py lancer <nom> [--np 2]
    python3 cas.py prolonger <nom> <durée en s> [--np 2]

Chaque calcul est décrit par calculs/<nom>/parametres.json : tout ce qui n'y figure pas prend la
valeur de DEFAUT. Le modèle de cas est dans modele/, les conditions aux limites sont écrites ici.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import maillage as M                                    # noqa: E402
import salle as S                                       # noqa: E402

RACINE = os.path.dirname(ICI)
CALC, MODELE = os.path.join(RACINE, "calculs"), os.path.join(RACINE, "modele")
BASHRC = "/opt/openfoam13/etc/bashrc"

DEFAUT = dict(
    # géométrie ; retrait : vide entre l'arrière des serveurs et la porte de la baie (m)
    h=0.075, config="porte", arret=[], retrait=0.0,
    # fonctionnement : multiplicateurs des débits et des puissances mesurés ; soufflage mesuré ou imposé (°C)
    f_clim=1.0, f_baie=1.0, f_puissance=1.0, T_soufflage=None, chaud=True, mode="parHauteur",
    # turbulence : modèle, intensité et longueur de mélange aux entrées
    modele="kEpsilon", I_clim=0.05, L_clim=0.07, I_baie=0.10, L_baie=0.03, Prt=0.85,
    # numérique
    # pas de temps : 2 s par mètre de maille (Courant moyen voisin de 1) si dt est nul
    regime="instationnaire", dt=None, t_init=90.0, t_moy=150.0, nouter=1, ncorr=2, T0=22.0, init=None,
    # relaxation des équations : à 1, OpenFOAM renforce encore la diagonale des mailles où le nombre de Courant dépasse 1,
    # ce qui y ajoute une inertie fictive. Sans effet en régime établi ; 0 (aucune relaxation) pour les pannes.
    relaxation=1,
    # aspiration : "libre" (vitesse tangentielle libre) ou "imposee" (les trois composantes, pour comparaison)
    aspiration="libre",
    # panne : "ventilateurs" (climatiseurs arrêtés) ou "eau" (ils soufflent l'air repris) ; inertie des serveurs
    # d'une baie pleine (J/K) et efficacité d'échange ; t_ecrit : intervalle d'écriture des champs (s)
    # capacite_clim, efficacite_clim : idem pour la batterie d'eau d'un climatiseur
    panne=None, capacite=0.0, efficacite=0.64, capacite_clim=0.0, efficacite_clim=0.7, t_ecrit=None)


def complets(prm):
    p = {**DEFAUT, **prm}
    p["dt"] = p["dt"] or round(2*p["h"], 4)
    return p


def params(nom):
    return complets(json.load(open(os.path.join(CALC, nom, "parametres.json"))))


def shell(cmd, cwd, log=None):
    c = f"source {BASHRC} >/dev/null 2>&1; {cmd}"
    sortie = open(os.path.join(cwd, log), "w") if log else subprocess.DEVNULL
    return subprocess.run(["bash", "-c", c], cwd=cwd, stdout=sortie, stderr=subprocess.STDOUT).returncode


# ------------------------------------------------------------------ sondes
def sondes():
    """Points suivis pas à pas : vitesses mesurées (17), capteurs de température des baies (20), salle (6)."""
    P = []
    for l, zs in (("L1", (.5, 1., 1.5)), ("L2", (.5, 1., 1.5)), ("L3", (.5, 1., 1.5)),
                  ("L4", (.5, 1., 1.5, 2.)), ("L5", (.5, 1., 1.5, 2.))):
        P += [(f"{l}_{z:g}", *S.LIGNES[l], z) for z in zs]
    for b, (_, r) in sorted(S.RANG.items()):
        x = 0.5*sum(S.ouverture(b)[:2])
        av, ar = (S.YA[0] - 0.03, S.YA[1] + 0.03) if r == "A" else (S.YB[1] + 0.03, S.YB[0] - 0.03)
        P += [(f"T{b}_avant", x, av, 1.15), (f"T{b}_arriere", x, ar, 1.15)]
    for n, x, y in (("couloir", 3.6, 3.24), ("allee_A", 3.6, 1.2), ("allee_B", 3.6, 5.3)):
        P += [(f"{n}_bas", x, y, 0.8), (f"{n}_haut", x, y, 2.8)]
    return P


# ------------------------------------------------------------------ champs initiaux
def champ(objet, classe, dim, interne, bords):
    t = f"FoamFile {{ format binary; class {classe}; location \"0\"; object {objet}; }}\ndimensions {dim};\ninternalField "
    if isinstance(interne, str):
        b = (t + f"uniform {interne};\n").encode()
    else:
        typ = {1: "scalar", 3: "vector", 6: "symmTensor"}[interne.size//len(interne)]
        b = (t + f"nonuniform List<{typ}>\n{len(interne)}\n(").encode() + interne.astype("<f8").tobytes() + b");\n"
    b += b"boundaryField\n{\n"
    for nom, d in bords.items():
        b += f"    {nom} {{ ".encode() + " ".join(f"{k} {v};" for k, v in d.items()).encode() + b" }\n"
    return b + b"}\n"


def lire_interne(nom, champ_, ncell, d):
    """Champ final d'un autre calcul ; interpolé si son maillage n'est pas celui du dossier d."""
    import champs
    from scipy.spatial import cKDTree
    s = champs.Solution(nom, moyenne=False)
    if s.ncell == ncell:
        return champs.lire_champ(os.path.join(s.case, s.t, champ_), ncell)
    g = np.load(os.path.join(d, "constant", "grille.npz"))
    x, y, z = (0.5*(g[a][1:] + g[a][:-1]) for a in "xyz")
    i, j, k = np.nonzero(g["cid"] >= 0)
    P = np.stack([x[i], y[j], z[k]], 1)[np.argsort(g["cid"][i, j, k])]
    v = s.interpoler(champ_, P)
    vide = ~np.isfinite(v if v.ndim == 1 else v[:, 0])      # maille entourée de solides dans l'autre maillage : la plus proche
    if vide.any():
        i, j, k = np.nonzero(s.cid >= 0)
        q = cKDTree(np.stack([s.xc[i], s.yc[j], s.zc[k]], 1)).query(P[vide])[1]
        v[vide] = s[champ_][i[q], j[q], k[q]]
    return v


def serveurs_equilibre(d, p, b, m):
    """Température des serveurs de chaque rangée (de bas en haut) en régime permanent, d'après le calcul initial."""
    import champs
    g = np.load(os.path.join(d, "constant", "grille.npz"))
    c = g[f"c_R{b}_avant"] + np.array([0.0, (-0.5 if S.RANG[b][1] == "A" else 0.5)*p["h"], 0.0])     # maille d'air devant la face
    Tf = champs.Solution(p["init"], moyenne=False).interpoler("T", c)
    k = np.unique(np.round(c[:, 2], 4), return_inverse=True)[1]
    e = p["f_puissance"]*S.P_BAIE[b]/(m*S.CP*p["efficacite"])
    return [float(Tf[k == q].mean()) + e for q in np.unique(k)]


def ecrire_champs(d, p, patchs, ncell):
    arret = tuple(p["arret"])
    Tc = {c: (S.T_CLIM[c] if p["T_soufflage"] is None else p["T_soufflage"]) for c in S.T_CLIM}
    mc = {c: p["f_clim"]*float(S.rho(S.T_CLIM[c]))*S.V_CLIM[c]*S.AIRE_CLIM for c in S.V_CLIM if c not in arret}
    mb = S.debits_baies(p["f_baie"], p["chaud"])
    noms = [q["nom"] for q in patchs]
    parois = [q["nom"] for q in patchs if q["type"] == "wall"]
    aire = {q["nom"]: q["aire"] for q in patchs}
    om = "omega" if "omega" in p["modele"].lower() else "epsilon"
    rsm = p["modele"] in ("LRR", "SSG")
    U, T, P, PR, K, E, C, NUT, AL, R = ({} for _ in range(10))

    def turb(n, vit, I, L):
        k = 1.5*(I*max(vit, 0.05))**2
        K[n] = dict(type="fixedValue", value=f"uniform {k:.6g}")
        e = 0.09**0.75*k**1.5/L if om == "epsilon" else k**0.5/(0.09**0.25*L)
        E[n] = dict(type="fixedValue", value=f"uniform {e:.6g}")
        r = 2*k/3
        R[n] = dict(type="fixedValue", value=f"uniform ({r:.6g} 0 0 {r:.6g} 0 {r:.6g})")

    def debit(m):
        if p["panne"] == "ventilateurs":                # arrêt en 5 s des ventilateurs des climatiseurs
            return f"table ((0 {m:.6g}) (5 0) (1e6 0))"
        return f"{m:.6g}"

    def aspire(n, m):
        """Grille d'aspiration : débit normal uniforme, quantité de mouvement tangentielle emportée."""
        T[n] = K[n] = E[n] = C[n] = R[n] = dict(type="zeroGradient")
        U[n] = dict(type="aspiration", massFlowRate=m, value="uniform (0 0 0)")
        if p["aspiration"] == "imposee":
            U[n] = dict(type="flowRateInletVelocity", massFlowRate=f"-{m}", rhoInlet="1.17", value="uniform (0 0 0)")

    # rhoInlet : masse volumique utile au tout premier pas
    for c, m in mc.items():
        n = f"C{c}_soufflage"
        U[n] = dict(type="flowRateInletVelocity", massFlowRate=debit(m), rhoInlet=f"{float(S.rho(Tc[c])):.5f}",
                    value="uniform (0 0 0)")
        T[n] = dict(type="fixedValue", value=f"uniform {Tc[c] + 273.15:.3f}")
        if p["panne"] == "eau":                         # plus d'eau glacée : l'air repris est soufflé tel quel
            rep = "plenum" if "plenum" in noms else f"C{c}_reprise"
            T[n] = dict(type="temperatureBaie", avant=rep, puissance="0", mode="uniforme", value=f"uniform {Tc[c] + 273.15:.3f}")
            if p["capacite_clim"]:                      # la batterie, pleine d'eau immobile, se réchauffe peu à peu
                import champs
                Tr, ef = float(champs.bilan(p["init"])[rep + ":T"][-200:].mean()), p["efficacite_clim"]
                T[n] = {"type": T[n].pop("type"), "Ts": f"1({Tr + (Tc[c] + 273.15 - Tr)/ef:.4f})",
                        "capacite": p["capacite_clim"]*(len(mc) if rep == "plenum" else 1), "efficacite": ef, **T[n]}
        C[n] = dict(type="fixedValue", value="uniform 1")
        turb(n, m/float(S.rho(Tc[c]))/aire[n], p["I_clim"], p["L_clim"])
        if f"C{c}_reprise" in noms:
            aspire(f"C{c}_reprise", debit(m))
    if "plenum" in noms:
        aspire("plenum", debit(sum(mc.values())))
    # jour sous la porte de la salle : pression imposée, l'air repris y entre à 22 °C
    U["fuite"] = dict(type="pressureInletOutletVelocity", value="uniform (0 0 0)")
    PR["fuite"] = dict(type="prghPressure", p="uniform 0", value="uniform 0")
    T["fuite"] = dict(type="inletOutlet", inletValue="uniform 295.15", value="uniform 295.15")
    C["fuite"] = dict(type="inletOutlet", inletValue="uniform 0", value="uniform 0")
    K["fuite"] = E["fuite"] = R["fuite"] = dict(type="zeroGradient")
    for b, m in mb.items():
        av, ar = f"R{b}_avant", f"R{b}_arriere"
        Pb = p["f_puissance"]*S.P_BAIE[b]
        Tar = 20 + Pb/(m*S.CP)
        aspire(av, f"{m:.6g}")
        U[ar] = dict(type="flowRateInletVelocity", massFlowRate=f"{m:.6g}", rhoInlet=f"{float(S.rho(Tar)):.5f}",
                     value="uniform (0 0 0)")
        T[ar] = dict(type="temperatureBaie", avant=av, puissance=f"{Pb:.6g}", mode=p["mode"], Cp=S.CP,
                     capacite=f"{p['capacite']*S.P_BAIE[b]/5200:.6g}", efficacite=p["efficacite"],
                     value=f"uniform {Tar + 273.15:.3f}")
        if p["capacite"] and p["init"] and S.P_BAIE[b]:
            Ts = serveurs_equilibre(d, p, b, m)
            T[ar] = {"type": T[ar].pop("type"), "Ts": f"{len(Ts)}(" + " ".join(f"{v:.4f}" for v in Ts) + ")", **T[ar]}
        C[ar] = dict(type="fixedValue", value="uniform 0")
        turb(ar, m/float(S.rho(Tar))/aire[ar], p["I_baie"], p["L_baie"])
    for n in parois:
        U[n] = dict(type="noSlip")
        T[n] = C[n] = dict(type="zeroGradient")
        K[n] = dict(type="kqRWallFunction", value="uniform 0.005")
        E[n] = dict(type=om + "WallFunction", value="uniform 0.01")
        R[n] = dict(type="kqRWallFunction", value="uniform (0.003 0 0 0.003 0 0.003)")
        NUT[n] = dict(type="nutkWallFunction", value="uniform 0")
        AL[n] = dict(type="compressible::alphatWallFunction", Prt=p["Prt"], value="uniform 0")
    for n in noms:
        PR.setdefault(n, dict(type="fixedFluxPressure", value="uniform 0"))
        P[n] = dict(type="calculated", value="uniform 101325")
        NUT.setdefault(n, dict(type="calculated", value="uniform 0"))
        AL.setdefault(n, dict(type="calculated", value="uniform 0"))

    k0 = 0.005
    e0 = 0.09**0.75*k0**1.5/0.1 if om == "epsilon" else k0**0.5/(0.09**0.25*0.1)
    interne = dict(U="(0 0 0)", T=f"{p['T0'] + 273.15:.3f}", p="101325", p_rgh="0", k=f"{k0}", c="0.5", nut="1e-3",
                   alphat="1e-3", R=f"({2*k0/3:.5g} 0 0 {2*k0/3:.5g} 0 {2*k0/3:.5g})", **{om: f"{e0:.5g}"})
    liste = [("U", "volVectorField", "[0 1 -1 0 0 0 0]", U), ("T", "volScalarField", "[0 0 0 1 0 0 0]", T),
             ("p", "volScalarField", "[1 -1 -2 0 0 0 0]", P), ("p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", PR),
             ("k", "volScalarField", "[0 2 -2 0 0 0 0]", K), ("c", "volScalarField", "[0 0 0 0 0 0 0]", C),
             (om, "volScalarField", "[0 2 -3 0 0 0 0]" if om == "epsilon" else "[0 0 -1 0 0 0 0]", E),
             ("nut", "volScalarField", "[0 2 -1 0 0 0 0]", NUT), ("alphat", "volScalarField", "[1 -1 -1 0 0 0 0]", AL)]
    if rsm:
        liste.append(("R", "volSymmTensorField", "[0 2 -2 0 0 0 0]", R))
    if p["init"]:                                       # reprise des champs d'un calcul de même finesse
        for f in [l[0] for l in liste if l[0] not in ("nut", "alphat", "R")]:
            if f == "omega" and "omega" not in complets(params(p["init"]))["modele"].lower():
                interne[f] = lire_interne(p["init"], "epsilon", ncell, d)/(0.09*np.maximum(interne["k"], 1e-10))
                continue
            for g in ((f, "cMean") if f == "c" else (f,)):          # le traceur n'est écrit qu'en moyenne
                try:
                    interne[f] = lire_interne(p["init"], g, ncell, d)
                    break
                except (FileNotFoundError, AssertionError) as err:
                    if f in ("U", "T"):
                        raise err
        if rsm:                                         # tensions de Reynolds isotropes au départ, d'après k
            interne["R"] = np.outer(2*np.asarray(interne["k"])/3, [1, 0, 0, 1, 0, 1])
    os.makedirs(os.path.join(d, "0"), exist_ok=True)
    for f, cl, dim, bords in liste:
        with open(os.path.join(d, "0", f), "wb") as fh:
            fh.write(champ(f, cl, dim, interne[f], {n: bords[n] for n in noms}))


# ------------------------------------------------------------------ dossier de calcul
def ecrire_systeme(d, p, patchs, tfin, np_=1):
    stat = p["regime"] == "permanent"
    relax = dict(P=0.3, U=0.7, H=0.8, T=0.7, F=1) if stat else dict(P=1, **dict.fromkeys("UHTF", p["relaxation"]))
    t_ecrit = p["t_ecrit"] or (tfin if not stat else 500)
    noms = [q["nom"] for q in patchs if q["type"] == "patch"]
    rep = dict(MODELE=p["modele"], PRT=p["Prt"], INVPRT=round(1/p["Prt"], 5), TFIN=f"{tfin:g}",
               DT=1 if stat else p["dt"], ECRITURE="timeStep" if stat else "runTime", TECRIT=f"{t_ecrit:g}",
               PURGE=0 if p["t_ecrit"] else 1, DDT="steadyState" if stat else "Euler", BORNE="bounded " if stat else "",
               RELP=0.05 if stat else 0.02, RELPF=0.05 if stat else 0.005, NOUTER=p["nouter"], NCORR=1 if stat else p["ncorr"],
               CONSISTENT="no", RELAXP=relax["P"], RELAXU=relax["U"], RELAXH=relax["H"], RELAXT=relax["T"],
               RELAXF=relax["F"],
               NPROC=np_, PATCHS=" ".join(noms), TINIT=f"{p['t_init']:g}", NSONDE=1,
               SONDES="".join(f"        ({x:.3f} {y:.3f} {z:.3f})     // {n}\n" for n, x, y, z in sondes()))
    if not stat:                                        # ordre 2 en temps
        rep["DDT"] = "backward" if p.get("ddt") == "backward" else "Euler"
    for sous in ("constant", "system"):
        os.makedirs(os.path.join(d, sous), exist_ok=True)
        for f in os.listdir(os.path.join(MODELE, sous)):
            t = open(os.path.join(MODELE, sous, f)).read()
            t = re.sub(r"@([A-Z]+)@", lambda m: str(rep[m.group(1)]), t)
            with open(os.path.join(d, sous, f), "w") as fh:
                fh.write(t)


def creer(nom, prm):
    d = os.path.join(CALC, nom)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    inconnus = set(prm) - set(DEFAUT) - {"ddt"}
    if inconnus:
        raise SystemExit(f"paramètres inconnus : {inconnus}")
    p = complets(prm)
    m = M.maillage(p["h"], p["config"], tuple(p["arret"]), p["retrait"])
    M.ecrire(m, d)
    g = np.load(os.path.join(d, "constant", "grille.npz"))
    patchs = [{**q, "aire": float(g["a_" + q["nom"]].sum())} for q in m["patchs"]]
    ecrire_champs(d, p, patchs, m["ncell"])
    ecrire_systeme(d, p, patchs, p["t_init"] + p["t_moy"])
    prm = {**prm, "ncell": m["ncell"]}
    with open(os.path.join(d, "parametres.json"), "w") as fh:
        json.dump(prm, fh, indent=1, ensure_ascii=False)
    with open(os.path.join(d, "constant", "patchs.json"), "w") as fh:
        json.dump(dict(ncell=m["ncell"], patchs=patchs), fh, indent=1)
    print(f"{nom} : {m['ncell']} mailles")


def executer(nom, np_):
    d = os.path.join(CALC, nom)
    n = len([f for f in os.listdir(d) if f.startswith("log.foamRun")])
    log = "log.foamRun" + (f".{n}" if n else "")
    p = params(nom)
    patchs = json.load(open(os.path.join(d, "constant", "patchs.json")))["patchs"]
    tfin = float(re.search(r"endTime\s+([\d.e+]+);", open(os.path.join(d, "system", "controlDict")).read()).group(1))
    ecrire_systeme(d, p, patchs, tfin, np_)
    t0 = time.time()
    if np_ > 1:
        r = shell("decomposePar -force -latestTime" if n else "decomposePar -force", d, "log.decomposePar")
        r = r or shell(f"mpirun -np {np_} --bind-to none foamRun -parallel", d, log)
        r = r or shell("reconstructPar -latestTime" if not p["t_ecrit"] else "reconstructPar -newTimes", d, "log.reconstructPar")
        if not r:
            for q in os.listdir(d):
                if re.fullmatch(r"processor\w+", q):
                    shutil.rmtree(os.path.join(d, q))
    else:
        r = shell("foamRun", d, log)
    print(f"{nom} : {'terminé' if not r else 'ECHEC'} en {(time.time() - t0)/60:.1f} min")
    return r


def prolonger(nom, duree, np_):
    d = os.path.join(CALC, nom)
    f = os.path.join(d, "system", "controlDict")
    t = open(f).read()
    fin = float(re.search(r"endTime\s+([\d.e+]+);", t).group(1)) + duree
    with open(f, "w") as fh:
        fh.write(re.sub(r"endTime\s+[\d.e+]+;", f"endTime         {fin:g};", t))
    q = json.load(open(os.path.join(d, "parametres.json")))
    q["t_moy"] = fin - params(nom)["t_init"]
    json.dump(q, open(os.path.join(d, "parametres.json"), "w"), indent=1, ensure_ascii=False)
    return executer(nom, np_)


if __name__ == "__main__":
    a = sys.argv[1:]
    np_ = int(a[a.index("--np") + 1]) if "--np" in a else 1
    if a[0] == "creer":
        creer(a[1], json.loads(a[2]) if len(a) > 2 else {})
    elif a[0] == "lancer":
        sys.exit(executer(a[1], np_))
    elif a[0] == "prolonger":
        sys.exit(prolonger(a[1], float(a[2]), np_))
