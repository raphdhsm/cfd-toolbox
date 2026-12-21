#!/usr/bin/env python3
"""
analyse.py -- dépouillement complet : scores de validation, convergence en maillage, classes de
confort, protections, orientation, sensibilités. Écrit donnees/synthese.json et les tableaux LaTeX
(rapport_latex/tableaux) ; figures.py trace ensuite les figures.

    python3 analyse.py [étape ...]      toutes les étapes, ou celles nommées seulement (les autres
                                        résultats sont relus dans donnees/synthese.json)
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import convergence as cv
import fig_cas
import fig_confort
import fig_valid
import validation as va
from climat import CLASSES, Climat, classe
from confort import BATI, Carte, climat, decision
from mesures import ANGLES, CONFIGS, UREF, calcul, mesures, stats
from suivi import convergence, residus
from style import RACINE, fr

MOD = "RNG"                             # modèle de turbulence retenu (section 5.1 du rapport)
MOD2 = "KE"                             # second modèle : sensibilité des conclusions
N = 12                                  # maillage de production
SUF = f"N{N}_{MOD}"
PROTECTIONS = ("tour30", "auvent", "socle", "ecrans")
TAB = os.path.join(RACINE, "rapport_latex", "tableaux")
SYN = {}


def propre(o):
    """Objet convertible en json (sans tableaux numpy volumineux)."""
    if isinstance(o, dict):
        return {str(k): propre(v) for k, v in o.items() if not (isinstance(v, np.ndarray) and v.size > 40)}
    if isinstance(o, (list, tuple)):
        return [propre(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer, np.bool_)):
        return o.item()
    return o


def complet(config, suf):
    return all(va.existe(va.nom(config, a, suf)) for a in ANGLES)


def tableau(nom, lignes):
    os.makedirs(TAB, exist_ok=True)
    with open(os.path.join(TAB, nom + ".tex"), "w") as fh:
        fh.write("% écrit par outils/analyse.py\n" + "\n".join(lignes) + "\n")


def modeles():
    """Comparaison des modèles de turbulence sur la tour (360 mesures) et sur la tour isolée."""
    M, pts = mesures()
    O = np.concatenate([M[("tour", a)] for a in ANGLES])
    r = {}
    for n in (8, 12):
        for m in va.MODELES:
            if complet("tour", f"N{n}_{m}"):
                r[f"N{n}_{m}"] = {mode: stats(np.concatenate([va.rapport("tour", a, f"N{n}_{m}", pts, mode) for a in ANGLES]), O)
                                  for mode in va.MODES}
    SYN["modeles"] = r
    SYN["casA"] = {str(n): va.casA(n) for n in (12, 18, 27)}
    lig = []
    for m, t in va.MODELES.items():
        s = r.get(f"N{N}_{m}")
        if not s:
            continue
        s = s["scalaire"]
        a = SYN["casA"]["18"].get(m, {})
        xr = a.get("XR")
        noms = {"KE": r"$k$--$\varepsilon$ standard", "RNG": r"$k$--$\varepsilon$ RNG", "RLZ": r"$k$--$\varepsilon$ réalisable", "SST": r"$k$--$\omega$ SST"}
        lig.append(" & ".join([noms[m], fr(s["biais"], 3, True).replace("−", "$-$"),
                               fr(s["rmse"], 3), fr(100*s["q"], 0), fr(s["r"], 2),
                               fr(a["XF"], 2) if a.get("XF") else "--",
                               "--" if xr is None else "$>1$" if isinstance(xr, str) else fr(xr, 2)]) + r" \\")
    tableau("modeles", lig)


def validation():
    M, _ = mesures()
    res, eff, P = va.bilan(SUF, verbeux=True)
    SYN["validation"] = res
    SYN["effets"] = eff
    for mode in va.MODES:
        SYN.setdefault("definition_vitesse", {})[mode] = va.bilan(SUF, mode, verbeux=False)[0]["total"]
    # erreur relative selon le niveau de vitesse mesuré (zones abritées, intermédiaires, accélérées)
    O = np.concatenate([M[k] for k in P])
    C = np.concatenate([P[k] for k in P])
    SYN["par_niveau"] = {}
    for t, a, b in (("R<0,5", 0, .5), ("0,5-1", .5, 1), ("R>=1", 1, 9)):
        m = (O >= a) & (O < b)
        SYN["par_niveau"][t] = dict(n=int(m.sum()), mesure=float(O[m].mean()), calcul=float(C[m].mean()),
                                    relatif=float((C[m].mean() - O[m].mean())/O[m].mean()),
                                    rmse=float(np.sqrt(np.mean((C[m] - O[m])**2))))
    lig = []
    noms = {"vide": "Parcelle libre", "immeuble": "Immeuble 20 m", "tour": "Tour 40 m"}
    for c in CONFIGS:
        for a in ANGLES:
            s = res.get(f"{c}_{a:g}")
            if s:
                lig.append(" & ".join([noms[c] if a == 0 else "", f"{a:g}°".replace(".", ","), fr(M[(c, a)].mean(), 2), fr(P[(c, a)].mean(), 2),
                                       fr(s["FB"], 2, True).replace("−", "$-$").replace("+", "$+$"), fr(s["NMSE"], 2), fr(s["FAC2"], 2),
                                       fr(100*s["q"], 0), fr(s["r"], 2)]) + r" \\" + (r"\addlinespace" if a == 45 else ""))
    s = res["total"]
    lig += [r"\midrule", " & ".join(["Ensemble", "", fr(O.mean(), 2), fr(C.mean(), 2), fr(s["FB"], 2, True).replace("−", "$-$").replace("+", "$+$"),
                                     fr(s["NMSE"], 2), fr(s["FAC2"], 2), fr(100*s["q"], 0), fr(s["r"], 2)]) + r" \\"]
    tableau("validation", lig)
    return eff


def decisions():
    SYN["decision"] = {c: decision(c, SUF) for c in CONFIGS if complet(c, SUF)}
    for c, d in SYN["decision"].items():
        print(f"{c:9s} classe exacte {100*d['exact']:.1f} %, à une près {100*d['une']:.1f} %, sous-estimée {100*d['sous']:.1f} %, "
              f"surestimée {100*d['sur']:.1f} % ; P moyen mesuré {d['Pm'].mean():.2f} % calculé {d['Pc'].mean():.2f} %")
        print(d["confusion"])


def protections():
    r = {}
    for c in ("vide", "immeuble", "tour") + PROTECTIONS:
        if complet(c, SUF):
            K = Carte(c, SUF)
            r[c] = {z: K.bilan(z) for z in ("libre", "commune", "pied") if getattr(K, z).any()}
            r[c]["orientation"] = {f"{o:g}": K.bilan("commune", orientation=o) for o in (0, 22.5, 45, 67.5)}
            r[c]["annees"] = {str(y): K.bilan("commune", annees=(y,))["moyen"] for y in range(2010, 2025)} if c == "tour" else None
            b = r[c]["commune"]
            print(f"{c:9s} zone commune : P moyen {b['moyen']:5.2f} % max {b['max']:5.2f} %  " + " ".join(f"{k}:{100*v:4.1f}" for k, v in zip(CLASSES, b["part"])))
    SYN["confort"] = r


INCIDENCES = {"0": (0, 4, 8, 12), "22.5": tuple(range(1, 16, 2)), "45": (2, 6, 10, 14)}   # secteurs, îlot aligné


def incidences():
    """Part de chaque incidence du vent (de face, à 22,5°, sur l'angle) et des secteurs de sud-ouest dans le temps
    moyen de dépassement de la zone commune ; point le plus exposé."""
    C, r = climat(), {}
    r["frequence"] = {i: float(100*C.p[list(l)].sum()) for i, l in INCIDENCES.items()}
    Pt = None
    for c in ("vide", "immeuble", "tour") + PROTECTIONS:
        if not complet(c, SUF):
            continue
        K = Carte(c, SUF)
        S = C.par_secteur(K.R[:, K.commune])
        P, S = S.sum(0), S.mean(1)
        r[c] = {i: float(S[list(l)].sum()) for i, l in INCIDENCES.items()}
        r[c]["sud-ouest"] = float(S[[1, 2, 3]].sum())
        for z in ("commune", "libre"):
            m = getattr(K, z)
            i = int(np.argmax(np.where(m, K.P(), -1)))
            r[c]["max_" + z] = dict(P=float(K.P()[i]), x=float(K.q[i, 0]/0.2), y=float(K.q[i, 1]/0.2))
        if c == "tour":
            Pt = P
        elif Pt is not None:
            d = classe(P) - classe(Pt)
            r[c]["mieux"], r[c]["pire"] = float(np.mean(d < 0)), float(np.mean(d > 0))
            r[c]["baisse_1pt"], r[c]["hausse_1pt"] = float(np.mean(P - Pt < -1)), float(np.mean(P - Pt > 1))
        print(f"{c:9s} " + "  ".join(f"{i}° {r[c][i]:.2f}" for i in INCIDENCES) + f"  sud-ouest {r[c]['sud-ouest']:.2f}  max "
              + f"{r[c]['max_libre']}" + (f"  mieux {100*r[c]['mieux']:.0f} % pire {100*r[c]['pire']:.0f} %" if "mieux" in r[c] else ""))
    SYN["incidences"] = r


def mecanisme():
    """Courant descendant à 10 m du sol (moyenne de min(W, 0) dans la rue au vent à 0°, autour de la tour pour
    les trois incidences) et part de l'excès de vitesse dû à la tour que chaque variante retire au sol."""
    from champs import Solution
    D, r = 0.2, {}
    for c in ("immeuble", "tour") + PROTECTIONS:
        if not complet(c, SUF):
            continue
        r[c] = {}
        for a in ANGLES:
            s = Solution(va.nom(c, a, SUF))
            k = int(np.argmin(np.abs(s.zc - 0.5*D)))
            w = s["U"][:, :, k, 2]/UREF
            z = w[np.abs(s.xc) < 1.5*D][:, np.abs(s.yc) < 1.5*D]
            r[c][f"{a:g}"] = dict(W_moyen=float(np.nanmean(np.minimum(z, 0))), W_min=float(np.nanmin(z)))
            if a == 0:
                z = w[(s.xc > -1.5*D) & (s.xc < -0.5*D)][:, np.abs(s.yc) < 0.5*D]
                r[c]["0"]["W_rue"] = float(np.nanmean(np.minimum(z, 0)))
            if c not in ("immeuble", "tour"):
                e = fig_confort.exces(SUF, c, a)
                r[c][f"{a:g}"].update(exces_retire=e["retire"], exces_surface=e["surface"], exces_x=e["x"], exces_y=e["y"])
        print(f"{c:9s} W moyen dans la rue au vent {r[c]['0']['W_rue']:+.3f}   " + "  ".join(
            f"{a}° W {v['W_moyen']:+.3f} (min {v['W_min']:+.2f})" + (f" excès retiré {100*v['exces_retire']:.0f} %" if "exces_retire" in v else "")
            for a, v in r[c].items()))
    SYN["mecanisme"] = r


def variantes_tour():
    """Scores de validation de la tour (360 mesures, 120 classes) selon le maillage, le sol et le modèle."""
    M, pts = mesures()
    O = np.concatenate([M[("tour", a)] for a in ANGLES])
    r = {}
    for suf in (f"N8_{MOD}", SUF, f"N16_{MOD}", f"{SUF}_lisse", f"N{N}_{MOD2}"):
        if complet("tour", suf):
            s = stats(np.concatenate([va.rapport("tour", a, suf, pts, "scalaire") for a in ANGLES]), O)
            d = decision("tour", suf)
            r[suf] = dict(biais=s["biais"], rmse=s["rmse"], q=s["q"], r=s["r"], exact=d["exact"], une=d["une"], sous=d["sous"], P=float(d["Pc"].mean()))
            print(f"{suf:14s} " + "  ".join(f"{k} {v:.3f}" for k, v in r[suf].items()))
    r["P_mesure"] = float(d["Pm"].mean())
    SYN["variantes_tour"] = r


def tab_protections():
    """Tableau des protections : confort de la zone commune et du pied, effet sur la vitesse par incidence."""
    noms = {"immeuble": "Immeuble 20~m", "tour": "Tour 40~m", "tour30": "Tour 30~m", "auvent": "Auvent", "socle": "Socle",
            "ecrans": "Écrans"}
    sg = lambda v: fr(100*v, 0, True).replace("−", "$-$").replace("+", "$+$")
    lig = []
    for c, t in noms.items():
        b, v = SYN["confort"][c], SYN["vitesses"][c]
        p = b["commune"]["part"]
        rel = v.get("relatif", {}).get("moyenne")
        lig.append(" & ".join([t, fr(b["commune"]["moyen"], 2), fr(100*(p[0] + p[1]), 0), fr(100*p[3], 1),
                               fr(b["pied"]["moyen"], 2) if "pied" in b else "--"]
                              + ([sg(rel[a]) for a in ("0", "22.5", "45")] if rel else ["--"]*3)) + r" \\")
    tableau("protections", lig)


def vitesses():
    """Effet des protections sur la vitesse elle-même, direction par direction : moyenne et maximum du rapport
    de vitesse dans la zone commune, et vitesse descendante maximale devant la façade au vent (0°)."""
    from champs import Solution
    from confort import D, Z, points_zone, hors_bati
    r = {}
    for c in ("vide", "immeuble", "tour") + PROTECTIONS:
        if not complet(c, SUF):
            continue
        r[c] = {}
        for a in ANGLES:
            s = Solution(va.nom(c, a, SUF))
            q = points_zone(N)
            q = q[hors_bati(q, 0.75)]
            R = calcul(s, np.column_stack([q, np.full(len(q), Z)]))
            r[c][f"{a:g}"] = dict(moyenne=float(R.mean()), max=float(R.max()), q95=float(np.quantile(R, 0.95)))
            if a == 0:
                m = (s.xc > -0.75*D) & (s.xc < -0.5*D)
                w = np.where(np.isnan(s["U"][m][..., 2]), 0, s["U"][m][..., 2])[:, np.abs(s.yc) < 0.5*D]
                r[c]["0"]["W_min"] = float(w.min()/UREF)
        for k in ("moyenne", "max", "q95"):
            r[c][k] = float(np.mean([r[c][f"{a:g}"][k] for a in ANGLES]))
    for c in r:
        if c != "tour" and "tour" in r:
            r[c]["relatif"] = {k: {b: r[c][b][k]/r["tour"][b][k] - 1 for b in ("0", "22.5", "45")} for k in ("moyenne", "max", "q95")}
            r[c]["relatif"]["ensemble"] = r[c]["moyenne"]/r["tour"]["moyenne"] - 1
            print(f"{c:9s} R moyen " + " ".join(f"{b}° {r[c][b]['moyenne']:.3f} ({100*r[c]['relatif']['moyenne'][b]:+.0f} %)" for b in ("0", "22.5", "45"))
                  + "   R max " + " ".join(f"{r[c][b]['max']:.2f} ({100*r[c]['relatif']['max'][b]:+.0f} %)" for b in ("0", "22.5", "45"))
                  + f"   W min {r[c]['0']['W_min']:.2f}")
        else:
            print(f"{c:9s} R moyen " + " ".join(f"{b}° {r[c][b]['moyenne']:.3f}" for b in ("0", "22.5", "45")) + "   R max "
                  + " ".join(f"{r[c][b]['max']:.2f}" for b in ("0", "22.5", "45")) + f"   W min {r[c]['0']['W_min']:.2f}")
    SYN["vitesses"] = r


def robustesse():
    """Effet de chaque variante par rapport à la tour : dépassement moyen aux points de mesure communs à
    toutes les variantes (96 sur 120 : les 24 autres sont au bord du socle) et sur la zone commune,
    pour le modèle retenu, le second modèle et le maillage grossier ; mesuré quand il existe."""
    from confort import Z, D, hors_bati
    from climat import seize_directions
    from champs import Solution
    M, pts = mesures()
    C = climat()
    com = hors_bati(pts, 0.75)
    Pm = {c: decision(c, SUF)["Pm"][com] for c in ("vide", "immeuble", "tour")}
    r = {}
    for suf in (SUF, f"N8_{MOD}", f"N8_{MOD2}"):
        if not complet("tour", suf):
            continue
        P = {}
        for c in ("vide", "immeuble", "tour") + PROTECTIONS:
            if complet(c, suf):
                s = {a: Solution(va.nom(c, a, suf)) for a in ANGLES}
                R = seize_directions(lambda a, q: calcul(s[a], np.column_stack([q, np.full(len(q), Z)])), pts[:, :2])
                P[c] = C.depassement(R)[com]
                K = Carte(c, suf)
                b = K.bilan("commune")
                r.setdefault(c, {})[suf] = dict(Pcom=float(P[c].mean()), commune=b["moyen"], CD=b["part"][2] + b["part"][3] + b["part"][4],
                                                D=b["part"][3] + b["part"][4], max=b["max"])
        for c in r:
            if suf in r[c]:
                r[c][suf]["dPcom"] = r[c][suf]["Pcom"] - r["tour"][suf]["Pcom"]
                r[c][suf]["dcommune"] = r[c][suf]["commune"] - r["tour"][suf]["commune"]
                r[c][suf]["dCD"] = r[c][suf]["CD"] - r["tour"][suf]["CD"]
    for c in ("vide", "immeuble"):
        if c in r:
            r[c]["mesure"] = dict(Pcom=float(Pm[c].mean()), dPcom=float(Pm[c].mean() - Pm["tour"].mean()))
    r["tour"]["mesure"] = dict(Pcom=float(Pm["tour"].mean()), dPcom=0.0)
    r["points"] = int(com.sum())
    SYN["robustesse"] = r
    for c, v in r.items():
        if c == "points":
            print(f"points communs : {v}")
            continue
        print(f"{c:9s} " + "  ".join(f"{s}: ΔPcom {d.get('dPcom', 0):+5.2f} Δcommune {d.get('dcommune', 0):+5.2f} ΔCD {100*d.get('dCD', 0):+5.1f}"
                                       if s != "mesure" else f"mesuré ΔPcom {d['dPcom']:+5.2f}" for s, d in v.items()))


def sensibilites():
    """Tour, zone commune : dépassement moyen et part des classes C à E selon chaque hypothèse."""
    K = Carte("tour", SUF)
    ref = K.bilan("commune")
    v = [("Référence", ref)]
    for suf, t in ((f"N{N}_{MOD2}", r"$k$--$\varepsilon$ standard"), (f"N8_{MOD}", "maillage $N = 8$"),
                   (f"N16_{MOD}", "maillage $N = 16$"), (f"N{N}_{MOD}_lisse", "sol lisse dans l'îlot")):
        if complet("tour", suf):
            v.append((t, Carte("tour", suf).bilan("commune")))
    for z in (0.01, 0.10):
        v.append((f"station, $z_s = {fr(z, 2)}$~m", K.bilan("commune", z0_station=z)))
    for o in (22.5, 45):
        v.append((f"îlot tourné de {o:g}°".replace(".", ","), K.bilan("commune", orientation=o)))
    an = {y: K.bilan("commune", annees=(y,)) for y in range(2010, 2025)}
    ymin, ymax = min(an, key=lambda y: an[y]["moyen"]), max(an, key=lambda y: an[y]["moyen"])
    v += [(f"{ymin} (la plus calme)", an[ymin]), (f"{ymax} (la plus ventée)", an[ymax])]
    lig = []
    for t, b in v:
        cd = 100*sum(b["part"][2:])
        lig.append(" & ".join([t, fr(b["moyen"], 2), fr(b["max"], 1), fr(cd, 0), fr(100*sum(b["part"][3:]), 1)]) + r" \\")
    tableau("sensibilites", lig)
    SYN["sensibilites"] = {t: dict(moyen=b["moyen"], max=b["max"], CDE=sum(b["part"][2:]), DE=sum(b["part"][3:])) for t, b in v}
    SYN["interannuel"] = dict(moyen=float(np.mean([b["moyen"] for b in an.values()])), ecart_type=float(np.std([b["moyen"] for b in an.values()], ddof=1)))
    for t, b in v:
        print(f"{t:45s} P {b['moyen']:5.2f} %  max {b['max']:5.2f} %  C-E {100*sum(b['part'][2:]):4.1f} %  D-E {100*sum(b['part'][3:]):4.1f} %")


def verification():
    SYN["convergence"] = {c: cv.etude(c, MOD) for c in ("tour",) if complet(c, SUF)}
    # tableau : rapport de vitesse moyen aux 120 points par niveau, GCI du maillage de production
    lig = []
    for k, d in SYN["convergence"].get("tour", {}).items():
        if k == "ensemble":
            continue
        cel = [f"{float(k):g}°".replace(".", ",")] + [fr(d["moyenne"][n], 3) if n in d["moyenne"] else "--" for n in cv.NIVEAUX]
        cel += [fr(d["p"], 1) if "p" in d else "--", (fr(100*d["gci_prod"], 1) if "gci_prod" in d else "--"),
                fr(d["rms_au_fin"].get(12, np.nan), 3) if d["rms_au_fin"] else "--"]
        lig.append(" & ".join(cel) + r" \\")
    e = SYN["convergence"].get("tour", {}).get("ensemble")
    if e:
        cel = ["ensemble"] + [fr(e["moyenne"][n], 3) if n in e["moyenne"] else "--" for n in cv.NIVEAUX]
        cel += [fr(e["p"], 1) if "p" in e else "--", fr(100*e["gci_prod"], 1) if "gci_prod" in e else "--", "--"]
        lig += [r"\midrule", " & ".join(cel) + r" \\"]
    tableau("maillage", lig)
    it = {}
    for d in sorted(os.listdir(va.CALCULS)):
        if os.path.isdir(os.path.join(va.CALCULS, d)) and d.startswith("C_") and va.existe(d):
            c = convergence(d)
            p = json.load(open(os.path.join(va.CALCULS, d, "parametres.json")))
            it[d] = dict(iterations=int(c["it"]), variation200=c["rms"], variation200_max=c["max"], mailles=p["ncell"], depart=p["init"] or "profil d'approche")
    SYN["iterations"] = it


def profil_approche():
    """Critère V2 : écart de U à 2 m au droit de la tour, canal vide (x = 2,5 m)."""
    from champs import Solution
    from profil import Profil
    p, r = Profil("C"), {}
    for n in ("F_z0cale", "F_z0mesure", "F_lisse"):
        s = Solution(n)
        i = int(np.argmin(np.abs(s.xc - 2.5)))
        r[n] = dict(dU=float(np.interp(0.02, s.zc, s["U"][i, 0, :, 0])/float(p.U(0.02)) - 1),
                    dk=float(np.interp(0.02, s.zc, s["k"][i, 0, :])/float(p.k(0.02)) - 1),
                    dk20=float(np.interp(0.2, s.zc, s["k"][i, 0, :])/float(p.k(0.2)) - 1))
    SYN["profil"] = r


def chiffres_texte():
    """Autres chiffres cités dans le texte, recalculés à la source ; controle_texte.py les compare au rapport."""
    import plafond
    from champs import Solution
    from climat import observations
    from profil import Profil, lire
    from yplus import yplus
    r = {}
    # climat et essai
    ff, _, _ = observations()
    r["climat"] = dict(heures=len(ff), vent_moyen=float(ff.mean()), transfert=float(climat().c))
    r["reynolds"] = float(Profil("C").U(0.2))*0.2/1.5e-5
    # maillage de production et lois de paroi
    r["maillage"], r["yplus"] = {}, {}
    for a in ANGLES:
        s = Solution(va.nom("tour", a, SUF))
        d = [np.diff(l) for l in (s.x, s.y, s.z)]
        r["maillage"][f"{a:g}"] = dict(mailles=int((s.cid >= 0).sum()), maille_pieton=int(np.searchsorted(s.z, 0.02)),
                                       raison=float(max(np.maximum(e[1:]/e[:-1], e[:-1]/e[1:]).max() for e in d)))
        r["yplus"][f"{a:g}"] = yplus(s)
    # règle d'arrêt : écart à l'état final quand la variation sur 100 itérations passe sous 1e-3
    r["arret"] = {}
    for n in [va.nom("tour", a, f"N{N}_{m}") for a in ANGLES for m in (MOD2, MOD)]:
        c = convergence(n)
        it, R = c["iters"], c["R"]
        r["arret"][n] = dict(fin=int(it[-1]), variation_finale=float(np.sqrt(((R[it >= it[-1] - 100] - R[-1])**2).mean(1)).max()))
        for i in np.nonzero(it >= 150)[0]:
            w = np.abs(R[(it >= it[i] - 100) & (it <= it[i])] - R[i])
            if np.sqrt((w**2).mean(1)).max() < 1e-3 and w.max() < 5e-3:
                e = float(np.sqrt(np.mean((R[i] - R[-1])**2)))
                r["arret"][n].update(arret=int(it[i]), ecart=e, relatif=e/float(R[-1].mean()))
                break
    # calculs qui oscillent encore : la moyenne sur 200 itérations change-t-elle d'une fenêtre à la suivante ?
    r["oscillants"] = {}
    for n, v in SYN["iterations"].items():
        if v["iterations"] >= 600 and v["variation200"] > 0.05:
            c = convergence(n)
            it, R = c["iters"], c["R"]
            a, b = R[(it > it[-1] - 400) & (it <= it[-1] - 200)].mean(0), R[it > it[-1] - 200].mean(0)
            r["oscillants"][n] = dict(variation200=v["variation200"], ecart_fenetres=float(np.sqrt(np.mean((a - b)**2))),
                                      ecart_moyenne=float(abs(a.mean() - b.mean())))
    # tour isolée : ordre 1, sol lisse, vitesse au niveau du sol, k au coin amont du toit
    A = lire("RS-caseA.csv")
    b, UH = 0.08, float(Profil("A").U(0.16))
    sol = np.abs(A[:, 3]/b - 0.125) < 0.01
    coin = np.argmin(np.linalg.norm(A[:, 1:4]/b - [-0.5, 0, 2.125], axis=1))
    r["casA"] = {}
    for n in ("A_N12_KE_ordre1", "A_N12_KE_lisse", "A_N18_KE", "A_N18_RNG"):
        s = Solution(n)
        U, k = s.interpoler("U", A[:, 1:4]), s.interpoler("k", A[:, 1:4])
        st = stats(np.hypot(U[sol, 0], U[sol, 1])/UH, np.hypot(A[sol, 4], A[sol, 5])/UH)
        r["casA"][n] = dict(XF=float(va.longueurs(s)[0]), points=int(sol.sum()), rmse=st["rmse"], r=st["r"], k_coin=float(k[coin]/A[coin, 10]))
    # validation indépendante, bruit de mesure, sensibilité de la classe à la vitesse
    M, pts = mesures()
    cas = [(c, a) for c in ("vide", "immeuble") for a in ANGLES]
    r["independante"] = stats(np.concatenate([va.rapport(c, a, SUF, pts) for c, a in cas]), np.concatenate([M[k] for k in cas]))
    r["biais"] = {c: stats(np.concatenate([va.rapport(c, a, SUF, pts) for a in ANGLES]), np.concatenate([M[(c, a)] for a in ANGLES]))["biais"] for c in CONFIGS}
    r["bruit"] = plafond.bruit()[1]
    r["plafond"] = plafond.plafond(r["bruit"], 60)["tour"][0]
    d = {c: decision(c, SUF) for c in CONFIGS}
    r["P"] = {c: dict(mesure=float(v["Pm"].mean()), calcul=float(v["Pc"].mean())) for c, v in d.items()}
    P1, P2 = climat().depassement(1.01*d["tour"]["Rm"]), climat().depassement(0.99*d["tour"]["Rm"])
    e = float(np.median(np.log(P1/P2)/np.log(1.01/0.99)))
    r["elasticite"] = dict(valeur=e, classe=2**(1/e) - 1)
    k = decision("tour", f"N{N}_{MOD2}")
    r["second_modele"] = dict(exact=k["exact"], r=k["r"], sous=k["sous"], sur=k["sur"], biais=k["biais"])
    SYN["texte"] = r
    for k, v in propre(r).items():
        print(k, v)


def criteres():
    """Tableau des critères fixés avant calcul : résultat et verdict."""
    crit = json.load(open(os.path.join(RACINE, "donnees", "criteres.json")))["criteres"]
    v = {}
    xf = SYN["casA"]["18"]["KE"]["XF"]
    v["V1"] = (fr(xf, 2), 1.66 <= xf <= 2.70)
    du = SYN["profil"]["F_z0cale"]["dU"]
    v["V2"] = (fr(100*du, 1, True).replace("+", "$+$") + r"\,\%", abs(du) <= 0.05)
    it = [SYN["iterations"][va.nom("tour", a, SUF)]["variation200"] for a in ANGLES]
    v["V3"] = (fr(max(it), 4), max(it) <= 0.005)
    e = SYN["convergence"].get("tour", {}).get("ensemble", {})
    if "gci_prod" in e:
        v["V4"] = (fr(100*e["gci_prod"], 1) + r"\,\%", e["gci_prod"] <= 0.05)
    s = SYN["validation"]["total"]
    v["A1"] = (fr(abs(s["FB"]), 2), abs(s["FB"]) <= 0.30)
    v["A2"] = (fr(s["NMSE"], 3), s["NMSE"] <= 4)
    v["A3"] = (fr(s["FAC2"], 2), s["FAC2"] >= 0.5)
    v["A4"] = (fr(100*s["q"], 0) + r"\,\%", s["q"] >= 0.66)
    d = SYN["decision"]["tour"]
    v["D1"] = (fr(100*d["exact"], 1) + r"\,\%", d["exact"] >= 0.70)
    v["D2"] = (fr(100*d["une"], 1) + r"\,\%", d["une"] >= 0.95)
    if "immeuble->tour" in SYN["effets"]:
        r = SYN["effets"]["immeuble->tour"]["r"]
        v["D3"] = (fr(r, 2), r >= 0.70)
    courts = {"V1": r"$X_F/b$, tour isolée, $k$--$\varepsilon$ standard", "V2": r"$U$ à 2~m au droit de la tour, domaine vide",
              "V3": "variation de $R$ sur 200 itérations", "V4": "GCI du maillage de production, $R$ moyen",
              "A1": "$|FB|$, 1080 mesures", "A2": "NMSE", "A3": "FAC2", "A4": "taux de réussite $q$",
              "D1": "classe exacte, tour (120 points)", "D2": "classe à une près, tour", "D3": r"$r$ de l'effet de la tour ($\Delta R$)"}
    seuils = {"V1": "1,66 à 2,70", "V2": r"$\pm 5$\,\%", "V3": r"$\leq 0,005$", "V4": r"$\leq 5$\,\%", "A1": r"$\leq 0,30$",
              "A2": r"$\leq 4$", "A3": r"$\geq 0,50$", "A4": r"$\geq 66$\,\%", "D1": r"$\geq 70$\,\%", "D2": r"$\geq 95$\,\%", "D3": r"$\geq 0,70$"}
    lig = []
    for c in crit:
        k = c["id"]
        res, ok = v.get(k, ("--", None))
        lig.append(f"{k} & {courts[k]} & {seuils[k]} & {res} & " + ("tenu" if ok else "manqué" if ok is not None else "--") + r" \\")
    tableau("criteres", lig)
    SYN["criteres"] = {k: dict(resultat=r, tenu=o) for k, (r, o) in v.items()}
    print("critères :", {k: o for k, (r, o) in v.items()})


def temps_calcul():
    """Coût par série de calculs, en heures de cœur (temps d'exécution x nombre de processus)."""
    import re
    t, n = {}, {}
    for d in os.listdir(va.CALCULS):
        case = os.path.join(va.CALCULS, d)
        if not os.path.isdir(case):
            continue
        s = 0.0
        for f in os.listdir(case):
            if f.startswith("log.foamRun"):
                t0 = open(os.path.join(case, f), errors="ignore").read()
                m, np_ = re.findall(r"ExecutionTime = ([\d.]+) s", t0[-4000:]), re.search(r"nProcs : (\d+)", t0)
                s += float(m[-1])*(int(np_.group(1)) if np_ else 1) if m else 0
        c = d.split("_")[0] + "_" + (d.split("_")[1] if d.startswith("C_") else "")
        t[c], n[c] = t.get(c, 0) + s/3600, n.get(c, 0) + 1
    SYN["temps_cpu_h"], SYN["nb_calculs"] = t, n
    print("heures de cœur :", {k: round(v, 2) for k, v in t.items()}, "total", round(sum(t.values()), 1), "h,", sum(n.values()), "calculs")


INDEPENDANTES = (robustesse, sensibilites, mecanisme, protections, verification, variantes_tour, decisions, incidences,
                 validation, modeles, vitesses, profil_approche, temps_calcul)
ETAPES = INDEPENDANTES + (tab_protections, chiffres_texte, criteres)         # les trois dernières utilisent les premières


def isolee(nom):
    """Exécute une étape dans un processus à part et renvoie ses résultats."""
    SYN.clear()
    globals()[nom]()
    return propre(SYN)

if __name__ == "__main__":
    fichier = os.path.join(RACINE, "donnees", "synthese.json")
    noms = sys.argv[1:]
    assert set(noms) <= {f.__name__ for f in ETAPES}, "étapes : " + " ".join(f.__name__ for f in ETAPES)
    if noms:
        SYN.update(json.load(open(fichier)))
    else:
        with ProcessPoolExecutor(4) as ex:
            for r in ex.map(isolee, [f.__name__ for f in INDEPENDANTES]):
                SYN.update(r)
    for f in ETAPES:
        if f.__name__ in noms or not noms and f not in INDEPENDANTES:
            f()
    with open(fichier, "w") as fh:
        json.dump(propre(SYN), fh, indent=1, ensure_ascii=False)
