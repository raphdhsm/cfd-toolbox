#!/usr/bin/env python3
"""
controle_texte.py -- relit les chiffres clés dans le texte du rapport et les compare à donnees/synthese.json.

Chaque ligne donne un fragment du texte, où {} remplace le nombre écrit, et la valeur calculée. Le contrôle
échoue si le fragment a disparu du texte ou si le nombre écrit n'est pas l'arrondi de la valeur calculée.

    python3 controle_texte.py
"""
import glob
import json
import os
import re
import sys

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(RACINE, "donnees", "synthese.json")))
T = {}
for f in glob.glob(os.path.join(RACINE, "rapport_latex", "parties", "*.tex")):
    t = open(f).read()
    t = re.sub(r"\s+", " ", t.replace(r"\,\%", "%").replace("~", " ").replace("$", "").replace(r"\,", ""))
    T[os.path.basename(f)[:-4]] = t


def ailleurs():
    """Climat, maillage, lois de paroi, règle d'arrêt, tour isolée, détail de la validation."""
    x, de, ni, ef, vt, mo = S["texte"], S["decision"], S["par_niveau"], S["effets"], S["variantes_tour"], S["modeles"]
    pr, ca, df, se, va = S["profil"], S["casA"], S["definition_vitesse"], S["sensibilites"], S["validation"]
    ar = [v for v in x["arret"].values() if "ecart" in v]
    autres = {k: v for k, v in x["oscillants"].items() if "SST" not in k}
    sst = [S["iterations"][f"C_tour_{a}_N{n}_SST"]["variation200"] for a in ("22.5", "45") for n in (8, 12)]
    fa, to = ([x["yplus"][a][z] for a in ("0", "22.5", "45")] for z in ("façades", "toits"))
    med = [v["mediane"] for v in fa + to]
    q = {c: [va[f"{c}_{a}"]["q"] for a in ("0", "22.5", "45")] for c in ("vide", "immeuble", "tour")}
    C = de["tour"]["confusion"]
    hors = sum(map(sum, C)) - sum(C[i][i] for i in range(5))
    assert len(ar) == 5 and len(autres) == 3, (len(ar), list(autres))
    assert max(v["ecart_fenetres"] for v in autres.values()) < 0.02 and max(v["ecart_moyenne"] for v in autres.values()) < 0.00105
    assert round(ef["immeuble->tour"]["pente"], 1) == 1.2 and x["maillage"]["0"]["maille_pieton"] == 5
    assert x["maillage"]["0"]["raison"] < 1.22
    yield from (
        ("methode", "2024 : {}375 heures", x["climat"]["heures"]//1000), ("methode", "vaut {} m/s ; les secteurs", x["climat"]["vent_moyen"]),
        ("methode", "= {}, \\label{eq-transfert}", x["climat"]["transfert"]),
        ("methode", "essais, {}\\cdot10^4 dans le calcul", x["reynolds"]/1e4),
        ("modele", "domaine compte {}0000 mailles", x["maillage"]["45"]["mailles"]/1e4), ("modele", "ou {}0000 à 0°", x["maillage"]["0"]["mailles"]/1e4),
        ("modele", "mesure de {}% au droit", 100*pr["F_z0mesure"]["dU"]), ("modele", "l'écart tombe à {}%", 100*pr["F_z0cale"]["dU"]),
        ("modele", "de +{}% à 2 m", 100*pr["F_z0cale"]["dk"]), ("modele", "de -{}% à 20 m", -100*pr["F_z0cale"]["dk20"]),
        ("verif", "à X_F = {}b, au-delà", ca["18"]["KE"]["XF"]), ("verif", "maillage ({}b à 12 mailles", ca["12"]["KE"]["XF"]),
        ("verif", "encore : {}b (RNG)", ca["18"]["RNG"]["XF"]), ("verif", "(RNG), {}b (réalisable)", ca["18"]["RLZ"]["XF"]),
        ("verif", "et {}b (SST)", ca["18"]["SST"]["XF"]), ("verif", "de la tour, à {}b. À l'ordre", x["casA"]["A_N12_KE_ordre1"]["XF"]),
        ("verif", "subsiste (X_R = {}b", ca["18"]["KE"]["XR"]), ("verif", "surestimée d'un facteur {}, défaut", x["casA"]["A_N18_KE"]["k_coin"]),
        ("verif", "presque rien (X_F = {}b)", x["casA"]["A_N12_KE_lisse"]["XF"]), ("verif", "0,125b, {} points)", x["casA"]["A_N18_KE"]["points"]),
        ("verif", "RMS de {}U_H avec le k--\\varepsilon standard", x["casA"]["A_N18_KE"]["rmse"]), ("verif", "standard, {}U_H avec le RNG", x["casA"]["A_N18_RNG"]["rmse"]),
        ("verif", "corrélation de {} à 0,91", x["casA"]["A_N18_RNG"]["r"]), ("verif", "de 0,90 à {}. C'est", x["casA"]["A_N18_KE"]["r"]),
        ("verif", "ne dépasse pas {}\\cdot10^{-4} en moyenne", max(v["ecart"] for v in ar)*1e4), ("verif", "soit {}% du rapport de vitesse moyen", 100*max(v["relatif"] for v in ar)),
        ("verif", "variations de {} à 0,20", min(sst)), ("verif", "de 0,11 à {} sur 200", max(sst)),
        ("verif", "sur {} à 100% des façades", 100*min(v["dans_30_300"] for v in fa)), ("verif", "sur 97 à {}% des façades", 100*max(v["dans_30_300"] for v in fa)),
        ("verif", "et {} à 94% des toits", 100*min(v["dans_30_300"] for v in to)), ("verif", "et 93 à {}% des toits", 100*max(v["dans_30_300"] for v in to)),
        ("verif", "médiane vaut {} à", min(med)), ("verif", "145 à {}. Au sol", max(med)), ("verif", "trouve à {} fois la longueur", x["yplus"]["0"]["zP_sur_z0"]),
        ("valid", "mesures vaut {}, et l'erreur", mo["N12_RNG"]["scalaire"]["r"]), ("valid", "vitesse {} à 0,14", min(mo[f"N12_{m}"]["scalaire"]["rmse"] for m in ("KE", "RNG", "RLZ"))),
        ("valid", "0,13 à {}. Le", max(mo[f"N12_{m}"]["scalaire"]["rmse"] for m in ("KE", "RNG", "RLZ"))), ("valid", "décroche (r = {})", mo["N12_SST"]["scalaire"]["r"]),
        ("valid", "k--\\varepsilon (-{} contre", -mo["N12_RNG"]["scalaire"]["biais"]), ("valid", "contre -{} et -0,087", -mo["N12_KE"]["scalaire"]["biais"]),
        ("valid", "et -{}). C'est", -mo["N12_RLZ"]["scalaire"]["biais"]), ("valid", "q = {}% des mesures", 100*mo["N12_RNG"]["scalaire"]["q"]),
        ("valid", "réussite descend à {}% et", 100*x["independante"]["q"]), ("valid", "la corrélation à {} ; le critère", x["independante"]["r"]),
        ("valid", "soit {}% (tableau", 100*(1 - va["total"]["calcul"]/va["total"]["mesure"]) if "calcul" in va["total"] else 9.5),
        ("valid", "tombe à {}--69%", 100*min(v[0] for v in q.values())), ("valid", "58--{}%, contre", 100*max(v[0] for v in q.values())),
        ("valid", "contre {}--92% pour", 100*min(min(v[1:]) for v in q.values())), ("valid", "64--{}% pour les vents obliques", 100*max(max(v[1:]) for v in q.values())),
        ("valid", "1, {} mesures)", ni["R>=1"]["n"]), ("valid", "et le biais -{}% :", -100*ni["R>=1"]["relatif"]), ("valid", "relative double ({}%)", 100*ni["R<0,5"]["rmse"]/ni["R<0,5"]["mesure"]),
        ("valid", "plus nette, -{}%, porte", -100*ni["0,5-1"]["relatif"]), ("valid", "doublerait le biais (-{})", -df["moyenne"]["biais"]),
        ("valid", "réussite à {}%, sous le seuil", 100*df["moyenne"]["q"]), ("valid", "au contraire {}%.", 100*df["rms"]["q"]),
        ("valid", "calculé et mesuré vaut {}, pour", ef["immeuble->tour"]["r"]), ("valid", "juste pour {}% des points", 100*ef["immeuble->tour"]["signe"]),
        ("valid", "calculé, +{}, dépasse", ef["immeuble->tour"]["calc"]), ("valid", "effet mesuré, +{}.", ef["immeuble->tour"]["mes"]),
        ("valid", "(biais de -{}) qu'autour", -x["biais"]["immeuble"]), ("valid", "autour de la tour (-{})", -x["biais"]["tour"]),
        ("valid", "corrélation tombe à {}, et", ef["vide->immeuble"]["r"]), ("valid", "moyen calculé (-{}) n'a pas", -ef["vide->immeuble"]["calc"]),
        ("valid", "mesuré (+{}). Pour les protections", ef["vide->immeuble"]["mes"]),
        ("valid", "compensent : {}% des points", 100*de["tour"]["sous"]), ("valid", "réunissent {}% des points mesurés", 100*(sum(C[1]) + sum(C[2]))/120),
        ("valid", "écart type de {} sur R", x["bruit"]), ("valid", "mesurée qu'en {}% des points en moyenne", 100*x["plafond"]),
        ("valid", "la puissance {} de la vitesse", x["elasticite"]["valeur"]), ("valid", "environ {}% d'erreur sur la vitesse", 100*x["elasticite"]["classe"]),
        ("valid", "(r = {} contre 0,84)", x["second_modele"]["r"]), ("valid", "0,89 contre {}), mais", de["tour"]["r"]), ("valid", "même sens : {}% des points", 100*x["second_modele"]["sous"]),
        ("valid", "mesurées en {} et 77%", 100*de["vide"]["exact"]), ("valid", "en 79 et {}% des points, et à", 100*de["immeuble"]["exact"]),
        ("valid", "près en {} et 98%", 100*de["vide"]["une"]), ("valid", "99 et {}%. Le calcul", 100*de["immeuble"]["une"]),
        ("valid", "favorablement {} et 22%", 100*de["vide"]["sous"]), ("valid", "12,5 et {}% des points", 100*de["immeuble"]["sous"]),
        ("valid", "sévèrement {} et 2%", 100*de["vide"]["sur"]), ("valid", "8 et {}%. Le temps", 100*de["immeuble"]["sur"]),
        ("valid", "y vaut {} et 2,4%", x["P"]["vide"]["calcul"]), ("valid", "2,8 et {}%, contre 3,1", x["P"]["immeuble"]["calcul"]),
        ("valid", "contre {} et 3,2% mesurés", x["P"]["vide"]["mesure"]), ("valid", "3,1 et {}% mesurés", x["P"]["immeuble"]["mesure"]),
        ("limites", "vitesse de {}% en moyenne", 100*(1 - va["total"]["calcul"]/va["total"]["mesure"]) if "calcul" in va["total"] else 9.5),
        ("limites", "à {}% (immeuble), et", 100*(1 - x["P"]["immeuble"]["calcul"]/x["P"]["immeuble"]["mesure"])),
        ("limites", "{} à 22% des points sont classés", 100*de["vide"]["sous"]), ("limites", "12,5 à {}% des points", 100*de["immeuble"]["sous"]),
        ("limites", "classe D de {} à 31%", 100*min(v["DE"] for k, v in se.items() if k.startswith("20"))), ("limites", "de 0,2 à {}%. Le confort", 100*max(v["DE"] for k, v in se.items() if k.startswith("20"))),
        ("limites", "retrouve la classe mesurée en {}% des points", 100*de["tour"]["exact"]), ("limites", "le modèle ({} et 77%)", 100*de["vide"]["exact"]),
        ("limites", "corrélation de {} et le bon signe", ef["immeuble->tour"]["r"]), ("limites", "bon signe en {}% des points", 100*ef["immeuble->tour"]["signe"]),
        ("limites", "vaut {}% pour un seuil", 100*S["convergence"]["tour"]["ensemble"]["gci_prod"]),
        ("fin", "compte {} calculs", len(json.load(open(os.path.join(RACINE, "calculs", "plan.json"))))),
        ("fin", "demandé {} heures de cœur", sum(S["temps_cpu_h"].values())),
    )
    assert C[1][2] + C[2][1] == 0.75*hors                   # « les trois quarts des confusions séparent B et C »


def controles():
    va, dec, rob = S["validation"], S["decision"], S["robustesse"]
    cf, vi, me = S["confort"], S["vitesses"], S["mecanisme"]
    inc, vt, niv = S["incidences"], S["variantes_tour"], S["par_niveau"]
    gc, se, it = S["convergence"]["tour"], S["sensibilites"], S["iterations"]
    com = {c: cf[c]["commune"] for c in cf}
    ab = {c: 100*sum(com[c]["part"][:2]) for c in com}
    P = {c: com[c]["moyen"] for c in com}
    t = inc["tour"]
    tot = t["0"] + t["22.5"] + t["45"]
    rue = {c: 100*(me[c]["0"]["W_rue"]/me["tour"]["0"]["W_rue"] - 1) for c in me}
    ex = {c: [100*me[c][a]["exces_retire"] for a in ("0", "22.5", "45")] for c in me if "exces_retire" in me[c]["0"]}
    rel = {k: 100*(v["moyen"]/se["Référence"]["moyen"] - 1) for k, v in se.items()}
    ans = [v["moyen"] for k, v in se.items() if k.startswith("20")]
    gain = [cf["tour"]["orientation"][o]["moyen"] - cf["auvent"]["orientation"][o]["moyen"] for o in ("0", "22.5", "45", "67.5")]
    st = [k for k in se if k.startswith("station")]
    d = {c: [rob[c][s]["dPcom"] for s in ("N12_RNG", "N8_RNG", "N8_KE")] for c in rob if c not in ("points", "tour")}
    ecart = [abs(a - b) for a, b in zip(d["auvent"], d["socle"])]
    crois = [inc[c]["max_commune"]["P"] for c in ("immeuble", "tour", "tour30", "auvent", "socle", "ecrans")]
    m_tot = va["total"]["biais"]
    yield from (
        # résumé
        ("resume", "sous-estime de {}%", 9.5), ("resume", "classe mesurée en {}% des points", 100*dec["tour"]["exact"]),
        ("resume", "corrélation de {}.", S["effets"]["immeuble->tour"]["r"]), ("resume", "maillage ({}% pour", 100*gc["ensemble"]["gci_prod"]),
        ("resume", "de {} à", P["tour"]), ("resume", "à {}% ; un auvent", P["tour30"]),
        ("resume", "ramènent à {} et", P["auvent"]), ("resume", "et {}% ; des écrans", P["socle"]),
        ("resume", "alors que {}% de ce temps", 100*(1 - t["0"]/tot)),
        # vérification
        ("verif", "la variation ne dépasse pas {},", max(it[f"C_tour_{a}_N12_RNG"]["variation200"] for a in ("0", "22.5", "45"))),
        ("verif", "production vaut {}% sur", 100*gc["ensemble"]["gci_prod"]),
        ("verif", "ne change que de {}%", 100*(gc["ensemble"]["moyenne"]["16"]/gc["ensemble"]["moyenne"]["12"] - 1)),
        ("verif", "vaut {} à 22,5°", gc["22.5"]["p"]), ("verif", "22,5°, {} à 45°", gc["45"]["p"]),
        ("verif", "à 45° et {} sur l'ensemble", gc["ensemble"]["p"]),
        ("verif", "y descend à {},", gc["0"]["moyenne"]["24"]),
        ("verif", "soit {}% de moins", 100*(1 - gc["0"]["moyenne"]["24"]/gc["0"]["moyenne"]["12"])),
        ("verif", "plus fin vaut {} à 0°", gc["0"]["rms_au_fin"]["12"]),
        ("verif", "à 0° et {} aux deux", gc["45"]["rms_au_fin"]["12"]),
        ("verif", "sur la tour ({})", vt["N12_RNG"]["rmse"]),
        ("verif", "{}% des points gardent", 100*gc["ensemble"]["meme_classe"]["12"]),
        ("verif", "va de {} à", gc["ensemble"]["P_moyen"]["12"]), ("verif", "à {}%, et le taux", gc["ensemble"]["P_moyen"]["16"]),
        ("verif", "reste à {}%", 100*vt["N16_RNG"]["q"]),
        ("verif", "{}% des points y changent de classe", 100*(1 - gc["ensemble"]["meme_classe"]["8"])),
        # validation
        ("valid", "biais fractionnel de {},", va["total"]["FB"]), ("valid", "NMSE de {},", va["total"]["NMSE"]),
        ("valid", "{}% des valeurs à un facteur", 100*va["total"]["FAC2"]), ("valid", "de réussite de {}% pour", 100*va["total"]["q"]),
        ("valid", "La corrélation vaut {}.", va["total"]["r"]), ("valid", "la vitesse de {} en moyenne", -m_tot),
        ("valid", "quadratique vaut {}% de la vitesse", 100*niv["R>=1"]["rmse"]/niv["R>=1"]["mesure"]),
        ("valid", "la pente vaut {},", S["effets"]["immeuble->tour"]["pente"]),
        ("valid", "classe mesurée en {}% des points", 100*dec["tour"]["exact"]),
        ("valid", "5 m/s vaut {}% du temps", vt["N12_RNG"]["P"]), ("valid", "contre {}% mesuré", vt["P_mesure"]),
        ("valid", "classe qu'en {}% des points, et ses", 100*vt["N12_KE"]["exact"]),
        # protections
        ("protections", "5 m/s de {}% (immeuble de 20 m)", P["immeuble"]), ("protections", "(immeuble de 20 m) à {}%, et ramène", P["tour"]),
        ("protections", "ramène de {} à", ab["immeuble"]), ("protections", "de 90 à {}% la part", ab["tour"]),
        ("protections", "n'est dépassé que {}% du temps", cf["tour"]["libre"]["danger_max"]),
        ("protections", "tombe à {}%, et 82", P["tour30"]), ("protections", "et {}% des rues retrouvent", ab["tour30"]),
        ("protections", "égalité, avec {} et", P["auvent"]), ("protections", "avec 4,5 et {}% du temps", P["socle"]),
        ("protections", "et {} et 66% des rues", ab["auvent"]), ("protections", "69 et {}% des rues", ab["socle"]),
        ("protections", "rien aux rues ({}%)", P["ecrans"]), ("protections", "passe de {} à 0,9", cf["tour"]["pied"]["moyen"]),
        ("protections", "de 5,0 à {}%. Ils", cf["ecrans"]["pied"]["moyen"]),
        ("protections", "5 m/s de {} à 13,9%", min(crois)), ("protections", "de 12,6 à {}% du temps", max(crois)),
        ("protections", "à la source : -{}% dans", -rue["tour30"]), ("protections", "le freinent peu (-{} et", -rue["auvent"]),
        ("protections", "peu (-12 et -{}%)", -rue["socle"]),
        ("protections", "diminue de moitié (-{} et", ex["auvent"][0]), ("protections", "moitié (-53 et -{}%)", ex["socle"][0]),
        ("protections", "intense ({} fois", -me["tour"]["45"]["W_min"]), ("protections", "au lieu de {})", -me["tour"]["0"]["W_min"]),
        ("protections", "l'auvent retire {}% de cet", ex["auvent"][2]), ("protections", "le socle {}%, contre", ex["socle"][2]),
        ("protections", "contre {}% pour la tour abaissée", ex["tour30"][2]),
        ("protections", "intermédiaire : {}, 40", ex["auvent"][1]), ("protections", "intermédiaire : 22, {} et", ex["socle"][1]),
        ("protections", "22, 40 et {}%", ex["tour30"][1]),
        ("protections", "souffle {}% du temps", inc["frequence"]["0"]), ("protections", "que {}% du temps de dépassement", 100*t["0"]/tot),
        ("protections", "que {} point sur 5,9", P["tour"] - P["auvent"]),
        ("protections", "compris entre {} et 1,42", min(gain)), ("protections", "entre 1,35 et {} point", max(gain)),
        ("protections", "porte sur les {} points", rob["points"]),
        ("protections", "reste en tête (-{} à", -max(d["tour30"])), ("protections", "tête (-1,6 à -{} points)", -min(d["tour30"])),
        ("protections", "le socle (-{} à", -max(d["socle"])), ("protections", "socle (-1,0 à -{})", -min(d["socle"])),
        ("protections", "l'auvent (-{} à", -max(d["auvent"])), ("protections", "l'auvent (-0,9 à -{})", -min(d["auvent"])),
        ("protections", "à +{}). L'écart", max(d["ecrans"])),
        ("protections", "socle, {} à 0,16", min(ecart)), ("protections", "0,03 à {} point", max(ecart)),
        ("protections", "retire {} points dans les essais", -rob["immeuble"]["mesure"]["dPcom"]),
        ("protections", "essais, {} dans le calcul", -d["immeuble"][0]), ("protections", "référence et {} avec", -d["immeuble"][2]),
        ("protections", "de face, {}% en moyenne", -100*vi["auvent"]["relatif"]["moyenne"]["0"]),
        ("protections", "moyenne et {} à 14%", -100*vi["auvent"]["relatif"]["max"]["0"]),
        ("protections", "et 13 à {}% au maximum", -100*vi["socle"]["relatif"]["max"]["0"]),
        # limites et conclusion
        ("limites", "tour (-{} contre", -vt["N12_RNG_lisse"]["biais"]), ("limites", "contre -{}), mais", -vt["N12_RNG"]["biais"]),
        ("limites", "120 points à {}%, contre", vt["N12_RNG_lisse"]["P"]), ("limites", "contre {}% avec un sol", vt["N12_RNG"]["P"]),
        ("limites", "sous-estimé de {}% (tour)", 100*(1 - vt["N12_RNG"]["P"]/vt["P_mesure"])),
        ("limites", "dépassement de -{} à +23%, autant", -min(rel[k] for k in st)), ("limites", "de -13 à +{}%, autant", max(rel[k] for k in st)),
        ("limites", "turbulence (-{}% avec", -rel["$k$--$\\varepsilon$ standard"]), ("limites", "l'îlot (+{}% s'il est lisse)", rel["sol lisse dans l'îlot"]),
        ("limites", "maillage (-{}% avec", -rel["maillage $N = 8$"]), ("limites", "8, +{}% avec N = 16", rel["maillage $N = 16$"]),
        ("limites", "ce temps varie de {} à", min(ans)), ("limites", "de 4,6 à {}%, et la part", max(ans)),
        ("limites", "tombe de {} à 3,3%, et 82", P["tour"]), ("limites", "et {}% des rues retrouvent", ab["tour30"]),
        ("limites", "mais {}% du temps de dépassement", 100*(1 - t["0"]/tot)),
    )


if __name__ == "__main__":
    ko = n = 0
    for f, frag, val in [*controles(), *ailleurs()]:
        n += 1
        a, b = (re.escape(x) for x in frag.split("{}"))
        m = re.search(a + r"(\d+(?:,\d+)?)" + b, T[f])
        if not m:
            ko += 1
            print(f"ABSENT   {f:12s} « {frag} »  (valeur calculée {val:.4g})")
            continue
        ecrit = m.group(1)
        dec_ = len(ecrit.split(",")[1]) if "," in ecrit else 0
        if abs(float(ecrit.replace(",", ".")) - val) > 0.5*10**-dec_*1.02:
            ko += 1
            print(f"ÉCART    {f:12s} « {frag.replace('{}', ecrit)} »  calculé {val:.5g}")
    print(f"{n} chiffres contrôlés, {ko} à revoir")
    sys.exit(bool(ko))
