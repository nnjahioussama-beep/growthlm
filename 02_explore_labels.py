#!/usr/bin/env python3
"""
GrowthLM — étape 2 : regarder les données avant de faire quoi que ce soit.

Ce script ne modélise rien. Il compte, il décrit, et il donne les quatre nombres
qui décideront du périmètre du projet.

Usage :
    pip install pandas matplotlib
    python 02_explore_labels.py bacdive_phenotypes.csv
"""
import sys, os, re
from collections import Counter
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "results"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({
    "font.family": "serif", "font.size": 9, "axes.linewidth": .7,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

# ═══════════════════════════════════════════════════════════════════════════
# DÉCISIONS DE MÉTHODE — à documenter, ce n'est pas du simple nettoyage
# ═══════════════════════════════════════════════════════════════════════════

# ── 1. Harmonisation des noms de phyla ──────────────────────────────────────
# Quelques fiches BacDive gardent l'ancienne nomenclature. Sans harmonisation,
# un même phylum apparaîtrait sous deux noms : la référence base-rate serait
# calculée sur des effectifs scindés, et surtout la validation par exclusion de
# phylum serait vidée de son sens — on croirait retirer un groupe alors que son
# jumeau resterait dans l'entraînement.
PHYLUM_ALIASES = {
    "proteobacteria": "Pseudomonadota",
    "firmicutes": "Bacillota",
    "actinobacteria": "Actinomycetota",
    "bacteroidetes": "Bacteroidota",
    "chloroflexi": "Chloroflexota",
    "deinococcus-thermus": "Deinococcota",
    "tenericutes": "Mycoplasmatota",
    "spirochaetes": "Spirochaetota",
    "thermotogae": "Thermotogota",
    "fusobacteria": "Fusobacteriota",
    "cyanobacteria": "Cyanobacteriota",
    "verrucomicrobia": "Verrucomicrobiota",
    "planctomycetes": "Planctomycetota",
    "acidobacteria": "Acidobacteriota",
    "nitrospirae": "Nitrospirota",
    "chlamydiae": "Chlamydiota",
    "aquificae": "Aquificota",
    "synergistetes": "Synergistota",
    "gemmatimonadetes": "Gemmatimonadota",
    "crenarchaeota": "Thermoproteota",
    "thaumarchaeota": "Nitrososphaerota",
    "deferribacteres": "Deferribacterota",
    "elusimicrobia": "Elusimicrobiota",
    "armatimonadetes": "Armatimonadota",
    "fibrobacteres": "Fibrobacterota",
    "thermodesulfobacteria": "Thermodesulfobacteriota",
    "nitrospinae": "Nitrospinota",
    "ignavibacteriae": "Ignavibacteriota",
    "caldiserica": "Caldisericota",
    "dictyoglomi": "Dictyoglomota",
}

def harmonise_phylum(p):
    if not isinstance(p, str) or not p.strip():
        return None
    return PHYLUM_ALIASES.get(p.strip().lower(), p.strip())


# ── 2. Regroupement des milieux de culture ──────────────────────────────────
# L'ordre compte : la première règle qui correspond l'emporte, donc les
# catégories spécifiques viennent en premier.
#
# Trois familles ont été ajoutées après examen des données réelles :
#   · actino     — GYM et milieux ISP, 71 % des non-classés au premier passage,
#                  conséquence de la surreprésentation de Streptomyces
#   · phototroph — milieux de Pfennig et Rhodospirillaceae, qui supposent une
#                  source lumineuse
#   · les milieux nommés d'après leur organisme cible (Desulfovibrio,
#                  Methanobacterium, Bifidobacterium) rejoignent « anaerobic »,
#                  ces genres étant des anaérobies
MEDIA_RULES = [
    ("marine",     r"marine|seawater|sea water|zobell|difco 2216|artificial sea"),
    ("anaerobic",  r"anaerob|clostrid|thioglycol|rumen|wilkins|chopped meat|"
                   r"\bpyg\b|\bpy ?\+|methanogen|methanobacter|methanococc|"
                   r"desulfovibrio|desulfo|postgate|sulfate.reduc|bifidobacter|"
                   r"sulfur.reduc|acetobacterium|veillonella|fusobacter"),
    ("phototroph", r"pfennig|rhodospirill|chlorobium|purple sulfur|phototroph|"
                   r"cyanobacter|\bbg-?11\b|chromatium|rhodobacter"),
    ("halophilic", r"halobacter|halophil|high salt|salt agar|halococcus|"
                   r"additional salt|\bnacl\b"),
    ("blood",      r"blood|columbia|chocolate agar|serum agar"),
    ("selective",  r"maccon|\bxld\b|cetrimide|bile|azide|tellurite|middlebrook|"
                   r"lowenstein|sabouraud|selective|\bsp4\b|mycoplasma"),
    ("defined",    r"minimal|\bdefined\b|basal salt|\bm9\b|mineral salt|"
                   r"isp\s*[3-7]\b|inorganic salt|glycerol.asparagine|oatmeal|"
                   r"starch.casein|synthetic"),
    ("actino",     r"\bgym\b|isp\s*2\b|streptomyces|actinomycete|"
                   r"\bn-?z-?amine\b|gphf|bennett"),
    # Aucun motif fourre-tout ici. « medium », « agar » et « broth » figurent
    # dans presque tous les noms DSMZ : les inclure ferait basculer en « riche »
    # des milieux dont on ignore la composition. Mieux vaut assumer une
    # catégorie « specialised » qui signifie honnêtement « non déterminé ».
    ("rich",       r"rhizobium|gluconobacter|azotobacter|"
                   r"nutrient|\blb\b|luria|tryptic|\btsa\b|\btsb\b|caso|"
                   r"brain heart|\bbhi\b|trypticase|casein|yeast extract|"
                   r"peptone|\br2a\b|mueller|\bmrs\b|lactobacill|leuconostoc|"
                   r"bcye|infusion|\bgc medium\b|columbia broth"),
]

# Le protocole DSMZ de réveil des cultures lyophilisées préfixe le nom du
# milieu de base ; on retire ce préfixe avant de classer.
REACTIVATION = re.compile(r"^\s*reactivation\s+with\s+liquid\s+", re.I)

def classify_medium(name):
    if not isinstance(name, str) or not name.strip():
        return None
    n = REACTIVATION.sub("", name).lower()
    for label, pattern in MEDIA_RULES:
        if re.search(pattern, n):
            return label
    return "specialised"

def first_medium_class(cell):
    """Un organisme peut avoir plusieurs milieux ; on retient le premier
    classé de façon informative."""
    if not isinstance(cell, str):
        return None
    for m in cell.split("|"):
        c = classify_medium(m)
        if c and c != "specialised":
            return c
    return "specialised" if cell.strip() else None


def rule(t=""):
    print("\n" + "=" * 68)
    if t:
        print(t); print("=" * 68)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "bacdive_phenotypes.csv"
    if not os.path.exists(path):
        sys.exit(f"Fichier introuvable : {path}")
    df = pd.read_csv(path)

    # ── harmonisation AVANT toute statistique ───────────────────────────────
    if "phylum" in df.columns:
        avant = df.phylum.nunique()
        df["phylum_brut"] = df.phylum
        df["phylum"] = df.phylum.apply(harmonise_phylum)
        apres = df.phylum.nunique()
        renommes = int((df.phylum != df.phylum_brut).sum())
        if renommes:
            print(f"\n  Harmonisation : {renommes} lignes renommées, "
                  f"{avant} phyla distincts ramenés à {apres}.")
            for a, b in sorted({(r.phylum_brut, r.phylum) for r in df.itertuples()
                                if r.phylum != r.phylum_brut}):
                print(f"     {a}  ->  {b}")

    rule("VUE D'ENSEMBLE")
    print(f"  Lignes dans le fichier          {len(df):,}")
    print(f"  Accessions de génome uniques    {df.gca.nunique():,}")
    print(f"  Genres distincts                {df.genus.nunique():,}")
    print(f"  Espèces distinctes              {df.species.nunique():,}")

    # ── les quatre nombres ──────────────────────────────────────────────────
    df["medium_class"] = df["media"].apply(first_medium_class)
    tasks = {
        "température": df.temp_opt.notna() | df.temp_min.notna(),
        "oxygène":     df.oxygen.notna(),
        "pH":          df.ph_opt.notna() | df.ph_min.notna(),
        "milieu":      df.medium_class.notna(),
    }
    rule("LES QUATRE NOMBRES QUI DÉCIDENT DU PÉRIMÈTRE")
    for name, mask in tasks.items():
        n = int(mask.sum())
        print(f"  {name:<13} {n:>7,}  ({n/len(df)*100:5.1f} %)  "
              f"{'█' * int(40 * n / max(1, len(df)))}")

    n_tasks = sum(m.astype(int) for m in tasks.values())
    rule("COMBIEN DE CONDITIONS PAR ORGANISME")
    for k in range(1, 5):
        n = int((n_tasks == k).sum())
        print(f"  {k} condition{'s' if k > 1 else ' '} renseignée"
              f"{'s' if k > 1 else ' '}   {n:>7,}  ({n/len(df)*100:5.1f} %)")
    print(f"\n  → C'est pourquoi le modèle sera multi-tâche AVEC MASQUE :")
    print(f"    n'utiliser que les organismes complets reviendrait à jeter "
          f"{(1-(n_tasks==4).sum()/len(df))*100:.0f} % des données.")

    # ── taxonomie ───────────────────────────────────────────────────────────
    rule("RÉPARTITION TAXONOMIQUE")
    if "taxonomy_source" in df:
        for k, v in df.taxonomy_source.value_counts().items():
            print(f"  nomenclature {k:<10} {v:>7,}  ({v/len(df)*100:5.1f} %)")
    restants = sorted({p for p in df.phylum.dropna().unique()
                       if p.lower() in PHYLUM_ALIASES})
    print(f"  {'⚠ Doublons subsistants : ' + ', '.join(restants) if restants else '✓ Aucun phylum en double après harmonisation.'}")
    print(f"\n  Phyla distincts   {df.phylum.nunique():>6,}")
    print(f"  Familles          {df.family.nunique():>6,}")
    print(f"  Genres            {df.genus.nunique():>6,}")
    print(f"\n  Les 12 phyla les mieux représentés :")
    vc = df.phylum.value_counts()
    for k, v in vc.head(12).items():
        print(f"     {str(k)[:24]:<24} {v:>6,}  {'█' * int(34 * v / vc.iloc[0])}")
    rare = int((vc < 20).sum())
    print(f"\n  {rare} phyla comptent moins de 20 organismes — trop peu pour une")
    print(f"  validation par exclusion de phylum, qui portera sur les mieux fournis.")

    if "type_strain" in df:
        ts = df.type_strain.astype(str).str.lower().isin(["true", "1", "yes"])
        print(f"\n  Souches types     {ts.sum():>6,}  ({ts.mean()*100:.1f} %)")
        print(f"  GTDB les choisit préférentiellement comme représentantes : c'est")
        print(f"  la fraction la plus susceptible de figurer dans le fichier de")
        print(f"  marqueurs allégé de l'étape 3.")

    # ── redondance ──────────────────────────────────────────────────────────
    rule("REDONDANCE ENTRE ORGANISMES")
    pg = df.genus.value_counts()
    print(f"  Genres représentés par une seule souche  {int((pg==1).sum()):>6,}")
    print(f"  Genre le plus fourni                     {pg.iloc[0]:>6,} souches "
          f"({pg.index[0]})")
    print(f"  Part des 10 genres les plus fournis      {pg.head(10).sum()/len(df)*100:>5.1f} %")
    print(f"\n  Un partage aléatoire mettrait des souches du même genre des deux")
    print(f"  côtés, ce qui gonflerait le score. D'où le partage par genre entier.")

    # ── aperçu de la référence à battre ─────────────────────────────────────
    ox = df[df.oxygen.notna()]
    if len(ox) > 50:
        rule("APERÇU DE LA RÉFÉRENCE À BATTRE (oxygène)")
        maj = ox.oxygen.value_counts()
        print(f"  Prédire toujours « {maj.index[0]} »        "
              f"{maj.iloc[0]/len(ox)*100:5.1f} %")
        per = ox.groupby("phylum").oxygen.agg(lambda x: x.value_counts().iloc[0]/len(x))
        cnt = ox.groupby("phylum").size()
        acc = float((per*cnt).sum()/cnt.sum())*100
        print(f"  Prédire la classe majoritaire du phylum  {acc:5.1f} %")
        print(f"\n  Ces deux nombres sont le plancher du projet. Un modèle qui ne")
        print(f"  dépasse pas {acc:.1f} % n'apporte rien de plus que la taxonomie.")
        print(f"  Valeur optimiste : calculée sur l'ensemble des données, sans jeu")
        print(f"  de test séparé. L'étape 5 la recalculera proprement.")

    # ── détail par condition ────────────────────────────────────────────────
    rule("TEMPÉRATURE (°C)")
    t = df.temp_opt.fillna((df.temp_min + df.temp_max)/2).dropna()
    print(f"  n={len(t):,}  médiane={t.median():.1f}  "
          f"intervalle={t.min():.0f}–{t.max():.0f}")
    for lab, lo, hi in [("psychrophile <20", -50, 20), ("mésophile 20–45", 20, 45),
                        ("thermophile 45–70", 45, 70), ("hyperthermophile >70", 70, 200)]:
        n = int(((t >= lo) & (t < hi)).sum())
        print(f"     {lab:<22} {n:>6,}  ({n/len(t)*100:5.1f} %)")

    rule("OXYGÈNE")
    o = df.oxygen.dropna().value_counts()
    for k, v in o.items():
        print(f"     {k:<18} {v:>6,}  ({v/o.sum()*100:5.1f} %)")

    rule("pH")
    ph = df.ph_opt.fillna((df.ph_min + df.ph_max)/2).dropna()
    if len(ph):
        print(f"  n={len(ph):,}  médiane={ph.median():.1f}  "
              f"intervalle={ph.min():.1f}–{ph.max():.1f}")

    rule("MILIEUX DE CULTURE")
    mc = df.medium_class.dropna().value_counts()
    for k, v in mc.items():
        print(f"     {k:<12} {v:>6,}  ({v/mc.sum()*100:5.1f} %)")
    spec = df[df.medium_class == "specialised"]["media"].dropna()
    if len(spec):
        print(f"\n  Les 15 milieux spécialisés les plus fréquents :")
        names = Counter(m.strip() for cell in spec for m in str(cell).split("|"))
        for name, c in names.most_common(40):
            if classify_medium(name) == "specialised":
                print(f"     {c:>5} ×  {name[:62]}")

    # ── figures ─────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(2, 2, figsize=(9, 6))
    ax[0,0].hist(t, bins=45, color="white", edgecolor="black", linewidth=.7)
    ax[0,0].set_xlabel("Température (°C)"); ax[0,0].set_ylabel("Organismes")
    ax[0,0].set_title("(a) Température", loc="left", fontweight="bold", fontsize=9.5)
    if len(o):
        ax[0,1].barh(list(o.index)[::-1], list(o.values)[::-1],
                     color="white", edgecolor="black", linewidth=.7, height=.6)
        ax[0,1].set_xlabel("Organismes")
    ax[0,1].set_title("(b) Tolérance à l'oxygène", loc="left", fontweight="bold", fontsize=9.5)
    if len(ph):
        ax[1,0].hist(ph, bins=35, color="white", edgecolor="black", linewidth=.7)
    ax[1,0].set_xlabel("pH"); ax[1,0].set_ylabel("Organismes")
    ax[1,0].set_title("(c) pH", loc="left", fontweight="bold", fontsize=9.5)
    if len(mc):
        ax[1,1].barh(list(mc.index)[::-1], list(mc.values)[::-1],
                     color="white", edgecolor="black", linewidth=.7, height=.6)
        ax[1,1].set_xlabel("Organismes")
    ax[1,1].set_title("(d) Classe de milieu", loc="left", fontweight="bold", fontsize=9.5)
    plt.tight_layout()
    plt.savefig(f"{OUT}/fig_labels_overview.png", dpi=200, bbox_inches="tight")
    plt.close()

    pd.DataFrame([{"condition": k, "n": int(v.sum()),
                   "pct": round(v.sum()/len(df)*100, 1)} for k, v in tasks.items()]
                 ).to_csv(f"{OUT}/summary_labels.csv", index=False)
    df.drop(columns=["phylum_brut"], errors="ignore").to_csv(
        "bacdive_phenotypes_classified.csv", index=False)

    rule("FICHIERS PRODUITS")
    print(f"  {OUT}/summary_labels.csv            les quatre nombres")
    print(f"  {OUT}/fig_labels_overview.png       les quatre distributions")
    print(f"  bacdive_phenotypes_classified.csv   avec phylum harmonisé et medium_class")


if __name__ == "__main__":
    main()
