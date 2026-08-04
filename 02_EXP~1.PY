#!/usr/bin/env python3
"""
GrowthLM — étape 2 : regarder les données avant de faire quoi que ce soit.

Ce script ne modélise rien. Il compte, il décrit, et il te donne les quatre
nombres qui décideront du périmètre du projet : combien d'organismes exploitables
pour la température, l'oxygène, le pH et le milieu.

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

# ── règles de regroupement des milieux ───────────────────────────────────────
# Choix méthodologique, pas du nettoyage. Toute modification doit être tracée.
MEDIA_RULES = [
    ("marine",    r"marine|seawater|sea water|zobell|difco 2216"),
    ("anaerobic", r"anaerob|clostrid|thioglycol|rumen|wilkins|chopped meat|pyg"),
    ("minimal",   r"minimal|defined|basal salt|m9|mineral"),
    ("selective", r"selective|macconkey|xld|cetrimide|bile|azide|tellurite"),
    ("blood",     r"blood|columbia|chocolate"),
    ("rich",      r"nutrient|lb |luria|tryptic|tsa|tsb|brain heart|bhi|"
                  r"trypticase|casein|yeast|peptone|r2a|marine broth|mueller"),
]

def classify_medium(name):
    if not isinstance(name, str) or not name.strip():
        return None
    n = name.lower()
    for label, pattern in MEDIA_RULES:
        if re.search(pattern, n):
            return label
    return "other"

def first_medium_class(cell):
    if not isinstance(cell, str):
        return None
    for m in cell.split("|"):
        c = classify_medium(m)
        if c and c != "other":
            return c
    return "other" if cell.strip() else None

def rule(t=""):
    print("\n" + "=" * 68)
    if t: print(t); print("=" * 68)

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "bacdive_phenotypes.csv"
    if not os.path.exists(path):
        sys.exit(f"Fichier introuvable : {path}")

    df = pd.read_csv(path)
    rule("VUE D'ENSEMBLE")
    print(f"  Lignes dans le fichier          {len(df):,}")
    print(f"  Accessions de génome uniques    {df.gca.nunique():,}")
    print(f"  Genres distincts                {df.genus.nunique():,}")
    print(f"  Espèces distinctes              {df.species.nunique():,}")
    dup = len(df) - df.gca.nunique()
    if dup:
        print(f"  ⚠ {dup:,} lignes partagent une accession avec une autre "
              f"(plusieurs souches, même génome de référence)")

    # ── les quatre nombres ───────────────────────────────────────────────────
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
        bar = "█" * int(40 * n / max(1, len(df)))
        print(f"  {name:<13} {n:>7,}  ({n/len(df)*100:5.1f} %)  {bar}")

    n_tasks = sum(m.astype(int) for m in tasks.values())
    rule("COMBIEN DE CONDITIONS PAR ORGANISME")
    for k in range(1, 5):
        n = int((n_tasks == k).sum())
        print(f"  {k} condition{'s' if k > 1 else ' '} renseignée{'s' if k > 1 else ' '}"
              f"   {n:>7,}  ({n/len(df)*100:5.1f} %)")
    print(f"\n  → C'est pourquoi le modèle sera multi-tâche AVEC MASQUE :")
    print(f"    n'utiliser que les organismes complets reviendrait à jeter "
          f"{(1-(n_tasks==4).sum()/len(df))*100:.0f} % des données.")

    # ── détail par condition ─────────────────────────────────────────────────
    rule("TEMPÉRATURE (°C)")
    t = df.temp_opt.fillna((df.temp_min + df.temp_max) / 2).dropna()
    print(f"  n={len(t):,}  médiane={t.median():.1f}  "
          f"intervalle={t.min():.0f}–{t.max():.0f}")
    for lab, lo, hi in [("psychrophile <20", -50, 20), ("mésophile 20–45", 20, 45),
                        ("thermophile 45–70", 45, 70), ("hyperthermophile >70", 70, 200)]:
        n = int(((t >= lo) & (t < hi)).sum())
        print(f"     {lab:<22} {n:>6,}  ({n/len(t)*100:5.1f} %)")

    rule("OXYGÈNE")
    ox = df.oxygen.dropna().value_counts()
    for k, v in ox.items():
        print(f"     {k:<18} {v:>6,}  ({v/ox.sum()*100:5.1f} %)")
    if len(ox):
        print(f"\n  Classe majoritaire = {ox.index[0]} à {ox.iloc[0]/ox.sum()*100:.1f} %.")
        print(f"  Une référence qui prédit toujours cette classe obtient déjà ce score.")
        print(f"  C'est le minimum absolu à battre à l'étape 5.")

    rule("pH")
    ph = df.ph_opt.fillna((df.ph_min + df.ph_max) / 2).dropna()
    if len(ph):
        print(f"  n={len(ph):,}  médiane={ph.median():.1f}  "
              f"intervalle={ph.min():.1f}–{ph.max():.1f}")
        if len(ph) < 2000:
            print(f"  ⚠ Effectif faible : traiter le pH comme une tâche secondaire.")

    rule("MILIEUX DE CULTURE")
    mc = df.medium_class.dropna().value_counts()
    for k, v in mc.items():
        print(f"     {k:<12} {v:>6,}  ({v/mc.sum()*100:5.1f} %)")
    other = df[df.medium_class == "other"]["media"].dropna()
    if len(other):
        print(f"\n  Les 15 noms les plus fréquents non classés — à examiner pour")
        print(f"  affiner les règles de regroupement :")
        names = Counter(m.strip() for cell in other for m in str(cell).split("|"))
        for name, c in names.most_common(15):
            if classify_medium(name) == "other":
                print(f"     {c:>5} ×  {name[:62]}")

    # ── figures ──────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(2, 2, figsize=(9, 6))
    ax[0,0].hist(t, bins=45, color="white", edgecolor="black", linewidth=.7)
    ax[0,0].set_xlabel("Température (°C)"); ax[0,0].set_ylabel("Organismes")
    ax[0,0].set_title("(a) Température", loc="left", fontweight="bold", fontsize=9.5)

    if len(ox):
        ax[0,1].barh(list(ox.index)[::-1], list(ox.values)[::-1],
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

    # ── résumé exportable ────────────────────────────────────────────────────
    pd.DataFrame([{"condition": k, "n": int(v.sum()),
                   "pct": round(v.sum() / len(df) * 100, 1)}
                  for k, v in tasks.items()]).to_csv(
        f"{OUT}/summary_labels.csv", index=False)
    df.to_csv("bacdive_phenotypes_classified.csv", index=False)

    rule("FICHIERS PRODUITS")
    print(f"  {OUT}/summary_labels.csv          les quatre nombres")
    print(f"  {OUT}/fig_labels_overview.png     les quatre distributions")
    print(f"  bacdive_phenotypes_classified.csv  avec la colonne medium_class")
    print("\n  Étape 2 terminée. Communique les quatre nombres avant d'aller plus loin.")

if __name__ == "__main__":
    main()
