# GrowthLM

**Prédire les conditions de culture bactériennes à partir d'embeddings de modèles de langage protéique.**

Un modèle lit les protéines d'une bactérie et propose la température, le besoin en
oxygène, le pH et la classe de milieu dans lesquels la cultiver — l'objectif étant
de l'appliquer à des organismes que personne n'a encore fait pousser.

---

## Résultat principal

> *À compléter à la fin du projet. Cette section doit contenir le chiffre clé et
> ses limites, avant toute explication technique. C'est la première chose que
> quelqu'un lira.*

## Ce que le projet montre — et ne montre pas

> *À compléter. Être explicite sur les limites vaut mieux que de les taire.*

---

## Pourquoi ce projet

La culturomique échoue le plus souvent non parce qu'un organisme est incultivable,
mais parce qu'on ignore quelles conditions essayer. Prédire *si* un organisme est
cultivable a peu d'intérêt tant qu'on ne sait pas *comment* le cultiver.

## Données

| Source | Usage | Licence |
|---|---|---|
| [BacDive](https://bacdive.dsmz.de/) | phénotypes de culture mesurés au banc | CC-BY 4.0 |
| [GTDB R220](https://gtdb.ecogenomic.org/) | taxonomie, qualité des génomes, 120 gènes marqueurs | CC-BY 4.0 |

Les champs `Genome-based predictions` de BacDive, générés par IA, sont **exclus**
des étiquettes : les utiliser reviendrait à entraîner un modèle sur les sorties
d'un autre modèle.

## Méthode

1. Encodage des 120 gènes marqueurs universels de GTDB par ESM-C
2. Agrégation en un vecteur par organisme
3. Tête multi-tâche prédisant conjointement les quatre conditions, avec masque
   par tâche pour exploiter les organismes partiellement étiquetés

## Contrôles

Le point difficile n'est pas d'obtenir un bon score mais de démontrer que le modèle
apprend de la physiologie et non de la taxonomie.

- référence fondée sur les taux de base par phylum
- référence à trois variables triviales : taille du génome, GC, nombre de protéines
- validation par exclusion de phylum entier, AUC en métrique principale
- robustesse à la fragmentation du génome

## Reproduire

```bash
python 01_harvest_bacdive.py --test          # essai 30 s
python 01_harvest_bacdive.py --start 1 --end 200000
```

## Ce qui n'a pas marché

> *À compléter au fil du projet. Section rare et immédiatement crédible.*

## Citer les sources

BacDive : Schober et al., *Nucleic Acids Research*, 2025.
GTDB : Parks et al., *Nucleic Acids Research*, 2022.
ESM : Hayes et al., *Science*, 2025.
