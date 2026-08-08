# GrowthLM

**Prédire les conditions de culture bactériennes à partir d'embeddings de modèles
de langage protéique.**

Un modèle lit les protéines d'une bactérie et propose la température, le besoin en
oxygène, le pH et la classe de milieu dans lesquels la cultiver — l'objectif étant
de l'appliquer à des organismes que personne n'a encore fait pousser.

![Pipeline](growthlm_pipeline.png)

---

## Où en est le projet

| Étape | État | Résultat |
|---|---|---|
| 0 · Atelier | terminé | Drive, Colab, dépôt |
| 1 · Collecte des phénotypes | terminé | 9 170 souches, 35 phyla |
| 2 · Exploration des étiquettes | terminé | les quatre nombres, références mesurées |
| 3 · Séquences protéiques | terminé | 5 877 organismes, 687 926 protéines |
| 4 · Encodage par ESM-C | à venir | |
| 5 · Entraînement | à venir | |
| 6 · Contrôles | à venir | |

## Résultat principal

> *À compléter à la fin du projet. Cette section doit contenir le chiffre clé et
> ses limites, avant toute explication technique.*

## La référence à battre, mesurée avant tout modèle

| Prédicteur | Exactitude sur l'oxygène |
|---|---|
| Toujours la classe majoritaire | 52,9 % |
| Classe majoritaire du phylum | **65,7 %** |

Les traits de culture sont fortement structurés phylogénétiquement : connaître le
grand groupe évolutif d'une bactérie permet déjà de deviner son besoin en oxygène
deux fois sur trois. C'est donc 65,7 % que le modèle doit dépasser pour apporter
quelque chose de plus que la taxonomie.

Ce chiffre a été mesuré **avant** d'écrire la moindre ligne de modèle. Construire
ses références après avoir vu son score expose à les choisir faibles.

---

## Pourquoi ce projet

La culturomique échoue le plus souvent non parce qu'un organisme est incultivable,
mais parce qu'on ignore quelles conditions essayer. Prédire *si* un organisme est
cultivable a peu d'intérêt tant qu'on ne sait pas *comment* le cultiver.

## Données

| Source | Usage | Licence |
|---|---|---|
| [BacDive](https://bacdive.dsmz.de/) | phénotypes de culture mesurés au banc **et** taxonomie | CC-BY 4.0 |
| [GTDB R220](https://gtdb.ecogenomic.org/) | séquences des 120 gènes marqueurs universels | CC-BY 4.0 |

### Trois décisions de méthode

**Les prédictions générées par IA sont exclues.** BacDive expose un champ
`Genome-based predictions` rempli par des modèles. L'utiliser comme étiquette
reviendrait à entraîner un modèle sur les sorties d'un autre.

**Une seule source de taxonomie.** Chaque fiche BacDive contient deux
nomenclatures : l'ancienne au premier niveau (`Proteobacteria`) et la moderne dans
le sous-objet `LPSN` (`Pseudomonadota`). LPSN est retenue, car elle coïncide avec
celle de GTDB. Sans cette précaution, un même phylum apparaîtrait sous deux noms —
trois l'étaient effectivement — ce qui aurait vidé de son sens la validation par
exclusion de phylum.

**Les milieux de culture sont regroupés en dix classes**, dont une nommée
`specialised` qui signifie honnêtement « composition non déterminée ». Une version
intermédiaire faisait disparaître cette catégorie en repêchant tout nom contenant
le mot « medium » ; elle a été abandonnée.

## Méthode

1. Encodage des 120 gènes marqueurs universels de GTDB par **ESM-C 600M**
2. Agrégation par moyenne en un vecteur par organisme
3. Tête multi-tâche prédisant conjointement les quatre conditions, avec masque
   par tâche pour exploiter les organismes partiellement étiquetés

**ESM-2 650M** servira de second modèle. Aucun modèle de langage protéique ne
domine sur toutes les tâches, et personne n'a vérifié lequel encode le mieux le
signal lié à la croissance.

## Contrôles prévus

Le point difficile n'est pas d'obtenir un bon score mais de démontrer que le
modèle apprend de la physiologie et non de la taxonomie.

- référence fondée sur les taux de base par phylum
- référence à trois variables triviales : taille du génome, GC, nombre de protéines
- validation par exclusion de phylum entier, AUC en métrique principale
- partage par genre entier — *Streptomyces* pèse à lui seul 572 souches
- robustesse à la fragmentation du génome

## Reproduire

```bash
python 01_harvest_bacdive.py --test                   # essai 30 s
python 01_harvest_bacdive.py --start 1 --end 130000   # collecte (~1 h)
python 02_explore_labels.py bacdive_phenotypes.csv    # description des étiquettes
python 03a_inspect_gtdb.py                            # structure de l'archive GTDB
python 03b_verify_proteins.py                         # présence des protéines
```

Puis `03c_extract_proteins.ipynb` sur Google Colab, l'archive GTDB pesant 5,27 Go.

La collecte s'arrête à l'identifiant 130 000 : au-delà, les fiches BacDive ne
contiennent qu'un nom d'espèce, sans génome ni condition. Vérifié sur l'API.

## Ce qui n'a pas marché

Quinze incidents ont été rencontrés et résolus. Les quatre plus instructifs.

**Un motif de repêchage trop large.** Dans le classement des milieux, les mots
`medium`, `agar` et `broth` avaient été ajoutés comme motifs de secours. Comme
presque tous les noms DSMZ contiennent le mot « medium », la catégorie « non
déterminé » disparaissait entièrement et la classe « riche » gonflait de 37 % à
54 %. Des milieux de composition inconnue se retrouvaient étiquetés sans
justification. Ces motifs ont été retirés.

**Des phyla comptés en double.** Onze souches portaient l'ancienne nomenclature.
`Proteobacteria` et `Pseudomonadota` étaient traités comme deux groupes distincts
alors qu'il s'agit des mêmes bactéries. La validation par exclusion de phylum
aurait retiré un groupe de l'entraînement en y laissant son jumeau, produisant un
score flatteur et faux. Une table de trente correspondances corrige le problème ;
trois phyla étaient effectivement en double.

**Trois pannes réseau successives** pendant la collecte : erreur HTTP 504, puis
lecture interrompue. La cause réelle était le volume — une fiche BacDive pèse
55 Ko, et cent fiches par requête représentaient 5 Mo d'un coup. Les paquets sont
passés à quarante fiches, toute exception déclenche une nouvelle tentative avec
délai doublant, et un lot qui échoue est découpé en deux jusqu'à passer.

**Une collecte poursuivie pour rien.** Au-delà de l'identifiant 120 000, les fiches
BacDive ne contiennent qu'un nom d'espèce, sans génome ni condition — ce sont des
dépôts en lot. Vérifié directement sur l'API, la collecte s'arrête désormais à
130 000, ce qui économise quarante minutes.

Les deux premiers partagent une signature qui les rend dangereux : **aucun message
d'erreur, et un résultat rendu meilleur qu'il n'était.**

## Limites connues

**Couverture de 64 %.** GTDB ne conserve qu'un génome par espèce, celui du
représentant qu'elle désigne. Quand BacDive documente une souche et que GTDB a
retenu une autre souche de la même espèce, les identifiants ne correspondent pas.
5 877 organismes sur 9 170 ont donc été appariés. Les organismes retenus sont
préférentiellement des souches types, ce qui peut introduire un biais de sélection
à documenter.

**Étiquettes issues d'un dépôt, non d'un protocole standardisé.** Les conditions
rapportées par BacDive proviennent de publications hétérogènes, sur un siècle.

## Documentation

[`JOURNAL.md`](JOURNAL.md) consigne les décisions et leurs raisons dans l'ordre où
elles ont été prises, étape par étape.

## Citer les sources

BacDive : Schober et al., *Nucleic Acids Research*, 2025.
GTDB : Parks et al., *Nucleic Acids Research*, 2022.
ESM : Hayes et al., *Science*, 2025.
