# GrowthLM — journal de projet

Les décisions et leurs raisons, dans l'ordre où elles ont été prises.
À compléter au fil des étapes.

---

## Étape 0 — Atelier · terminée

Dépôt GitHub pour le code, dossier Google Drive pour les données, carnet Colab
pour les calculs. Le test de persistance a été passé avec succès : un fichier
écrit depuis Colab survit à un redémarrage de session.

**Règle adoptée :** le code va sur GitHub, les données vont sur Drive. Jamais
l'inverse.

---

## Étape 1 — Collecte des phénotypes · terminée

**Source :** API BacDive v2, ouverte sans inscription depuis février 2026.

**Résultat :** 9 170 souches exploitables sur 53 142 fiches examinées, en 53 min.
Une souche est retenue si elle possède une accession de génome **et** au moins
une condition de culture mesurée.

### Décisions

**Arrêt à l'identifiant 130 000.** Vérifié directement sur l'API : au-delà de
120 000, les fiches ne contiennent qu'un nom d'espèce, sans génome ni condition.
Ce sont des dépôts en lot d'une collection allemande. Aller jusqu'à 200 000
coûterait 40 minutes pour zéro donnée.

**Exclusion du champ `Genome-based predictions`.** BacDive expose des valeurs
générées par des modèles d'IA. Les utiliser comme étiquettes reviendrait à
entraîner un modèle sur les sorties d'un autre. Le collecteur ne les demande pas.

**Taxonomie prise chez BacDive, pas chez GTDB.** BacDive fournit domaine, phylum,
classe, ordre et famille. GTDB ne servira donc qu'aux séquences protéiques.
Une seule source de taxonomie, du début à la fin.

**Nomenclature LPSN retenue.** Chaque fiche BacDive contient deux taxonomies :
l'ancienne au premier niveau (`Proteobacteria`) et la moderne dans le sous-objet
`LPSN` (`Pseudomonadota`). LPSN coïncide avec celle de GTDB, ce qui supprime tout
risque de doublon. La colonne `taxonomy_source` trace le choix pour chaque ligne.

### Problèmes rencontrés

Trois pannes réseau successives ont fait tomber le script : erreur HTTP 504, puis
`IncompleteRead`. Corrections apportées — toute exception pendant une requête
déclenche une nouvelle tentative avec délai doublant, un lot qui échoue est
découpé en deux jusqu'à passer, et la taille de lot est descendue de 100 à 40
fiches. Une fiche BacDive pèse environ 55 Ko : 100 fiches représentaient 5 Mo par
requête, ce que les connexions grand public supportent mal.

---

## Étape 2 — Exploration des étiquettes · terminée

### Les quatre nombres

| Condition | Effectif | Couverture |
|---|---|---|
| Température | 9 158 | 99,9 % |
| Milieu | 9 063 | 98,8 % |
| Oxygène | 6 527 | 71,2 % |
| pH | 2 519 | 27,5 % |

Seuls 25,4 % des organismes ont les quatre conditions renseignées. Le modèle sera
donc **multi-tâche avec masque** : chaque organisme ne contribuera qu'aux
conditions qu'il documente. N'utiliser que les organismes complets reviendrait à
jeter 75 % des données.

### La référence à battre

| Prédicteur | Exactitude sur l'oxygène |
|---|---|
| Toujours la classe majoritaire | 52,9 % |
| Classe majoritaire du phylum | **65,7 %** |

C'est 65,7 % qu'il faut dépasser, pas 52,9 %. En dessous, le modèle n'apporte
rien de plus que la taxonomie. Valeur optimiste, calculée sans jeu de test
séparé ; l'étape 5 la recalculera proprement.

### Structure des données

35 phyla après harmonisation — trois étaient comptés en double sous
l'ancienne et la nouvelle nomenclature. 489 familles, 1 998 genres. 87,1 % de
souches types — bon présage pour
l'étape 3, GTDB les choisissant préférentiellement comme représentantes.

*Streptomyces* pèse 572 souches à lui seul, et les dix genres les plus fournis
18,2 % du total. Un partage aléatoire mettrait des souches du même genre des deux
côtés et gonflerait le score : d'où le partage par genre entier prévu à
l'étape 7.

La température est très déséquilibrée — 90,8 % de mésophiles entre 20 et 45 °C,
médiane à 30 °C. Ce modèle devra donc être jugé sur son erreur moyenne comparée
à un prédicteur constant à 30 °C, pas sur une corrélation flatteuse.

### Classes de milieux — résultat final

| Classe | Effectif | Part |
|---|---|---|
| rich | 3 302 | 36,4 % |
| actino | 1 336 | 14,7 % |
| specialised | 1 229 | 13,6 % |
| marine | 1 006 | 11,1 % |
| anaerobic | 876 | 9,7 % |
| blood | 793 | 8,7 % |
| selective | 214 | 2,4 % |
| halophilic | 163 | 1,8 % |
| phototroph | 77 | 0,8 % |
| defined | 67 | 0,7 % |

Dix classes. `specialised` regroupe les milieux nommés d'après un genre unique —
*Sulfolobus*, *Haemophilus*, *Pelotomaculum* — chacun apparaissant moins de
cinquante fois. Cette catégorie n'est pas un échec de rangement : elle signifie
que l'organisme exige une recette faite sur mesure, ce qui est en soi une
information expérimentale utile.

**Décision d'arrêt.** Continuer à écrire des règles pour cette queue reviendrait
à traiter des centaines de cas particuliers, avec un arbitraire croissant et un
gain marginal.

**Un piège évité en chemin.** Une version intermédiaire incluait `medium`, `agar`
et `broth` comme motifs de repêchage dans la classe « riche ». Comme presque tous
les noms DSMZ contiennent le mot « medium », `specialised` disparaissait
entièrement et « riche » gonflait à 53,6 %. Des milieux de composition inconnue
se trouvaient ainsi étiquetés à tort. Ces motifs ont été retirés : une catégorie
qui dit « non déterminé » vaut mieux qu'une étiquette inventée.

### Corrections apportées après le premier passage

**Harmonisation des phyla.** Onze souches portaient l'ancienne nomenclature. Une
table de trente correspondances les ramène à la moderne. Sans cela, un même
phylum apparaîtrait sous deux noms, ce qui viderait de son sens la validation par
exclusion de phylum de l'étape 8.

**Classes de milieux revues.** 36,7 % des milieux tombaient dans « autre »,
dominés par GYM et les milieux ISP — des milieux pour actinomycètes, conséquence
de la surreprésentation de *Streptomyces*. Ajout des catégories `actino` et
`halophilic` ; ISP 3, 4 et 5 classés en `defined` car ce sont des milieux pauvres
destinés à la sporulation, non à la croissance rapide. Huit classes au total.

---

## État au terme de l'étape 2

Le jeu de données est prêt côté étiquettes. Il reste à obtenir les entrées,
c'est-à-dire les protéines.

## Étape 3 — Séquences protéiques · terminée

L'ancienne étape « jointure vers GTDB pour la taxonomie » a été supprimée :
BacDive la fournit déjà.

Les 120 gènes marqueurs universels ont été extraits de
`bac120_marker_genes_reps_r220.tar.gz` — **5,27 Go**, traité sur Colab.

### Résultat

**5 877 organismes appariés sur 9 170 (64,1 %)**, pour un total de 687 926
protéines.

La qualité est remarquable : la bactérie médiane possède 118 de ses 120 marqueurs,
le minimum observé est 59, et aucune ne descend sous 50. Il n'y a donc aucun
organisme trop fragmentaire pour être utilisable.

### Pourquoi 64 % et non 87 %

GTDB ne conserve qu'un seul génome par espèce, celui du représentant qu'elle
désigne. Les 9 170 souches de BacDive couvrent 8 157 espèces. Lorsque BacDive
documente la souche *X* d'une espèce et que GTDB a retenu la souche *Y* de la même
espèce comme représentante, les identifiants ne correspondent pas.

Ce n'est donc pas une absence de données mais un décalage de choix de souche.

**Décision : avancer avec 5 877 organismes.** Le jeu est plus grand que celui de
plusieurs études publiées sur des questions comparables, et d'une propreté rare.
Récupérer les manquants supposerait de chercher le représentant de chaque espèce,
ce qui remonterait probablement vers 85 % au prix d'une nuance à documenter — les
protéines proviendraient d'une souche cousine, non de celle exacte. Cette option
reste ouverte si le volume devient limitant.

**Limite à consigner :** les organismes retenus sont préférentiellement des souches
types, ce qui peut introduire un biais de sélection.
### Structure de l'archive, vérifiée par lecture en flux

L'archive est organisée **par marqueur**, pas par génome :

```
bac120_marker_genes_reps_r220/
    fna/PF00380.20.fna      42 Mo
    fna/TIGR00006.fna       93 Mo
    ...
```

Un fichier par gène, contenant tous les génomes. Reconstituer les 120 protéines
d'une bactérie demandera donc d'ouvrir les 120 fichiers et d'y prélever une
séquence.

### Le piège des accessions

GTDB écrit `>RS_GCF_001077535.1`, BacDive donne `GCA_900142765`. Trois
différences : un préfixe `RS_` ou `GB_` selon la base d'origine, `GCF` au lieu de
`GCA`, et un numéro de version. Ce sont pourtant les mêmes assemblages — seule la
partie numérique compte. Sans nettoyage des deux côtés, la jointure échouerait
totalement et donnerait l'impression qu'aucun organisme n'est présent.

---

## Choix du modèle

**ESM-C 600M** comme modèle principal. Une étude de *Scientific Reports* portant
exactement sur ce cas d'usage — embeddings figés, moyennés, suivis d'une petite
tête — conclut qu'il offre le meilleur équilibre entre performance et coût.
Réserve : ses poids sont sous licence recherche non commerciale.

**ESM-2 650M** comme second modèle, sous licence MIT et le plus benchmarké du
domaine. Les comparer donnera un résultat supplémentaire à coût quasi nul, le
code d'encodage étant identique.

Les modèles génératifs de type ProtGPT servent à **créer** des protéines, pas à
les résumer en vecteurs. Ils ne conviennent pas ici.
