#!/usr/bin/env python3
"""
GrowthLM — étape 3a : inspecter l'archive GTDB sans la télécharger en entier.

Une archive .tar.gz se lit séquentiellement. On peut donc ouvrir le flux, lire
les premiers membres pour découvrir l'organisation des fichiers, puis couper la
connexion. Quelques mégaoctets suffisent au lieu de 5,27 Go.

Usage :
    py 03_inspect_gtdb.py
"""
import tarfile, io, sys
from urllib.request import urlopen, Request

URL = ("https://data.gtdb.ecogenomic.org/releases/release220/220.0/"
       "genomic_files_reps/bac120_marker_genes_reps_r220.tar.gz")
N_MEMBRES = 25          # combien d'entrées examiner
N_APERCU  = 1           # combien de fichiers afficher en entier

print("Ouverture du flux (aucun téléchargement complet)...\n")
req = Request(URL, headers={"User-Agent": "GrowthLM/0.3 (research)"})
lus = 0

try:
    with urlopen(req, timeout=120) as flux:
        tar = tarfile.open(fileobj=flux, mode="r|gz")
        print(f"{'#':>3}  {'taille':>12}  nom du fichier")
        print("-" * 78)
        apercus = 0
        for i, membre in enumerate(tar, 1):
            if membre.isdir():
                print(f"{i:>3}  {'<dossier>':>12}  {membre.name}")
            else:
                print(f"{i:>3}  {membre.size:>12,}  {membre.name}")
                # afficher le début du premier vrai fichier rencontré
                if apercus < N_APERCU and membre.size > 0:
                    contenu = tar.extractfile(membre)
                    if contenu:
                        tete = contenu.read(1200).decode("utf-8", "replace")
                        print("\n" + "=" * 78)
                        print(f"APERÇU DE  {membre.name}")
                        print("=" * 78)
                        print(tete)
                        print("=" * 78 + "\n")
                        apercus += 1
            lus = i
            if i >= N_MEMBRES:
                break
except KeyboardInterrupt:
    print("\nInterrompu.")
except Exception as e:
    print(f"\nErreur : {type(e).__name__} — {e}")

print(f"\n{lus} entrées examinées. Connexion fermée.")
print("\nCopie tout cet affichage à Claude : il en déduira comment extraire")
print("les protéines de tes 9 170 souches.")
