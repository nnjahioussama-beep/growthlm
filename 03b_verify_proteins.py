#!/usr/bin/env python3
"""
GrowthLM — étape 3b : confirmer la présence des séquences protéiques.

L'archive bactérienne pèse 5,27 Go. Celle des archées a exactement la même
structure et ne pèse que 93 Mo. On l'inspecte donc à sa place pour savoir
comment les fichiers sont rangés, sans télécharger cinq gigaoctets.

Résultat obtenu : le dossier faa/ existe, contient des séquences d'acides
aminés, et représente 26 % de l'archive — soit environ 1,4 Go de protéines.

Usage :  python 03b_verify_proteins.py
"""
import tarfile, collections
from urllib.request import urlopen, Request

URL = ("https://data.gtdb.ecogenomic.org/releases/release220/220.0/"
       "genomic_files_reps/ar53_marker_genes_reps_r220.tar.gz")

print("Lecture de l'archive des archées (93 Mo, même structure)...\n")
req = Request(URL, headers={"User-Agent": "GrowthLM/0.3 (research)"})

dossiers = collections.Counter()
tailles  = collections.Counter()
exemples = {}
apercu_faa = None

with urlopen(req, timeout=180) as flux:
    tar = tarfile.open(fileobj=flux, mode="r|gz")
    for m in tar:
        if m.isdir():
            continue
        bout = m.name.split("/")
        dossier = bout[1] if len(bout) > 2 else "(racine)"
        dossiers[dossier] += 1
        tailles[dossier] += m.size
        exemples.setdefault(dossier, m.name)
        if apercu_faa is None and dossier == "faa":
            f = tar.extractfile(m)
            if f:
                apercu_faa = (m.name, f.read(700).decode("utf-8", "replace"))

print(f"{'dossier':<12} {'fichiers':>9} {'taille totale':>16}   exemple")
print("-" * 92)
for d in sorted(dossiers):
    print(f"{d:<12} {dossiers[d]:>9} {tailles[d]:>16,}   {exemples[d]}")

if apercu_faa:
    nom, tete = apercu_faa
    print("\n" + "=" * 92)
    print(f"APERÇU PROTÉIQUE  {nom}")
    print("=" * 92)
    print(tete)
    print("=" * 92)
    print("\nSi les séquences ci-dessus contiennent des lettres autres que A, C, G")
    print("et T, ce sont bien des acides aminés — donc l'entrée attendue par ESM-C.")
else:
    print("\nAucun dossier faa trouvé. Les protéines devront être obtenues autrement.")

total = sum(tailles.values())
print(f"\nTotal décompressé (archées) : {total/1e6:.0f} Mo")
if 'faa' in tailles:
    part = tailles['faa'] / total
    print(f"Part des protéines : {part*100:.0f} %")
    print(f"Estimation pour les bactéries : environ {5.27*part:.1f} Go de protéines")
    print("sur les 5,27 Go de l'archive complète.")
