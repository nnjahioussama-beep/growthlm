#!/usr/bin/env python3
"""
GrowthLM — étape 1 : collecte des phénotypes de culture depuis BacDive.

L'API v2 est ouverte depuis février 2026 (aucune inscription). On récupère
pour chaque souche : température, tolérance à l'oxygène, pH, milieu de culture,
et surtout l'accession INSDC du génome, qui sert de clé de jointure vers GTDB.

Usage :
    python 01_harvest_bacdive.py --start 1 --end 200000 --out bacdive_phenotypes.csv
    python 01_harvest_bacdive.py --resume          # reprend où il s'est arrêté

Sortie : un CSV, une ligne par souche exploitable.
Licence des données : CC-BY 4.0 (DSMZ). Citer Schober et al., NAR 2025.
"""
import argparse, json, os, sys, time, csv
from urllib.request import urlopen, Request
from urllib.error import HTTPError, URLError

API = "https://api.bacdive.dsmz.de/v2/fetch/{}"
BATCH = 40             # l'API accepte 100, mais une fiche pèse ~55 Ko :
                       # 100 fiches = 5 Mo, ce qui coupe souvent. 40 = ~2 Mo.
PAUSE = 0.35           # politesse : ~3 requêtes/s

# ── extraction ───────────────────────────────────────────────────────────────
def _aslist(x):
    if x is None: return []
    return x if isinstance(x, list) else [x]

def parse_temperature(cgc):
    """Retourne (temp_optimale, temp_min, temp_max) en °C."""
    temps, opt = [], None
    for e in _aslist(cgc.get("culture temp")):
        if str(e.get("growth", "")).lower() not in ("positive", "yes", ""):
            continue
        raw = e.get("temperature")
        if raw is None: continue
        for part in str(raw).replace("–", "-").split("-"):
            try: temps.append(float(part.strip()))
            except ValueError: pass
        if str(e.get("type", "")).lower() == "optimum" and temps:
            opt = temps[-1]
    if not temps: return (None, None, None)
    return (opt, min(temps), max(temps))

def parse_ph(cgc):
    vals, opt = [], None
    for e in _aslist(cgc.get("culture pH")):
        raw = e.get("pH")
        if raw is None: continue
        for part in str(raw).replace("–", "-").split("-"):
            try: vals.append(float(part.strip()))
            except ValueError: pass
        if str(e.get("type", "")).lower() == "optimum" and vals:
            opt = vals[-1]
    if not vals: return (None, None, None)
    return (opt, min(vals), max(vals))

def parse_oxygen(phys):
    """Normalise vers 5 classes."""
    MAP = {
        "aerobe": "aerobe", "obligate aerobe": "aerobe",
        "anaerobe": "anaerobe", "obligate anaerobe": "anaerobe",
        "facultative anaerobe": "facultative", "facultative aerobe": "facultative",
        "microaerophile": "microaerophile", "microaerotolerant": "microaerophile",
        "aerotolerant": "aerotolerant",
    }
    for e in _aslist(phys.get("oxygen tolerance")):
        v = str(e.get("oxygen tolerance", "")).strip().lower()
        if v in MAP: return MAP[v]
    return None

def parse_media(cgc, limit=4):
    out = []
    for e in _aslist(cgc.get("culture medium")):
        if str(e.get("growth", "")).lower() in ("no", "negative"): continue
        n = e.get("name")
        if n and n not in out: out.append(n)
    return "|".join(out[:limit]) if out else None

def parse_genome(seqinfo):
    """Accession INSDC (GCA_...) : clé de jointure vers GTDB."""
    best = None
    for e in _aslist(seqinfo.get("Genome sequences")):
        acc = e.get("INSDC accession")
        if not acc: continue
        lvl = str(e.get("assembly level", "")).lower()
        if lvl == "complete": return acc, lvl
        if best is None: best = (acc, lvl)
    return best if best else (None, None)

def parse_taxonomy(name):
    """
    Taxonomie complète, telle que BacDive la fournit.

    On la capture ici, à la source, plutôt que de la reconstituer plus tard
    depuis GTDB. Raison : GTDB emploie une nomenclature différente
    (Proteobacteria chez BacDive = Pseudomonadota chez GTDB). Mélanger les deux
    créerait des phyla en double, ce qui fausserait la référence base-rate et,
    plus grave, viderait de son sens la validation par exclusion de phylum :
    on croirait retirer un groupe de l'entraînement alors que son jumeau y
    resterait. Une seule source de taxonomie, du début à la fin.

    Détail important : BacDive contient DEUX taxonomies dans chaque fiche.
    Au premier niveau figure l'ancienne nomenclature (« Actinobacteria »), et
    dans le sous-objet LPSN la nomenclature moderne (« Actinomycetota »), qui
    est celle qu'emploie aussi GTDB. On privilégie donc LPSN : les noms
    coïncident alors avec ceux de GTDB, et le risque de doublons disparaît.
    """
    lpsn = name.get("LPSN") or {}
    if not isinstance(lpsn, dict):
        lpsn = {}
    def pick(field):
        return lpsn.get(field) or name.get(field)
    return {
        "domain": pick("domain"),
        "phylum": pick("phylum"),
        "class":  pick("class"),
        "order":  pick("order"),
        "family": pick("family"),
        "taxonomy_source": "LPSN" if lpsn.get("phylum") else "BacDive",
    }


def parse_strain(rec):
    gen  = rec.get("General", {}) or {}
    name = rec.get("Name and taxonomic classification", {}) or {}
    cgc  = rec.get("Culture and growth conditions", {}) or {}
    phys = rec.get("Physiology and metabolism", {}) or {}
    seq  = rec.get("Sequence information", {}) or {}

    acc, lvl = parse_genome(seq)
    t_opt, t_min, t_max = parse_temperature(cgc)
    p_opt, p_min, p_max = parse_ph(cgc)

    tax = parse_taxonomy(name)
    return dict(
        bacdive_id = gen.get("BacDive-ID"),
        species    = name.get("species"),
        genus      = name.get("genus"),
        strain     = name.get("strain designation"),
        domain     = tax["domain"],
        phylum     = tax["phylum"],
        klass      = tax["class"],
        order      = tax["order"],
        family     = tax["family"],
        taxonomy_source = tax["taxonomy_source"],
        # Une souche type est la référence officielle de son espèce. GTDB les
        # choisit préférentiellement comme représentantes, donc cette colonne
        # prédit la présence de l'organisme dans le fichier de marqueurs allégé
        # qu'on téléchargera à l'étape 4.
        type_strain = str(name.get("type strain", "")).lower() == "yes",
        gca        = acc,
        assembly_level = lvl,
        temp_opt = t_opt, temp_min = t_min, temp_max = t_max,
        ph_opt   = p_opt, ph_min   = p_min, ph_max   = p_max,
        oxygen   = parse_oxygen(phys),
        media    = parse_media(cgc),
        gram     = (rec.get("Morphology", {}) or {}).get("cell morphology", {}).get("gram stain")
                   if isinstance((rec.get("Morphology", {}) or {}).get("cell morphology"), dict) else None,
    )

def is_usable(row):
    """Garde une souche si elle a un génome ET au moins un phénotype."""
    if not row.get("gca"): return False
    return any(row.get(k) is not None for k in
               ("temp_opt","temp_min","oxygen","ph_opt","ph_min","media"))

# ── requêtes ────────────────────────────────────────────────────────────────
def normalise(payload):
    """L'API renvoie parfois une liste de souches, parfois un dict indexé par ID."""
    res = payload.get("results", payload) if isinstance(payload, dict) else payload
    if isinstance(res, dict):
        res = list(res.values())
    if not isinstance(res, list):
        return []
    return [r for r in res if isinstance(r, dict)]


# Codes qui justifient une nouvelle tentative : le serveur est occupé ou lent,
# pas en faute. 504 = Gateway Time-out, très fréquent sur les API publiques.
RETRIABLE = {408, 429, 500, 502, 503, 504, 507, 509, 520, 521, 522, 523, 524}


def fetch(ids, retries=3):
    """Interroge l'API. Retourne None si l'échec persiste après tous les essais."""
    url = API.format(";".join(str(i) for i in ids))
    for attempt in range(retries):
        try:
            req = Request(url, headers={"Accept": "application/json",
                                        "User-Agent": "GrowthLM/0.2 (research)"})
            with urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode())
        except HTTPError as e:
            if e.code == 404:
                return {"results": []}
            if e.code not in RETRIABLE:
                print(f"\n  HTTP {e.code} inattendu sur {ids[0]}-{ids[-1]}, lot ignoré.")
                return None
            wait = min(90, 4 * (2 ** attempt))
            print(f"\n  serveur occupé (HTTP {e.code}) — nouvelle tentative "
                  f"dans {wait}s  [{attempt+1}/{retries}]")
            time.sleep(wait)
        except Exception as e:
            # Filet large et assumé : réponse tronquée (IncompleteRead), connexion
            # fermée, DNS momentanément muet, JSON illisible... Sur une collecte
            # de plusieurs milliers de requêtes, tout finit par arriver une fois.
            wait = min(60, 4 * (2 ** attempt))
            print(f"\n  {type(e).__name__} — nouvelle tentative dans {wait}s "
                  f"[{attempt+1}/{retries}]")
            time.sleep(wait)
    return None


def fetch_batch(ids):
    """
    Récupère un lot. Si le serveur refuse obstinément, on coupe le lot en deux
    et on réessaie chaque moitié : un lot de 100 peut être trop lourd alors
    qu'un lot de 25 passe sans problème.

    Retourne (souches, identifiants_definitivement_perdus).
    """
    payload = fetch(ids)
    if payload is not None:
        return normalise(payload), []
    if len(ids) <= 4:
        return [], list(ids)
    mid = len(ids) // 2
    print(f"\n  lot {ids[0]}-{ids[-1]} découpé en deux")
    left, lost_l = fetch_batch(ids[:mid])
    right, lost_r = fetch_batch(ids[mid:])
    return left + right, lost_l + lost_r


FIELDS = ["bacdive_id","domain","phylum","klass","order","family","genus",
          "species","strain","type_strain","taxonomy_source","gca","assembly_level",
          "temp_opt","temp_min","temp_max","ph_opt","ph_min","ph_max",
          "oxygen","media","gram"]

def main():
    global BATCH
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", type=int, default=1)
    ap.add_argument("--end",   type=int, default=200000)
    ap.add_argument("--out",   default="bacdive_phenotypes.csv")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--batch", type=int, default=BATCH,
                    help=f"fiches par requête (défaut {BATCH} ; baisser si coupures)")
    ap.add_argument("--test", action="store_true",
                    help="essai rapide sur 300 identifiants, affiche un échantillon")
    a = ap.parse_args()
    BATCH = max(1, a.batch)

    if a.test:
        print("Mode test : 300 identifiants, aucun fichier écrit.\n")
        kept = []
        for lo in (24400, 24500, 24600):
            for rec in normalise(fetch(list(range(lo, lo + 100)))):
                row = parse_strain(rec)
                if is_usable(row): kept.append(row)
            time.sleep(PAUSE)
        print(f"{len(kept)} souches exploitables trouvées.\n")
        for row in kept[:3]:
            print(f"  BacDive {row['bacdive_id']} — {row['species']} {row['strain'] or ''}")
            print(f"     taxonomie {row['phylum']} > {row['klass']} > {row['family']}")
            print(f"     souche type {'oui' if row['type_strain'] else 'non'}")
            print(f"     génome    {row['gca']} ({row['assembly_level']})")
            print(f"     température {row['temp_min']}–{row['temp_max']} °C  (optimum {row['temp_opt']})")
            print(f"     oxygène   {row['oxygen']}")
            print(f"     pH        {row['ph_min']}–{row['ph_max']}")
            print(f"     milieu    {(row['media'] or '')[:70]}")
            print()
        if kept:
            print("Tout fonctionne. Lance maintenant la collecte complète.")
        else:
            print("Aucune souche retenue — vérifie ta connexion et réessaie.")
        return

    start = a.start
    mode  = "w"
    if a.resume and os.path.exists(a.out):
        with open(a.out, encoding="utf-8") as f:
            rd = csv.DictReader(f)
            existing = rd.fieldnames or []
            if existing != FIELDS:
                print("\n  ERREUR : le fichier existant n'a pas les mêmes colonnes que")
                print("  la version actuelle du script. Continuer produirait un fichier")
                print("  incohérent, avec des lignes décalées.\n")
                print(f"  Colonnes du fichier : {len(existing)}")
                print(f"  Colonnes attendues  : {len(FIELDS)}")
                manquantes = [c for c in FIELDS if c not in existing]
                if manquantes:
                    print(f"  Absentes du fichier : {', '.join(manquantes)}")
                print("\n  Renomme ou supprime le fichier, puis relance sans --resume.")
                sys.exit(1)
            done = [int(r["bacdive_id"]) for r in rd if r["bacdive_id"]]
        if done:
            start = max(done) + 1
            mode  = "a"
            print(f"Reprise à l'ID {start:,} ({len(done):,} souches déjà collectées)")

    f = open(a.out, mode, newline="", encoding="utf-8")
    w = csv.DictWriter(f, fieldnames=FIELDS)
    if mode == "w": w.writeheader()

    kept = seen = 0
    lost = []
    t0 = time.time()
    try:
        for lo in range(start, a.end + 1, BATCH):
            ids = list(range(lo, min(lo + BATCH, a.end + 1)))
            records, failed = fetch_batch(ids)
            lost.extend(failed)
            for rec in records:
                seen += 1
                row = parse_strain(rec)
                if is_usable(row):
                    w.writerow({k: row.get(k) for k in FIELDS}); kept += 1
            f.flush()
            el = time.time() - t0
            msg = (f"\rID {ids[-1]:>7,} | vues {seen:>6,} | retenues {kept:>6,} "
                   f"| {el/60:5.1f} min")
            if lost: msg += f" | perdus {len(lost):,}"
            print(msg + "   ", end="", flush=True)
            time.sleep(PAUSE)
    except KeyboardInterrupt:
        print("\n\nInterrompu au clavier — le fichier est intact.")
        print("Relance avec --resume pour continuer.")
    finally:
        f.close()
        if lost:
            with open("identifiants_perdus.txt", "w") as g:
                g.write("\n".join(str(i) for i in lost))

    print(f"\n\nTerminé : {kept:,} souches exploitables sur {seen:,} examinées.")
    print(f"Fichier : {a.out}")
    if lost:
        print(f"{len(lost):,} identifiants n'ont pas pu être récupérés "
              f"(voir identifiants_perdus.txt).")
        print("Sans importance s'ils sont peu nombreux ; sinon relance plus tard.")
    print("Chaque ligne possède une accession GCA et au moins un phénotype de culture.")

if __name__ == "__main__":
    main()
