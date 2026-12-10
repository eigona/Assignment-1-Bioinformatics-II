"""
ppi_data.py
Assignment 1, Task 1: get the data from STRING and UniProt, and keep it on disk.

Every web response is saved as a JSON file under data/<SEED>/raw/ together with the
date it was retrieved. If the file already exists it is read instead of asking the
server again, so after the first run the app works without network access.

  retrieve_ppi_string(target_protein)  partners of the seed in STRING, score >= 0.7
  retrieve_family(gene)                reviewed UniProt sequences of one gene in 8 species
  select_partners(partners, seed)      first 20 partners that pass the Task 1.2 rule
  retrieve_network(genes)              STRING interactions among the 21 proteins
  retrieve_dataset(seed)               all of the above, saved as data/<SEED>/dataset.json

Run from the command line:   python ppi_data.py CASP3
"""

import json
import sys
import time
from datetime import date
from io import StringIO
from pathlib import Path

import pandas as pd
import requests

STRING_API = "https://string-db.org/api/json/"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
CALLER_IDENTITY = "secb3103_conservation_app"

HUMAN_TAXON = 9606
SCORE_CUTOFF = 0.7                 # STRING "high confidence"
N_PARTNERS = 20
MAX_HUMAN_LENGTH = 1000
MIN_SPECIES = 3
PARTNER_LIMIT = 500                # ask STRING for enough partners to find 20 that pass

SPECIES = {                        # NCBI taxonomy id -> name used in the app
    9606: "Human",
    10090: "Mouse",
    10116: "Rat",
    9913: "Bovine",
    9031: "Chicken",
    8355: "African clawed frog",
    7955: "Zebrafish",
    7227: "Fruit fly",
}

DATA_DIR = Path(__file__).resolve().parent / "data"
_last_request_time = [0.0]


# --------------------------------------------------------------------------------------
# Cached web requests
# --------------------------------------------------------------------------------------
def _wait_politely():
    """STRING asks for one second between requests; we do the same for UniProt."""
    elapsed = time.time() - _last_request_time[0]
    if elapsed < 1.0:
        time.sleep(1.0 - elapsed)
    _last_request_time[0] = time.time()


def cached_request(cache_file, url, params, method="GET"):
    """Return {'retrieved', 'url', 'params', 'body'}, from disk if saved, else from the web."""
    cache_file = Path(cache_file)
    if cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))

    _wait_politely()
    if method == "POST":
        response = requests.post(url, data=params, timeout=60)
    else:
        response = requests.get(url, params=params, timeout=60)
    response.raise_for_status()

    record = {
        "retrieved": date.today().isoformat(),
        "url": url,
        "params": params,
        "body": response.text,
    }
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(record, indent=1), encoding="utf-8")
    return record


def _raw_dir(seed, data_dir):
    return Path(data_dir) / seed.upper() / "raw"


# --------------------------------------------------------------------------------------
# 1.1  STRING interaction partners
# --------------------------------------------------------------------------------------
def retrieve_ppi_string(target_protein, data_dir=DATA_DIR, limit=PARTNER_LIMIT):
    """Human interaction partners of `target_protein` in STRING with combined score >= 0.7,
    highest score first (ties keep the order STRING returns)."""
    params = {
        "identifiers": target_protein,
        "species": HUMAN_TAXON,
        "required_score": int(SCORE_CUTOFF * 1000),
        "limit": limit,
        "caller_identity": CALLER_IDENTITY,
    }
    record = cached_request(
        _raw_dir(target_protein, data_dir) / "string_partners.json",
        STRING_API + "interaction_partners", params,
    )
    df = pd.DataFrame(json.loads(record["body"]))
    if df.empty:
        raise ValueError(f"STRING returned no partners for '{target_protein}'.")
    df = df[df["score"] >= SCORE_CUTOFF]
    df = df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)
    df.attrs["retrieved"] = record["retrieved"]
    return df


# --------------------------------------------------------------------------------------
# 1.2 / 1.3  UniProt families
# --------------------------------------------------------------------------------------
def _same_gene(primary_name, gene):
    """Same gene name, ignoring case. Frog (Xenopus laevis) genes come in two copies
    named e.g. casp3.L and casp3.S, so the .L / .S ending is ignored."""
    name = str(primary_name).strip().upper()
    for suffix in (".L", ".S"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name == gene.upper()


def retrieve_family(gene, seed, data_dir=DATA_DIR):
    """Reviewed (Swiss-Prot) UniProt entries with this gene name in the 8 species.

    Returns a DataFrame with one row per species: species, taxon, accession, entry,
    gene, length, sequence. If a species has several matches, the exact name wins
    (then the .L copy), then the lowest accession.
    """
    organisms = " OR ".join(f"organism_id:{t}" for t in SPECIES)
    params = {
        "query": f'(gene_exact:"{gene}") AND (reviewed:true) AND ({organisms})',
        "fields": "accession,id,gene_primary,organism_id,length,sequence",
        "format": "tsv",
        "size": 500,
    }
    safe_name = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in gene)
    record = cached_request(
        _raw_dir(seed, data_dir) / "uniprot" / f"{safe_name}.json", UNIPROT_SEARCH, params,
    )
    columns = ["accession", "entry", "gene", "taxon", "length", "sequence"]
    body = record["body"].strip()
    if not body or len(body.splitlines()) < 2:
        return pd.DataFrame(columns=["species"] + columns)

    df = pd.read_csv(StringIO(body), sep="\t", dtype=str)
    df.columns = columns
    df["taxon"] = df["taxon"].astype(int)
    df["length"] = df["length"].astype(int)
    df = df[df["taxon"].isin(SPECIES) & df["gene"].apply(lambda g: _same_gene(g, gene))].copy()
    df["exact"] = df["gene"].str.upper() == gene.upper()
    df["copy_l"] = df["gene"].str.upper().str.endswith(".L")
    df = df.sort_values(["taxon", "exact", "copy_l", "accession"], ascending=[True, False, False, True])
    df = df.drop_duplicates("taxon")
    df["species"] = df["taxon"].map(SPECIES)
    order = {t: i for i, t in enumerate(SPECIES)}            # human first, fly last
    df = df.sort_values("taxon", key=lambda s: s.map(order))
    df.attrs["retrieved"] = record["retrieved"]
    return df[["species"] + columns].reset_index(drop=True)


def check_family(family):
    """Apply the Task 1.2 rule. Returns (passes, reason)."""
    n_species = len(family)
    human = family[family["taxon"] == HUMAN_TAXON]
    if human.empty:
        return False, "no reviewed human entry"
    human_len = int(human["length"].iloc[0])
    if human_len > MAX_HUMAN_LENGTH:
        return False, f"human sequence too long ({human_len} > {MAX_HUMAN_LENGTH})"
    if n_species < MIN_SPECIES:
        return False, f"only {n_species} species (need {MIN_SPECIES})"
    return True, f"kept ({n_species} species)"


def select_partners(partners, seed, data_dir=DATA_DIR, progress=None):
    """Go down the STRING list and keep the first 20 partners that pass the rule.

    Returns (kept_genes, families, log) where log lists every partner checked and why
    it was kept or skipped.
    """
    kept, families, log, seen = [], {}, [], set()
    for row in partners.itertuples(index=False):
        gene = row.preferredName_B
        if gene in seen or gene.upper() == seed.upper():
            continue
        seen.add(gene)
        if progress:
            progress(f"UniProt: checking {gene} ({len(kept)}/{N_PARTNERS} kept so far)")
        family = retrieve_family(gene, seed, data_dir)
        ok, reason = check_family(family)
        log.append({"Rank in STRING": len(seen), "Gene": gene, "STRING score": float(row.score),
                    "Species": len(family), "Kept": ok, "Reason": reason})
        if ok:
            kept.append(gene)
            families[gene] = family
            if len(kept) == N_PARTNERS:
                break
    return kept, families, pd.DataFrame(log)


# --------------------------------------------------------------------------------------
# 1.4  STRING network among the 21 proteins
# --------------------------------------------------------------------------------------
def retrieve_network(genes, seed, data_dir=DATA_DIR):
    """All STRING interactions among `genes` with combined score >= 0.7."""
    params = {
        "identifiers": "\r".join(genes),      # sent as %0d between names
        "species": HUMAN_TAXON,
        "required_score": int(SCORE_CUTOFF * 1000),
        "caller_identity": CALLER_IDENTITY,
    }
    record = cached_request(
        _raw_dir(seed, data_dir) / "string_network.json",
        STRING_API + "network", params, method="POST",
    )
    df = pd.DataFrame(json.loads(record["body"]))
    if df.empty:
        return df
    df = df[df["score"] >= SCORE_CUTOFF].copy()
    # STRING can list the same pair twice; keep one row per unordered pair
    df["pair"] = df.apply(lambda r: tuple(sorted((r.preferredName_A, r.preferredName_B))), axis=1)
    df = df.drop_duplicates("pair").drop(columns="pair")
    df = df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)
    df.attrs["retrieved"] = record["retrieved"]
    return df


# --------------------------------------------------------------------------------------
# 1.5  everything, saved as one file the app reads
# --------------------------------------------------------------------------------------
def retrieve_dataset(seed, data_dir=DATA_DIR, progress=None):
    seed = seed.strip().upper()
    say = progress or (lambda msg: None)

    say(f"STRING: partners of {seed}")
    partners = retrieve_ppi_string(seed, data_dir)
    seed_name = partners["preferredName_A"].iloc[0]          # STRING's own name for the seed

    say(f"UniProt: family of {seed_name}")
    seed_family = retrieve_family(seed_name, seed, data_dir)
    ok, reason = check_family(seed_family)
    if seed_family.empty:
        raise ValueError(f"No reviewed UniProt entries found for the seed {seed_name}.")

    kept, families, log = select_partners(partners, seed_name, data_dir, progress)
    if len(kept) < N_PARTNERS:
        say(f"Warning: only {len(kept)} partners passed the rule.")
    genes = [seed_name] + kept
    families = {seed_name: seed_family, **families}

    say("STRING: network among the 21 proteins")
    network = retrieve_network(genes, seed, data_dir)

    dates = [partners.attrs["retrieved"], network.attrs.get("retrieved", "")]
    dates += [f.attrs.get("retrieved", "") for f in families.values()]
    dataset = {
        "seed": seed_name,
        "retrieved": max(d for d in dates if d),
        "string_cutoff": SCORE_CUTOFF,
        "proteins": genes,
        "partners": partners.to_dict(orient="records"),
        "selection_log": log.to_dict(orient="records"),
        "families": {g: f.to_dict(orient="records") for g, f in families.items()},
        "network": network.to_dict(orient="records"),
    }
    out = Path(data_dir) / seed / "dataset.json"
    out.write_text(json.dumps(dataset, indent=1), encoding="utf-8")
    say(f"Saved {out}")
    return dataset


if __name__ == "__main__":
    retrieve_dataset(sys.argv[1] if len(sys.argv) > 1 else "CASP3", progress=print)
