"""
pipeline.py
Runs the whole Assignment 1 pipeline for one seed and saves every result to disk:

  seed -> STRING partners -> UniProt families -> STRING network      (ppi_data.py, Task 1)
       -> centre-star MSA + SP score + conservation per family        (msa_engine.py, Task 2)
       -> network + five centralities                                 (network_engine.py, Task 3)

Alignments are the slowest step, so each family's alignment is saved as
data/<SEED>/alignments/<GENE>.json and only computed again if its sequences change.

Run once before opening the app:   python pipeline.py CASP3
"""

import hashlib
import json
import sys
import time
from pathlib import Path

import pandas as pd

from alignment_engine import BLOSUM62
from msa_engine import MSA_GAP_PENALTY, build_msa, conservation_score, sp_score
from network_engine import generate_network, get_centralities
from ppi_data import DATA_DIR, retrieve_dataset


def _fingerprint(sequences):
    text = "|".join(sequences) + f"|gap={MSA_GAP_PENALTY}|BLOSUM62"
    return hashlib.sha1(text.encode()).hexdigest()


def align_family(gene, family_rows, seed, data_dir=DATA_DIR):
    """Align one family, reading the saved result if the sequences have not changed."""
    labels = [f"{r['species']} ({r['accession']})" for r in family_rows]
    sequences = [r["sequence"] for r in family_rows]
    cache = Path(data_dir) / seed / "alignments" / f"{gene}.json"
    key = _fingerprint(sequences)
    if cache.exists():
        saved = json.loads(cache.read_text(encoding="utf-8"))
        if saved.get("fingerprint") == key:
            return saved

    start = time.time()
    aligned, centre, _ = build_msa(sequences, return_centre=True)
    result = {
        "gene": gene,
        "fingerprint": key,
        "labels": labels,
        "aligned": aligned,
        "centre": labels[centre],
        "n_sequences": len(aligned),
        "length": len(aligned[0]) if aligned else 0,
        "sp_score": sp_score(aligned, gap=MSA_GAP_PENALTY, substitution_matrix=BLOSUM62),
        "conservation": conservation_score(aligned),
        "seconds": round(time.time() - start, 1),
    }
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(result, indent=1), encoding="utf-8")
    return result


def run_pipeline(seed, data_dir=DATA_DIR, progress=None):
    """Return everything the app page needs: dataset, alignments, network, results table."""
    say = progress or (lambda msg: None)
    seed = seed.strip().upper()

    dataset_file = Path(data_dir) / seed / "dataset.json"
    if dataset_file.exists():
        dataset = json.loads(dataset_file.read_text(encoding="utf-8"))
    else:
        dataset = retrieve_dataset(seed, data_dir, progress)

    alignments = {}
    for n, gene in enumerate(dataset["proteins"], start=1):
        say(f"Aligning family {n}/{len(dataset['proteins'])}: {gene}")
        alignments[gene] = align_family(gene, dataset["families"][gene], seed, data_dir)

    say("Building the network and centralities")
    network_df = pd.DataFrame(dataset["network"])
    graph = generate_network(network_df, nodes=dataset["proteins"])
    centralities = get_centralities(graph)

    results = centralities.copy()
    results["Conservation"] = pd.Series({g: a["conservation"] for g, a in alignments.items()})
    results["Sequences"] = pd.Series({g: a["n_sequences"] for g, a in alignments.items()})

    return {
        "dataset": dataset,
        "alignments": alignments,
        "network_df": network_df,
        "graph": graph,
        "results": results,
    }


if __name__ == "__main__":
    out = run_pipeline(sys.argv[1] if len(sys.argv) > 1 else "CASP3", progress=print)
    print(out["results"].round(3).to_string())
