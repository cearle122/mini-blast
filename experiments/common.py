"""Paths and helpers shared by the experiment scripts."""

import csv
from pathlib import Path

from mini_blast.blast import best_hsp_per_sequence
from mini_blast.sequence_io import load_fasta

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "experiments" / "results"
FIGURES = ROOT / "docs" / "figures"


def load_globins():
    """Return the hemoglobin alpha query and the globin database."""
    query = load_fasta(ROOT / "data" / "globin_query.fasta")[0]
    database = load_fasta(ROOT / "data" / "globin_database.fasta")
    return query, database


def found_sequences(blast_results, cutoff):
    """Return the IDs of sequences whose best HSP reaches the cutoff."""
    best = best_hsp_per_sequence(blast_results["consolidated_hits"])
    return {seq_id for seq_id, hsp in best.items() if hsp["score"] >= cutoff}


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {path.relative_to(ROOT)}")


def read_csv(path):
    with open(path, newline="") as file:
        return list(csv.DictReader(file))
