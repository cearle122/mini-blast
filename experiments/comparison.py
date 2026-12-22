"""Compare the heuristic with Smith-Waterman: runtime, and recall by score cutoff."""

import time

from experiments.common import RESULTS, found_sequences, load_globins, write_csv
from mini_blast import run_blast, smith_waterman

CUTOFFS = (20, 30, 40, 50, 60, 80, 100)


def main():
    query, database = load_globins()

    start = time.perf_counter()
    blast_results = run_blast(query, database)
    blast_time = time.perf_counter() - start

    start = time.perf_counter()
    sw_scores = [smith_waterman(query, sequence)["score"] for sequence in database]
    sw_time = time.perf_counter() - start

    rows = []
    for cutoff in CUTOFFS:
        # The same cutoff applies to both methods
        reference = {i for i, score in enumerate(sw_scores) if score >= cutoff}
        found = found_sequences(blast_results, cutoff)
        recovered = found & reference
        rows.append(
            {
                "cutoff": cutoff,
                "reference_hits": len(reference),
                "blast_hits": len(found),
                "recovered": len(recovered),
                "recall": round(len(recovered) / len(reference), 4),
            }
        )
        print(f"Cutoff {cutoff:>3}: {len(recovered)}/{len(reference)} recovered")

    print(f"BLAST-like:     {blast_time:.2f} s")
    print(f"Smith-Waterman: {sw_time:.2f} s ({sw_time / blast_time:.1f}x slower)")
    write_csv(RESULTS / "recall_by_cutoff.csv", rows)


if __name__ == "__main__":
    main()
