"""Measure how w, T and X affect runtime, hit counts and recall."""

import time

from experiments.common import RESULTS, found_sequences, load_globins, write_csv
from mini_blast import run_blast, smith_waterman

CUTOFF = 20

# (w, T, X)
CONFIGURATIONS = [
    (2, 11, 7),
    (3, 0, 7),
    (3, 9, 7),
    (3, 11, 5),
    (3, 11, 7),
    (3, 11, 10),
    (3, 13, 7),
    (4, 11, 7),
]


def benchmark(query, database, reference, w, T, X):
    """Run one configuration and compare it with the reference hits."""
    start = time.perf_counter()
    results = run_blast(query, database, w, T, X)
    runtime = time.perf_counter() - start

    recovered = found_sequences(results, CUTOFF) & reference

    return {
        "w": w,
        "T": T,
        "X": X,
        "runtime": runtime,
        "word_hits": len(results["hits"]),
        "extended_hsps": len(results["extended_hits"]),
        "consolidated_hsps": len(results["consolidated_hits"]),
        "recovered": len(recovered),
        "true_hits": len(reference),
        "recall": len(recovered) / len(reference),
        "missed_hits": sorted(reference - recovered),
    }


def main():
    query, database = load_globins()

    print("Computing Smith-Waterman reference hits...")
    reference = {
        i
        for i, sequence in enumerate(database)
        if smith_waterman(query, sequence)["score"] >= CUTOFF
    }

    rows = []
    for w, T, X in CONFIGURATIONS:
        row = benchmark(query, database, reference, w, T, X)
        rows.append(row)
        print(
            f"w={w} T={T} X={X}: {row['runtime']:.2f} s, "
            f"{row['recovered']}/{row['true_hits']} recovered"
        )

    write_csv(RESULTS / "parameter_benchmark.csv", rows)


if __name__ == "__main__":
    main()
