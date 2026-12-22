"""Estimate how often HSP scores arise by chance, using shuffled queries."""

import random
from bisect import bisect_left

from experiments.common import RESULTS, load_globins, write_csv
from mini_blast import run_blast

NUM_SHUFFLES = 100
SEED = 42


def shuffle_sequence(sequence, rng):
    """Shuffle a sequence, preserving its amino acid composition."""
    amino_acids = list(sequence)
    rng.shuffle(amino_acids)
    return "".join(amino_acids)


def hsp_scores(query, database):
    """Return the scores of all unique HSPs, ascending."""
    return sorted(h["score"] for h in run_blast(query, database)["consolidated_hits"])


def estimate_significance(query, database, num_shuffles, seed=None):
    """Return the expected chance hits and empirical p-value of each HSP score."""
    if num_shuffles <= 0:
        raise ValueError("Number of shuffles must be greater than 0")

    rng = random.Random(seed)
    observed = sorted(set(hsp_scores(query, database)), reverse=True)
    chance_hits = dict.fromkeys(observed, 0)
    searches_with_hit = dict.fromkeys(observed, 0)

    for i in range(num_shuffles):
        shuffled = hsp_scores(shuffle_sequence(query, rng), database)
        for score in observed:
            count = len(shuffled) - bisect_left(shuffled, score)
            chance_hits[score] += count
            searches_with_hit[score] += count > 0
        print(f"Shuffle {i + 1}/{num_shuffles}", end="\r", flush=True)
    print()

    # Adding 1 to each side keeps an estimate from 100 shuffles from being 0
    return [
        {
            "score": int(score),
            "expected_chance_hits": chance_hits[score] / num_shuffles,
            "empirical_p_value": (searches_with_hit[score] + 1) / (num_shuffles + 1),
        }
        for score in observed
    ]


def main():
    query, database = load_globins()
    rows = estimate_significance(query, database, NUM_SHUFFLES, SEED)
    write_csv(RESULTS / "significance.csv", rows)


if __name__ == "__main__":
    main()
