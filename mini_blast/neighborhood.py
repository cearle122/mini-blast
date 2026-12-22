"""Stage 2: find the words that score well against a query word."""

from itertools import product

from mini_blast.scoring import AMINO_ACIDS, score_words


def generate_neighborhood(query_word, T):
    """Return (word, score) for every word scoring at least T against query_word.

    This enumerates all 20**w candidates, so cost grows exponentially with
    word length.
    """
    neighborhood = []

    for combination in product(AMINO_ACIDS, repeat=len(query_word)):
        candidate_word = "".join(combination)
        score = score_words(query_word, candidate_word)

        if score >= T:
            neighborhood.append((candidate_word, score))

    return neighborhood
