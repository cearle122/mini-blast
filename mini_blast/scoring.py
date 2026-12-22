"""BLOSUM62 substitution scores, shared by every stage."""

from Bio.Align import substitution_matrices

BLOSUM62 = substitution_matrices.load("BLOSUM62")

# The 20 standard amino acids
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def score_pair(aa_a, aa_b):
    """Return the BLOSUM62 score for aligning two residues."""
    return BLOSUM62[aa_a, aa_b]


def score_words(word_a, word_b):
    """Return the total BLOSUM62 score of two equal-length words."""
    return sum(score_pair(a, b) for a, b in zip(word_a, word_b, strict=True))
