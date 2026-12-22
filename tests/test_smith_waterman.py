import random

from Bio.Align import PairwiseAligner

from mini_blast.scoring import AMINO_ACIDS, BLOSUM62
from mini_blast.smith_waterman import GAP, smith_waterman


def test_identical_sequences():
    # Identical protein sequences should align completely
    seq_a = "MKT"
    seq_b = "MKT"

    result = smith_waterman(seq_a, seq_b)

    assert result["score"] > 0
    assert result["alignment_a"] == "MKT"
    assert result["alignment_b"] == "MKT"


def test_unrelated_sequences():
    # These sequences should have no positive-scoring local alignment
    seq_a = "WWWW"
    seq_b = "AAAA"

    result = smith_waterman(seq_a, seq_b)

    assert result["score"] == 0
    assert result["alignment_a"] == ""
    assert result["alignment_b"] == ""


def test_local_alignment():
    # The algorithm should identify a shared region
    seq_a = "GGGHEAGAWGHEEPPP"
    seq_b = "TTTPAWHEAQQQ"

    result = smith_waterman(seq_a, seq_b)

    assert result["score"] > 0
    assert len(result["alignment_a"]) == len(result["alignment_b"])


def test_alignment_positions():
    # Check that alignment positions are valid
    seq_a = "HEAGAWGHEE"
    seq_b = "PAWHEAE"

    result = smith_waterman(seq_a, seq_b)

    assert 0 <= result["start_a"] <= result["end_a"] <= len(seq_a)
    assert 0 <= result["start_b"] <= result["end_b"] <= len(seq_b)


def test_scores_match_biopython():
    # Biopython's aligner is an independent implementation of the same scoring
    aligner = PairwiseAligner(mode="local", substitution_matrix=BLOSUM62)
    aligner.open_gap_score = aligner.extend_gap_score = GAP
    rng = random.Random(0)

    for _ in range(50):
        seq_a = "".join(rng.choices(AMINO_ACIDS, k=rng.randint(5, 40)))
        seq_b = "".join(rng.choices(AMINO_ACIDS, k=rng.randint(5, 40)))
        assert smith_waterman(seq_a, seq_b)["score"] == aligner.score(seq_a, seq_b)
