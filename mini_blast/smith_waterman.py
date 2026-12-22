"""Smith-Waterman local alignment, the exact reference for the heuristic."""

from mini_blast.scoring import score_pair

# Linear gap penalty
GAP = -5


def smith_waterman(seq_a, seq_b):
    """Return the best local alignment of two proteins and its score.

    Positions are 0-based and half-open, like Python slices.
    """
    seq_a = seq_a.upper()
    seq_b = seq_b.upper()
    rows = len(seq_b)
    cols = len(seq_a)

    matrix = [[0] * (cols + 1) for _ in range(rows + 1)]
    max_score = max_i = max_j = 0

    # Fill the matrix, remembering the first highest-scoring cell
    for i in range(1, rows + 1):
        for j in range(1, cols + 1):
            matrix[i][j] = max(
                matrix[i - 1][j] + GAP,
                matrix[i][j - 1] + GAP,
                matrix[i - 1][j - 1] + score_pair(seq_a[j - 1], seq_b[i - 1]),
                0,
            )
            if matrix[i][j] > max_score:
                max_score, max_i, max_j = matrix[i][j], i, j

    # Trace back from that cell until the score reaches 0
    i, j = max_i, max_j
    aligned_a = []
    aligned_b = []

    while i > 0 and j > 0 and matrix[i][j] > 0:
        score = matrix[i][j]

        if score == matrix[i - 1][j - 1] + score_pair(seq_a[j - 1], seq_b[i - 1]):
            aligned_a.append(seq_a[j - 1])
            aligned_b.append(seq_b[i - 1])
            i -= 1
            j -= 1
        elif score == matrix[i - 1][j] + GAP:
            aligned_a.append("-")
            aligned_b.append(seq_b[i - 1])
            i -= 1
        else:
            aligned_a.append(seq_a[j - 1])
            aligned_b.append("-")
            j -= 1

    return {
        "score": max_score,
        "alignment_a": "".join(reversed(aligned_a)),
        "alignment_b": "".join(reversed(aligned_b)),
        "start_a": j,
        "end_a": max_j,
        "start_b": i,
        "end_b": max_i,
    }
