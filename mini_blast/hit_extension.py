"""Stages 4 and 5: ungapped X-drop extension and HSP consolidation."""

from mini_blast.scoring import score_pair


def _extend(query, subject, query_pos, subject_pos, step, X):
    """Extend one residue at a time in one direction (step is +1 or -1).

    Stops at a sequence end, or once the running score falls more than X below
    the best seen. Returns (best_score, best_length).
    """
    current_score = best_score = 0
    length = best_length = 0

    while 0 <= query_pos < len(query) and 0 <= subject_pos < len(subject):
        current_score += score_pair(query[query_pos], subject[subject_pos])
        length += 1

        if current_score > best_score:
            best_score = current_score
            best_length = length

        if best_score - current_score > X:
            break

        query_pos += step
        subject_pos += step

    return best_score, best_length


def extend_hit(hit, query, database, X=7):
    """Extend one word hit in both directions into a high-scoring segment pair.

    Positions are 0-based and half-open, like Python slices.
    """
    subject = database[hit["sequence_id"]]
    w = len(hit["query_word"])

    query_start = hit["query_position"]
    database_start = hit["database_position"]
    query_end = query_start + w
    database_end = database_start + w

    left_score, left_length = _extend(
        query, subject, query_start - 1, database_start - 1, -1, X
    )
    right_score, right_length = _extend(query, subject, query_end, database_end, 1, X)

    query_start -= left_length
    database_start -= left_length
    query_end += right_length
    database_end += right_length

    return {
        "sequence_id": hit["sequence_id"],
        "score": hit["neighborhood_score"] + left_score + right_score,
        "alignment_a": query[query_start:query_end],
        "alignment_b": subject[database_start:database_end],
        "query_start": query_start,
        "query_end": query_end,
        "database_start": database_start,
        "database_end": database_end,
        "seed_score": hit["neighborhood_score"],
    }


def extend_hits(hits, query, database, X=7):
    """Extend every word hit."""
    return [extend_hit(hit, query, database, X) for hit in hits]


def consolidate_hsps(extended_hits):
    """Remove exact duplicate HSPs and sort the rest by descending score.

    Neighboring seeds often extend to the same segment. HSPs that merely
    overlap are kept.
    """
    unique_hsps = {}

    for hit in extended_hits:
        key = (
            hit["sequence_id"],
            hit["query_start"],
            hit["query_end"],
            hit["database_start"],
            hit["database_end"],
        )

        if key not in unique_hsps or hit["score"] > unique_hsps[key]["score"]:
            unique_hsps[key] = hit

    return sorted(unique_hsps.values(), key=lambda hit: hit["score"], reverse=True)
