"""The full search pipeline."""

from mini_blast.hit_extension import consolidate_hsps, extend_hits
from mini_blast.hit_identification import find_hits
from mini_blast.word_matching import build_database_index


def run_blast(query, database, w=3, T=11, X=7):
    """Search a list of protein sequences for segments similar to the query.

    Parameters:
        query: query protein sequence
        database: list of protein sequences
        w: word length
        T: minimum score for a word to join a neighborhood
        X: how far the score may drop before extension stops

    Returns a dict with the raw word "hits", the "extended_hits", and the
    "consolidated_hits" (unique HSPs, best first).
    """
    database_index = build_database_index(database, w)
    hits = find_hits(query, database_index, w, T)
    extended_hits = extend_hits(hits, query, database, X)

    return {
        "hits": hits,
        "extended_hits": extended_hits,
        "consolidated_hits": consolidate_hsps(extended_hits),
    }


def best_hsp_per_sequence(hsps):
    """Map each sequence_id to its best HSP, given HSPs sorted best first."""
    best = {}
    for hsp in hsps:
        best.setdefault(hsp["sequence_id"], hsp)
    return best
