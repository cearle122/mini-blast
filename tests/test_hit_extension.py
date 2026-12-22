from mini_blast.hit_extension import consolidate_hsps, extend_hit


def test_duplicate_hsps_are_removed():
    hit = {
        "sequence_id": 0,
        "score": 39,
        "alignment_a": "MKTAYIAK",
        "alignment_b": "MKTAYIAK",
        "query_start": 0,
        "query_end": 8,
        "database_start": 0,
        "database_end": 8,
    }

    duplicate = hit.copy()
    results = consolidate_hsps([hit, duplicate])
    assert len(results) == 1


def test_different_sequences_are_preserved():
    hit1 = {
        "sequence_id": 0,
        "score": 39,
        "alignment_a": "MKTAYIAK",
        "alignment_b": "MKTAYIAK",
        "query_start": 0,
        "query_end": 8,
        "database_start": 0,
        "database_end": 8,
    }

    hit2 = hit1.copy()
    hit2["sequence_id"] = 1
    results = consolidate_hsps([hit1, hit2])
    assert len(results) == 2


def test_results_are_sorted_by_score():
    hit1 = {
        "sequence_id": 0,
        "score": 20,
        "alignment_a": "MKTA",
        "alignment_b": "MKTA",
        "query_start": 0,
        "query_end": 4,
        "database_start": 0,
        "database_end": 4,
    }

    hit2 = hit1.copy()
    hit2["sequence_id"] = 1
    hit2["score"] = 39
    results = consolidate_hsps([hit1, hit2])
    assert results[0]["score"] == 39
    assert results[1]["score"] == 20


def test_highest_scoring_duplicate_is_kept():
    hit1 = {
        "sequence_id": 0,
        "score": 30,
        "alignment_a": "MKTAYIAK",
        "alignment_b": "MKTAYIAK",
        "query_start": 0,
        "query_end": 8,
        "database_start": 0,
        "database_end": 8,
    }

    hit2 = hit1.copy()
    hit2["score"] = 39
    results = consolidate_hsps([hit1, hit2])
    assert len(results) == 1
    assert results[0]["score"] == 39


def word_hit(query_position, database_position, word, score):
    return {
        "query_word": word,
        "query_position": query_position,
        "neighborhood_score": score,
        "sequence_id": 0,
        "database_position": database_position,
    }


def test_extension_covers_identical_sequences():
    query = "MKTAYIAK"
    # TAY scores 5 + 4 + 7 = 16 against itself
    hsp = extend_hit(word_hit(2, 2, "TAY", 16), query, [query])
    assert hsp["alignment_a"] == hsp["alignment_b"] == query
    assert hsp["score"] == 39


def test_x_drop_controls_how_far_extension_continues():
    # W-W scores 11 and W-A scores -3, so crossing AAA costs 9
    query, subject = "WWWWWWW", "WWWAAAW"
    seed = word_hit(0, 0, "WWW", 33)
    assert extend_hit(seed, query, [subject], X=8)["score"] == 33
    assert extend_hit(seed, query, [subject], X=9)["score"] == 33 - 9 + 11
