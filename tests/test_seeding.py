from mini_blast.hit_identification import find_hits
from mini_blast.neighborhood import generate_neighborhood
from mini_blast.word_matching import build_database_index, generate_words


def test_words_overlap():
    assert generate_words("MKTAY", 3) == [("MKT", 0), ("KTA", 1), ("TAY", 2)]


def test_sequence_shorter_than_word_has_no_words():
    assert generate_words("MK", 3) == []


def test_index_records_every_location():
    index = build_database_index(["MKTMKT", "GMKT"], 3)
    assert index["MKT"] == [(0, 0), (0, 3), (1, 1)]


def test_neighborhood_respects_threshold():
    # MKT scores 5 + 5 + 5 = 15 against itself, the maximum possible
    assert generate_neighborhood("MKT", 15) == [("MKT", 15)]
    neighborhood = dict(generate_neighborhood("MKT", 11))
    assert neighborhood["MRT"] == 12
    assert min(neighborhood.values()) >= 11


def test_hits_include_similar_words():
    index = build_database_index(["GGMRTGG"], 3)
    hits = find_hits("MKT", index, w=3, T=11)
    assert [(h["neighborhood_word"], h["database_position"]) for h in hits] == [
        ("MRT", 2)
    ]
