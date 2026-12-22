from pathlib import Path

import pytest

from mini_blast import load_fasta, run_blast, smith_waterman
from mini_blast.__main__ import main
from mini_blast.blast import best_hsp_per_sequence

DATA = Path(__file__).resolve().parent.parent / "data"


@pytest.fixture(scope="module")
def globins():
    query = load_fasta(DATA / "globin_query.fasta")[0]
    return query, load_fasta(DATA / "globin_database.fasta")[::80]


def test_heuristic_never_outscores_smith_waterman(globins):
    # An ungapped HSP is a valid local alignment, so the optimum bounds it
    query, database = globins
    best = best_hsp_per_sequence(run_blast(query, database)["consolidated_hits"])
    assert best
    for sequence_id, hsp in best.items():
        assert hsp["score"] <= smith_waterman(query, database[sequence_id])["score"]


def test_query_finds_itself_first(globins):
    query, database = globins
    top = run_blast(query, [*database, query])["consolidated_hits"][0]
    assert top["sequence_id"] == len(database)
    assert top["alignment_b"] == query


def test_no_hits_between_unrelated_sequences():
    assert run_blast("WWWW", ["AAAA"])["consolidated_hits"] == []


def test_unscorable_residues_become_x(tmp_path):
    fasta = tmp_path / "seq.fasta"
    fasta.write_text(">selenoprotein\nmkuta\n")
    assert load_fasta(fasta) == ["MKXTA"]


def test_command_line_search(tmp_path, capsys):
    query = tmp_path / "query.fasta"
    database = tmp_path / "database.fasta"
    query.write_text(">q\nMKTAYIAK\n")
    database.write_text(">exact\nMKTAYIAK\n>similar\nMKTAWIAK\n")
    main([str(query), str(database), "--top", "1"])
    output = capsys.readouterr().out
    assert "> exact" in output
    assert "Identities: 8/8 (100%)" in output
    assert "> similar" not in output
