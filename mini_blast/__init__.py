"""A small BLAST-like protein search, with Smith-Waterman as a reference."""

from mini_blast.blast import run_blast
from mini_blast.sequence_io import load_fasta
from mini_blast.smith_waterman import smith_waterman

__all__ = ["load_fasta", "run_blast", "smith_waterman"]
