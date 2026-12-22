"""FASTA loading."""

from Bio import SeqIO

from mini_blast.scoring import BLOSUM62


def _clean(sequence):
    """Uppercase a sequence and replace residues BLOSUM62 cannot score with X."""
    return "".join(aa if aa in BLOSUM62.alphabet else "X" for aa in sequence.upper())


def load_records(file_path):
    """Return a list of (name, sequence) pairs from a FASTA file."""
    return [
        (record.id, _clean(str(record.seq)))
        for record in SeqIO.parse(file_path, "fasta")
    ]


def load_fasta(file_path):
    """Return only the sequences from a FASTA file."""
    return [sequence for _, sequence in load_records(file_path)]
