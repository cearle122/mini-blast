"""Stage 1: split sequences into words and index the database."""


def generate_words(sequence, w=3):
    """Return every overlapping word of length w as (word, position)."""
    return [(sequence[i : i + w], i) for i in range(len(sequence) - w + 1)]


def build_database_index(database, w=3):
    """Map each word to the (sequence_id, position) pairs where it occurs."""
    database_index = {}

    for sequence_id, sequence in enumerate(database):
        for word, position in generate_words(sequence, w):
            database_index.setdefault(word, []).append((sequence_id, position))

    return database_index
