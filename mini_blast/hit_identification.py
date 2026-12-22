"""Stage 3: look up neighborhood words in the database index."""

from mini_blast.neighborhood import generate_neighborhood
from mini_blast.word_matching import generate_words


def find_hits(query, database_index, w=3, T=11):
    """Return every database location matching a query word's neighborhood."""
    hits = []

    # Repeated query words share one neighborhood
    neighborhood_cache = {}

    for query_word, query_position in generate_words(query, w):
        if query_word not in neighborhood_cache:
            neighborhood_cache[query_word] = generate_neighborhood(query_word, T)

        for neighborhood_word, score in neighborhood_cache[query_word]:
            for sequence_id, position in database_index.get(neighborhood_word, []):
                hits.append(
                    {
                        "query_word": query_word,
                        "query_position": query_position,
                        "neighborhood_word": neighborhood_word,
                        "neighborhood_score": score,
                        "sequence_id": sequence_id,
                        "database_position": position,
                    }
                )

    return hits
