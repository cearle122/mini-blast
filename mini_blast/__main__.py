"""Command-line search: python -m mini_blast QUERY DATABASE"""

import argparse

from mini_blast.blast import best_hsp_per_sequence, run_blast
from mini_blast.scoring import score_pair
from mini_blast.sequence_io import load_records

LINE_WIDTH = 60


def format_alignment(hsp):
    """Render an HSP BLAST-style, with 1-based inclusive positions."""
    a, b = hsp["alignment_a"], hsp["alignment_b"]
    middle = "".join(
        x if x == y else "+" if score_pair(x, y) > 0 else " "
        for x, y in zip(a, b, strict=True)
    )
    lines = []
    for i in range(0, len(a), LINE_WIDTH):
        chunk_a, chunk_b = a[i : i + LINE_WIDTH], b[i : i + LINE_WIDTH]
        start_a = hsp["query_start"] + i + 1
        start_b = hsp["database_start"] + i + 1
        lines += [
            f"Query  {start_a:>5}  {chunk_a}  {start_a + len(chunk_a) - 1}",
            f"{'':14}{middle[i : i + LINE_WIDTH]}".rstrip(),
            f"Sbjct  {start_b:>5}  {chunk_b}  {start_b + len(chunk_b) - 1}",
            "",
        ]
    return "\n".join(lines)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="mini_blast", description="BLAST-like protein sequence search."
    )
    parser.add_argument("query", help="FASTA file; its first sequence is the query")
    parser.add_argument("database", help="FASTA file to search")
    parser.add_argument("-w", type=int, default=3, help="word length (default: 3)")
    parser.add_argument(
        "-T", type=int, default=11, help="neighborhood score threshold (default: 11)"
    )
    parser.add_argument("-X", type=int, default=7, help="X-drop threshold (default: 7)")
    parser.add_argument(
        "--top", type=int, default=5, help="number of sequences to show (default: 5)"
    )
    args = parser.parse_args(argv)
    if args.w < 1 or args.top < 1 or args.X < 0:
        parser.error("-w and --top must be at least 1, and -X at least 0")
    return args


def main(argv=None):
    args = parse_args(argv)
    queries = load_records(args.query)
    database = load_records(args.database)
    if not queries or not database:
        raise SystemExit("Error: both FASTA files must contain at least one sequence.")

    query_name, query = queries[0]
    results = run_blast(query, [seq for _, seq in database], args.w, args.T, args.X)
    best = best_hsp_per_sequence(results["consolidated_hits"])

    print(f"Query: {query_name} ({len(query)} residues)")
    print(f"Database: {len(database)} sequences")
    print(
        f"{len(results['hits'])} word hits, "
        f"{len(results['consolidated_hits'])} unique HSPs "
        f"in {len(best)} sequences\n"
    )

    for sequence_id, hsp in list(best.items())[: args.top]:
        length = len(hsp["alignment_a"])
        matches = sum(
            x == y for x, y in zip(hsp["alignment_a"], hsp["alignment_b"], strict=True)
        )
        print(f"> {database[sequence_id][0]}")
        print(
            f"Score: {hsp['score']:.0f}   "
            f"Identities: {matches}/{length} ({matches / length:.0%})\n"
        )
        print(format_alignment(hsp))


if __name__ == "__main__":
    main()
