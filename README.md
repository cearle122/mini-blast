# mini-blast

A BLAST-like protein sequence search written in Python, measured against an exact
Smith-Waterman aligner to see what the heuristic's speed costs in sensitivity.

Searching 1,609 globin proteins with human hemoglobin alpha:

- **About 4–6x faster** than our Smith-Waterman, depending on the run and machine.
- **82% recall** at a score cutoff of 60, just above the level shuffled queries
  reach by chance. At a permissive cutoff of 20, recall is 99.4%.
- **The neighborhood threshold `T` drives the speed–sensitivity trade-off.** The
  X-drop threshold barely matters on this data.

[Full report (PDF)](docs/report.pdf) · [Poster](docs/poster.png)

## How it works

Smith-Waterman fills a full scoring table for every database sequence. BLAST skips
most of that work by extending alignments only from short, promising word matches.

```mermaid
flowchart LR
    A[Split query<br>into words] --> B[Find similar words<br>scoring at least T]
    B --> C[Look them up in<br>the database index]
    C --> D[Extend each hit<br>until score drops by X]
    D --> E[Remove duplicates<br>and rank]
```

| Stage | Module |
|---|---|
| Word generation and database index | [`word_matching.py`](mini_blast/word_matching.py) |
| BLOSUM62 neighborhood words | [`neighborhood.py`](mini_blast/neighborhood.py) |
| Hit identification | [`hit_identification.py`](mini_blast/hit_identification.py) |
| Ungapped X-drop extension and deduplication | [`hit_extension.py`](mini_blast/hit_extension.py) |
| Smith-Waterman reference (linear gap penalty) | [`smith_waterman.py`](mini_blast/smith_waterman.py) |

The algorithms are implemented from scratch. Biopython supplies only the BLOSUM62
matrix and FASTA parsing.

## Quick start

Requires Python 3.10 or later. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -e ".[dev]"

mini-blast data/globin_query.fasta data/globin_database.fasta --top 1
```

```text
Query: sp|P69905|HBA_HUMAN (142 residues)
Database: 1609 sequences
142645 word hits, 94658 unique HSPs in 1608 sequences

> sp|P69905|HBA_HUMAN
Score: 733   Identities: 142/142 (100%)

Query      1  MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHG  60
              MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHG
Sbjct      1  MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHG  60

Query     61  KKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTP  120
              KKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTP
Sbjct     61  KKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTP  120

Query    121  AVHASLDKFLASVSTVLTSKYR  142
              AVHASLDKFLASVSTVLTSKYR
Sbjct    121  AVHASLDKFLASVSTVLTSKYR  142
```

Change the parameters with `-w`, `-T` and `-X`. The search is also available from Python:

```python
from mini_blast import load_fasta, run_blast

query = load_fasta("data/globin_query.fasta")[0]
database = load_fasta("data/globin_database.fasta")
best = run_blast(query, database, w=3, T=11, X=7)["consolidated_hits"][0]
```

## Results

### Sensitivity depends on the score cutoff

![Recall by score cutoff](docs/figures/recall_by_cutoff.png)

At a cutoff of 20 the heuristic recovers 1,595 of 1,605 reference hits, but shuffled
queries easily score that high too. In 100 shuffled searches, only scores of 58 and
above were unlikely by chance (empirical p < 0.05). At a cutoff of 60, recall is
82.2% (935 of 1,137). The gap comes from distant homologs whose similarity is broken
up by insertions and deletions, which ungapped extension cannot cross.

### `T` is the parameter worth tuning

![Parameter trade-off](docs/figures/parameter_tradeoff.png)

- Lowering `T` from 11 to 9 gained 7 hits for 1.5x the runtime. Going to 0 gained
  just 1 more and took 22x as long as the default.
- `w=4` is slow because it scores all 20⁴ = 160,000 candidate words per query word.
- `X` values of 5, 7 and 10 gave identical recall.

### Limitations

- One query, one well-conserved protein family, and one timed run per configuration.
- Unlike real BLAST, it has no two-hit rule, gapped extension or E-values.
- Only exact duplicate segments are merged; overlapping ones are kept.

## Reproducing the experiments

```bash
python -m experiments.comparison     # recall by cutoff and runtime, ~1–2 min
python -m experiments.benchmark      # eight parameter settings, ~10 min
python -m experiments.significance   # 100 shuffled queries, ~20–30 min
python -m experiments.figures        # redraw figures from saved results
```

Results are saved in [`experiments/results/`](experiments/results). Runtimes vary by machine.

Run the tests with `pytest`. They include a check of Smith-Waterman scores against
Biopython's independent aligner.

## References

1. Altschul et al. (1990). Basic local alignment search tool. *J. Mol. Biol.* 215, 403–410.
2. Altschul et al. (1997). Gapped BLAST and PSI-BLAST. *Nucleic Acids Res.* 25, 3389–3402.
3. Henikoff & Henikoff (1992). Amino acid substitution matrices from protein blocks. *PNAS* 89, 10915–10919.
4. The UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res.* 53, D609–D617.
