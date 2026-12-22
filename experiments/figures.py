"""Draw the README figures from the saved result files."""

import matplotlib.pyplot as plt

from experiments.common import FIGURES, RESULTS, read_csv

BLUE = "#2a78d6"
GRAY = "#8a8984"
INK = "#33322f"

plt.rcParams.update(
    {
        "axes.edgecolor": "#c9c8c2",
        "axes.grid": True,
        "axes.axisbelow": True,
        "axes.labelcolor": INK,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "grid.color": "#ecebe6",
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
    }
)


def save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / name, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved docs/figures/{name}")


def parameter_tradeoff():
    # Label offset (points) and alignment for points that would collide
    placement = {
        (3, 11, 5): ((-9, 0), "right", "center"),
        (3, 11, 7): ((0, -10), "center", "top"),
        (3, 11, 10): ((9, 0), "left", "center"),
        (3, 0, 7): ((0, -10), "center", "top"),
        (4, 11, 7): ((0, -10), "center", "top"),
    }

    fig, ax = plt.subplots(figsize=(8, 4.5))
    for row in read_csv(RESULTS / "parameter_benchmark.csv"):
        config = tuple(int(row[key]) for key in "wTX")
        default = config == (3, 11, 7)
        x, y = float(row["runtime"]), float(row["recall"]) * 100
        offset, ha, va = placement.get(config, ((9, 0), "left", "center"))

        ax.scatter(
            x,
            y,
            s=75,
            color=BLUE if default else GRAY,
            edgecolor="white",
            linewidth=1.5,
            zorder=3 if default else 2,
        )
        label = "w={}, T={}, X={}".format(*config)
        ax.annotate(
            label + "\n(default)" if default else label,
            (x, y),
            xytext=offset,
            textcoords="offset points",
            ha=ha,
            va=va,
            fontsize=9,
            fontweight="bold" if default else "normal",
        )

    ax.set_xscale("log")
    ax.set_xticks([5, 10, 20, 50, 100, 200, 400], [5, 10, 20, 50, 100, 200, 400])
    ax.minorticks_off()
    ax.set_xlim(4, 450)
    ax.set_ylim(96, 100.2)
    ax.set_xlabel("Runtime (seconds, log scale)")
    ax.set_ylabel("Recall at score cutoff 20 (%)")
    ax.set_title("Parameter effects on runtime and recall")
    save(fig, "parameter_tradeoff.png")


def recall_by_cutoff():
    rows = read_csv(RESULTS / "recall_by_cutoff.csv")
    cutoffs = [int(row["cutoff"]) for row in rows]
    recalls = [float(row["recall"]) * 100 for row in rows]

    fig, ax = plt.subplots(figsize=(8, 4))
    # Shuffled queries reach p < 0.05 only at scores of 58 and above
    ax.axvspan(15, 58, color="#f3f2ee", zorder=0)
    ax.text(
        36.5,
        5,
        "Scores shuffled queries also reach (p ≥ 0.05)",
        ha="center",
        fontsize=9,
    )
    ax.plot(cutoffs, recalls, color=BLUE, linewidth=2, marker="o", markersize=8)
    for x, y in zip(cutoffs, recalls, strict=True):
        ax.annotate(
            f"{y:.1f}%",
            (x, y),
            xytext=(8, 5) if x == 20 else (0, -11),
            textcoords="offset points",
            ha="left" if x == 20 else "center",
            va="center" if x == 20 else "top",
            fontsize=9,
        )

    ax.set_xticks(cutoffs)
    ax.set_xlim(15, 105)
    ax.set_yticks(range(0, 101, 20))
    ax.set_ylim(0, 107)
    ax.set_xlabel("Score cutoff applied to both methods")
    ax.set_ylabel("Recall (%)")
    ax.set_title("Recall against Smith-Waterman by score cutoff")
    save(fig, "recall_by_cutoff.png")


if __name__ == "__main__":
    parameter_tradeoff()
    recall_by_cutoff()
