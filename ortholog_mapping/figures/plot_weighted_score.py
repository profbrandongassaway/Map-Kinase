"""Plot the distribution of DIOPT weighted scores for matched orthologs."""

import numpy as np

import matplotlib.ticker

from diopt_plot_common import GRID, SPECIES, TEXT, matched, new_figure, run, titles

BIN = 0.5


def draw(rows, species):
    label, color = SPECIES[species]
    scores = matched(rows)["Weighted score"].astype(float)
    # Bins centered on multiples of 0.5, so the common top scores (9.0, 10.5) sit in their own bin.
    centers = np.arange(0, np.ceil(scores.max() / BIN) * BIN + BIN, BIN)
    counts = [int(((scores >= c - BIN / 2) & (scores < c + BIN / 2)).sum()) for c in centers]
    fig, ax = new_figure(height=4.4)
    fig.subplots_adjust(left=0.09)
    ax.bar(centers, counts, width=BIN * 0.82, color=color, edgecolor="white", linewidth=1)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.yaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:,.0f}"))
    ax.set_xlim(0.25, centers[-1] + BIN)
    ax.set_xticks(np.arange(1, centers[-1] + 0.01, 1))
    ax.set_ylim(0, max(counts) * 1.12)
    for x, count in zip(centers, counts):
        if count:
            ax.text(x, count + max(counts) * 0.012, f"{count:,}", ha="center", va="bottom", fontsize=8, color=TEXT)
    ax.set_xlabel(f"DIOPT weighted score (bins {BIN} wide)")
    ax.set_ylabel(f"Matched {label.lower()} orthologs")
    top = scores.max()
    at_top = int((scores == top).sum())
    titles(fig, f"{at_top / len(scores):.0%} of {label.lower()} matches have the top weighted score ({top:g})",
           f"Weighted score of the best {label.lower()} ortholog per matched human ID · "
           f"median {scores.median():g}, n = {len(scores):,}")
    return fig


if __name__ == "__main__":
    run(__doc__, "weighted_score_distribution", draw)
