"""Plot how many matched orthologs DIOPT ranked high, moderate or other."""

from diopt_plot_common import SPECIES, horizontal_bars, matched, new_figure, run, titles


def draw(rows, species):
    label, color = SPECIES[species]
    hits = matched(rows)
    rank = hits["Rank"].astype(str).str.strip().str.lower()
    counts = [int((rank == "high").sum()), int((rank == "moderate").sum())]
    counts.append(len(hits) - sum(counts))
    total = len(hits)
    fig, ax = new_figure(height=3.6)
    horizontal_bars(ax, ["High", "Moderate", "Other (low or unranked)"], counts, color, total)
    ax.set_xlabel(f"Matched {label.lower()} orthologs")
    titles(fig, f"{counts[0] / total:.1%} of {label.lower()} matches have a high DIOPT rank",
           f"DIOPT rank of the best {label.lower()} ortholog for each matched human ID (n = {total:,})")
    return fig


if __name__ == "__main__":
    run(__doc__, "diopt_rank", draw)
