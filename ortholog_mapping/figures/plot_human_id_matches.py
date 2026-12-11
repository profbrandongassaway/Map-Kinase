"""Plot how many human UniProt IDs DIOPT matched to a mouse or rat ortholog."""

from diopt_plot_common import NO_MATCH, SPECIES, horizontal_bars, new_figure, run, titles


def draw(rows, species):
    label, color = SPECIES[species]
    total = len(rows)
    counts = [int((rows["Status"] == "mapped").sum()), int((rows["Status"] == "gene_only").sum()),
              int((rows["Status"] == "unmapped").sum())]
    matched = counts[0] + counts[1]
    fig, ax = new_figure(height=3.6)
    horizontal_bars(ax, [f"Matched, with {label.lower()} UniProt", "Matched, gene only", "No DIOPT match"],
                    counts, [color, color, NO_MATCH], total)
    ax.set_xlabel("Human UniProt IDs")
    titles(fig, f"{matched:,} of {total:,} human IDs ({matched / total:.1%}) have a {label.lower()} ortholog",
           f"Distinct human UniProt IDs in the CST pathways, by DIOPT best-match result for {label.lower()}")
    return fig


if __name__ == "__main__":
    run(__doc__, "human_id_matches", draw)
