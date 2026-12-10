"""Plot how many matched orthologs have a reviewed (Swiss-Prot) UniProt accession."""

from diopt_plot_common import NO_MATCH, SPECIES, horizontal_bars, matched, new_figure, run, titles


def draw(rows, species):
    label, color = SPECIES[species]
    hits = matched(rows)
    status = hits["Target UniProt review status"]
    counts = [int((status == "reviewed").sum()), int((status == "unreviewed").sum()), int(status.isna().sum())]
    total = len(hits)
    fig, ax = new_figure(height=3.6)
    horizontal_bars(ax, ["Reviewed (Swiss-Prot)", "Unreviewed (TrEMBL)", "No UniProt entry (gene only)"],
                    counts, [color, color, NO_MATCH], total)
    ax.set_xlabel(f"Matched {label.lower()} orthologs")
    titles(fig, f"{counts[0]:,} of {total:,} {label.lower()} orthologs ({counts[0] / total:.1%}) are reviewed UniProt entries",
           f"UniProt review status of the {label.lower()} accession chosen for each matched human ID")
    return fig


if __name__ == "__main__":
    run(__doc__, "reviewed_uniprot", draw)
