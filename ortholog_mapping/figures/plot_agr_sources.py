"""Plot how often each AGR ortholog source supports the chosen DIOPT match."""

from collections import Counter

from diopt_plot_common import SPECIES, horizontal_bars, matched, new_figure, run, titles


def sources(text) -> list[str]:
    return [item.strip() for item in str(text).split(",") if item.strip()] if isinstance(text, str) else []


def draw(rows, species):
    label, color = SPECIES[species]
    hits = matched(rows)
    used = Counter(source for text in hits["AGR sources supporting match"] for source in set(sources(text)))
    # Every source searched is shown, including any that never supported a match.
    searched = {source for text in rows["AGR sources selected"].dropna() for source in sources(text)}
    order = sorted(searched | used.keys(), key=lambda source: (-used[source], source.casefold()))
    total = len(hits)
    fig, ax = new_figure(height=1.8 + 0.36 * len(order))
    fig.subplots_adjust(left=0.2)
    horizontal_bars(ax, order, [used[source] for source in order], color, total)
    ax.set_xlabel(f"Matched {label.lower()} orthologs supported")
    leader = order[0]
    titles(fig, f"{leader} supports {used[leader] / total:.1%} of {label.lower()} matches",
           f"Matched human IDs whose best {label.lower()} ortholog each source supports · "
           f"n = {total:,}; a match can have several sources")
    return fig


if __name__ == "__main__":
    run(__doc__, "agr_source_usage", draw)
