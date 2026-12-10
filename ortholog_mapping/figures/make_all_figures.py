"""Write every DIOPT ortholog figure for mouse, rat or both."""

import plot_agr_sources
import plot_human_id_matches
import plot_rank
import plot_reviewed_uniprot
import plot_weighted_score
from diopt_plot_common import load, parse_args, save, selected_species

FIGURES = (
    ("human_id_matches", plot_human_id_matches.draw),
    ("reviewed_uniprot", plot_reviewed_uniprot.draw),
    ("diopt_rank", plot_rank.draw),
    ("weighted_score_distribution", plot_weighted_score.draw),
    ("agr_source_usage", plot_agr_sources.draw),
)


def main() -> None:
    args = parse_args(__doc__)
    for species in selected_species(args.species):
        rows = load(args.input, species)
        for name, draw in FIGURES:
            for path in save(draw(rows, species), args.output_dir, species, name, args.formats):
                print(f"Wrote {path}")


if __name__ == "__main__":
    main()
