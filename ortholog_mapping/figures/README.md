# DIOPT ortholog figures

Scripts that read `ortholog_mapping/CST_DIOPT_Orthologs.xlsx` (written by `MapKinase_WebApp/apply_cst_pathway_changes.py --write`) and save static figures. They open no window.

From the repository root:

```powershell
python ortholog_mapping/figures/make_all_figures.py --species mouse
python ortholog_mapping/figures/make_all_figures.py --species rat
python ortholog_mapping/figures/make_all_figures.py              # both
```

Each figure also has its own script that takes the same options:

| Script | Figure |
|---|---|
| `plot_human_id_matches.py` | Human IDs with a DIOPT ortholog (with UniProt, gene only, no match) |
| `plot_reviewed_uniprot.py` | Matched orthologs with a reviewed (Swiss-Prot), unreviewed or no UniProt accession |
| `plot_rank.py` | DIOPT rank: high, moderate, other |
| `plot_weighted_score.py` | Weighted score distribution |
| `plot_agr_sources.py` | How often each AGR source supports the match |

Options: `--species mouse|rat|both`, `--input` (another workbook), `--output-dir` (default `ortholog_mapping/figures/output`), `--formats png svg pdf`. Figures are written to `output/<species>/` as PNG and SVG by default.

Install the packages in `requirements.txt` if the environment lacks them.
