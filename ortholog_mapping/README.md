# DIOPT ortholog mapping

The active CST pathway appender uses [`diopt_best_orthologs.py`](diopt_best_orthologs.py) to map human UniProt accessions to mouse and rat orthologs. It sends UniProt IDs to DIOPT v10, selects every source marked as an AGR source, and requests the **Best** filter. When DIOPT returns tied best genes, the script chooses the highest DIOPT score, then weighted score, then a reciprocal best match. It looks up a UniProt accession linked to the selected target gene, preferring an accession compatible with the local enrichment table, then a reviewed Swiss-Prot entry. It accepts unreviewed TrEMBL entries. A `gene_only` row means DIOPT found a target gene but UniProt returned no accession for it.

## Run the translator alone

From the repository root, install the standalone dependencies and create a UTF-8 text file with one human UniProt accession per line:

```powershell
python -m pip install -r ortholog_mapping/requirements.txt
python ortholog_mapping/diopt_best_orthologs.py --input human_uniprot.txt --output diopt_best.tsv
```

The default target species are mouse and rat. Use `--species mouse` or `--species rat` for one target. When the repository's mouse and rat mapping tables are available, the translator first prefers a UniProt accession that the local enrichment mapper can resolve to the DIOPT target gene. Among compatible accessions, it prefers reviewed entries, then stronger UniProt annotation/evidence. The TSV records `Local enrichment mapping` as `compatible`, `not_in_local_mapping`, `not_available`, or `gene_only`. Use `--mapping-dir PATH` to supply another annotation directory. The TSV also includes gene IDs and names, selected UniProt accession and review status, DIOPT and weighted scores, rank, forward/reverse best flags, contributing AGR sources, status, and the text fields from DIOPT's results table. Both DIOPT and UniProt are queried live, so results can change as their data updates.

## Append CST pathways and make the workbook

The pathway append command calls the translator automatically:

```powershell
python -m pip install -r requirements-dev.txt
python MapKinase_WebApp/apply_cst_pathway_changes.py --reviews PATH_TO_REVIEW_JSON --write
```

After a successful `--write`, the appender replaces [`CST_DIOPT_Orthologs.xlsx`](CST_DIOPT_Orthologs.xlsx) in this directory. The workbook has **Best orthologs**, **DIOPT result table**, and **Run details** sheets. `--report PATH` changes the workbook destination. A preview without `--write` does not create a workbook. The workbook link resolves once an append run has generated it.

The appender needs `openpyxl` to write Excel files; it is included in the repository's `requirements-dev.txt`. The standalone translator needs only this folder's `requirements.txt`.

New mouse and rat sidecar records carry `ortholog_source: diopt_v10_agr_best`. CST viewing and enrichment use the single UniProt accession selected for DIOPT's target gene; the local enrichment mapping table only ranks UniProt candidates for that same gene. Older saved ortholog records remain usable until the next append run replaces them.

## Archived mapper

The unused Ensembl-based translator, its UniProt helper, the older web-app mapper, their regression test, and the bundled snapshot are kept locally in `old/`. That folder is ignored by both Git variants. The existing `MapKinase_WebApp/annotation_files/hsa_uniprot_map_ortholog_map_long.tsv` remains outside the archive because enrichment still reads human gene names from it. The archived scripts are not called by the CST appender.
