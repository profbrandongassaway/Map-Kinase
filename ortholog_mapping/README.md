# Headless ortholog mapping

Map a list of Human UniProt accessions to Mouse and Rat. The TSV preserves the original Ensembl mappings and lists qualifying Swiss-Prot alternatives alongside their source orthologs.

## Run the command

Use Python 3.10 or newer and access to UniProt and Ensembl. Copy the whole `ortholog_mapping` directory for standalone use. Run these commands from that directory.

```powershell
python -m pip install -r requirements.txt
python map_orthologs.py --input human_uniprot.txt --output orthologs.tsv
```

Put one Human UniProt accession per line in a UTF-8 text file. Blank lines are ignored, repeats use the first occurrence, and isoform suffixes such as `-2` are preserved. Run with `--ensembl-tsv FILE` to use your own long-format Ensembl `.tsv` or `.tsv.gz` instead of the bundled snapshot. Human accessions absent from that file go through the included live Ensembl mapper.

## How matches are added

For each original Mouse or Rat ortholog, the command checks UniProtKB to determine whether the accession is reviewed Swiss-Prot or unreviewed TrEMBL. For a confirmed TrEMBL entry, it reads the UniProtKB **Computationally mapped potential isoform sequences** group. An alternative is added only when it appears in that group, is reviewed Swiss-Prot from the same species, and has the exact same nonblank **Gene name** as the TrEMBL entry in the group. [UniProt GeneCentric API](https://www.uniprot.org/api-documentation/proteomes#GeneCentric)

For example, Human O14733 maps to rat A0A8L2UMW0 in the snapshot. Its original accession is retained and Q4KSH7 appears in **Added Swiss-Prot IDs**. [Rat Map2k7 isoform table](https://www.uniprot.org/uniprot/A0A8L2UMW0)

## Read the TSV

Each row represents one Human accession, target species, Ensembl ortholog, and original target accession. The output includes Human gene and protein names when supplied and keeps Mouse and Rat mappings on separate rows.

| Column | Values |
| --- | --- |
| `Original UniProt` | The original Mouse or Rat accession, blank for a gene-only or unmapped row. |
| `Added Swiss-Prot IDs` | Qualifying alternatives for that original accession, separated by semicolons. |
| `Ortholog lookup status` | `mapped`, `gene_only`, `unmapped`, or `lookup_failed`. |
| `UniProtKB status` | `Swiss-Prot`, `TrEMBL`, `unresolved`, `not_applicable`, or `lookup_failed`. |
| `Swiss-Prot lookup status` | `match_found`, `no_match`, `not_applicable`, or `lookup_failed`. |

The command retries transient network errors and continues with other accessions. A finished run exits with `0` for a completed TSV or `2` for a TSV with lookup failures. Input or file errors during the run exit with `1`. Check the status columns before treating a blank addition as a completed search.

## Bundled snapshot

`data/hsa_uniprot_map_ortholog_map_long.tsv.gz` is a compressed copy of the mapping snapshot from `MapKinase_WebApp/annotation_files/hsa_uniprot_map_ortholog_map_long.tsv`. The uncompressed SHA-256 is `7bf387c97f10be46365268b1805b6de28998c5d6e1516d94234034f618cedf68`. The included `ensembl_mapper.py` comes from `MapKinase_WebApp/map_human_uniprot_orthologs.py`. [Ensembl REST homology API](https://rest.ensembl.org/documentation/info/homology_species_gene_id)
