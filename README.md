Created by Clayton Tacker

# Map-Kinase

Map-Kinase is a Python Shiny web app for exploring protein, post-translational modification (PTM), and metabolite measurements on CST, KEGG, and WikiPathways diagrams.

## Features

- Overlay measurements from one or more comparisons and inspect the protein, PTM site, or metabolite behind each value.
- Map up to three PTM datasets independently. Show modification-specific shapes and available PhosphoSitePlus annotations.
- Explore pathway enrichment by comparison and inspect kinase-substrate relationships for phosphorylation sites.
- Move and group nodes in the viewer, export pathway figures and JSON, and reuse custom layouts in Figure Creation.

## Quick start
1. `python -m venv .venv`
2. `.\.venv\Scripts\Activate.ps1`
3. `pip install -r requirements.txt`
4. `python app.py`
5. Open `http://127.0.0.1:8004`

## Data use warning
Map-Kinase is intended for non-sensitive research data only. Do not upload regulated, confidential, identifiable, clinical, FERPA, HIPAA, export-controlled, or otherwise sensitive data.

## Dependency Files (Deployment Review)
- Runtime deployment dependencies: `requirements.txt`
- Development/maintenance dependencies: `requirements-dev.txt` (includes `-r requirements.txt`)
- Runtime install command: `pip install -r requirements.txt`
- Dev/test install command: `pip install -r requirements-dev.txt`
- Recommended Python version for deployment: Python `3.12+` (reviewed with Python `3.12.10`)

`requirements.txt` is deployment-focused and pins runtime package versions for reproducible security review. The most recent dependency security review was completed on `2026-06-11` with:

```powershell
python -m pip_audit -r requirements.txt
```

Production `requirements.txt` passed with `No known vulnerabilities found`. Development/maintenance dependencies in `requirements-dev.txt` were audited separately and also passed. See `DEPENDENCY_SECURITY_REVIEW.md` for the OIT-facing remediation table, audit output, and smoke-test evidence.

## Deployment mode and debug-feature gating
- Runtime mode defaults to production (`MAPKINASE_ENV=production`).
- Optional override: `MAPKINASE_PRODUCTION=1` (production) or `MAPKINASE_PRODUCTION=0` (non-production).
- In production defaults:
  - Shiny app debug mode is off.
  - UI debug controls are hidden unless explicitly enabled.
  - Debug SVG export is disabled unless explicitly enabled.
  - Debug file output, terminal file logging, and persistent CST save remain opt-in via environment variables.

## PhosphoSitePlus annotations

The active runtime features need two compressed PhosphoSitePlus files. Users
must obtain them from the PhosphoSitePlus [static downloads](https://www.phosphosite.org/staticDownloads)
and drop them, still compressed, into:

`MapKinase_WebApp/annotation_files/phosphositeplus_files/`

For compatibility with existing BYU deployments, Map-Kinase also checks
`MapKinase_WebApp/annotation_files/` directly when a file is not in that
subfolder.

The required filenames are `Regulatory_sites.gz` for PTM regulatory-site
annotations and `Kinase_Substrate_Dataset.gz` for kinase-substrate annotations.
The public-facing Git ignore rules exclude these licensed files; the BYU website
ignore variant leaves them eligible for tracking. If either file is missing,
Map-Kinase will show a resource warning on Home and the related annotations
will be unavailable.

## Human, mouse, and rat ortholog table

The bundled ortholog table is generated with
[`map_human_uniprot_orthologs.py`](MapKinase_WebApp/map_human_uniprot_orthologs.py).
The script takes human UniProt accessions and looks up mouse and rat orthologs
using live UniProt and Ensembl REST data.
It starts from the human accession's Ensembl gene cross-reference. The result
keeps Ensembl's gene-level orthologs and only fills a target UniProt accession
when the human and target UniProt sequences each match their respective Ensembl
peptide. The long table includes the peptide IDs and a protein mapping status.
An empty target accession can therefore still have a valid gene-level ortholog.

From the repository root, run the following with a CSV containing an `Entry`
column of human UniProt accessions. For a custom column name, add `--column`.

```powershell
python .\MapKinase_WebApp\map_human_uniprot_orthologs.py `
  --input .\human_uniprot.csv `
  --out-prefix .\MapKinase_WebApp\annotation_files\hsa_uniprot_map_ortholog_map
```

This generates
[`MapKinase_WebApp/annotation_files/hsa_uniprot_map_ortholog_map_long.tsv`](MapKinase_WebApp/annotation_files/hsa_uniprot_map_ortholog_map_long.tsv)
and a companion `hsa_uniprot_map_ortholog_map_aggregated.tsv`. Results may change
as UniProt and Ensembl update their data.

## HMDB metabolite reference

Metabolite pathway matching expects the prepared file
`hmdb_metabolites_parsed.csv` at:

`stored_pathways/hmdb_metabolites_parsed.csv`

This large resource is stored with Git LFS. After cloning, run `git lfs pull` to
retrieve its contents. If you provision it separately, drop the actual parsed
CSV at the path above, replacing any small Git LFS pointer text file. The
application does not build this parsed reference from a raw HMDB download. If it
is missing or remains an LFS pointer, metabolite pathway matching will be
incomplete and Home will show a warning.

This is the only resource currently tracked with Git LFS, so metabolite pathway
matching is the only program feature that requires Git LFS. Other pathway and
annotation resources are downloaded or cached separately, supplied outside the
repository, or tracked as ordinary Git files; they do not add Git LFS
requirements.

## Upload and map your data

The Input page accepts CSV, TSV, and tab-delimited TXT tables with a header row.
Use your own column names and order. On the Input page you assign each column
a role, such as identifier, comparison value, outline value, or tooltip.

1. Select the species and upload at least one data file. You can use a protein
   file, up to three PTM files, and one metabolite file, separately or together.
   Files can be uploaded in any order. Each PTM file needs a Gene Name column
   if you run without a protein file.
2. Under **Select layout**, choose **Basic** for fold-change fills, **Two-Dimensions**
   for quantitative outline values, **Outline Significance** for red outlines on
   significant observations, or **Static Significance** for endpoint colors on
   significant observations. The multi-comparison switch previews four segments
   and controls segmented pathway display.
3. Under **Assign columns**, choose a source column for each identifier category
   (UniProt, gene symbol / site position, or HMDB). Choose one or more columns in
   the searchable Comparison and Tooltip selectors. The selected layout reveals
   Outline, p/q value, or + flag selectors when needed. Suggested selections are
   prefilled; unselected columns are ignored.
   Each source column can belong to only one category.
4. Click **Build comparison alignment**. Protein and PTM measurements define the
   shared comparisons when present. In a metabolite-only run, the metabolite
   measurements define those comparisons. Review suggested matches, assign the optional
   columns per comparison, and optionally edit display names. For absent measurements, explicitly
   choose **Not measured in this dataset**; these remain missing values, never zero.
5. Click **Apply mappings and validate**, resolve any reported source-row errors,
   then click **Run analysis**. Changing mappings or files requires validation again.

Significance layouts use one method for all loaded files: a p or q value from 0
to 1 (significant at or below the chosen threshold, 0.05 by default), or a `+`
flag (significant when present, not significant when blank). A missing p/q value
has unknown significance. Imported p/q values affect only the display; pathway
enrichment statistics still use their existing calculations.

Name matching uses exact and normalized names, with Levenshtein similarity to
rank additional candidates. Fuzzy suggestions require a manual selection. Check
contrast direction, dose, time point, and measurement scale before confirming;
Map-Kinase does not automatically transform or invert measurements.

### Example uploads

For a protein file like this one, map `Accession` to UniProt, `Gene` to gene
symbol, `Treated vs control` to a comparison, and optionally `Notes` to a
tooltip.

```csv
Accession,Gene,Treated vs control,Notes
P27361,MAPK3,1.2,example
```

For a PTM file, map the UniProt accession and site position, then assign the
measurement to its comparison. The gene column is required when running
without a protein file. A metabolite file uses an HMDB identifier.

```csv
Gene,Accession,Site,Treated vs control
MAPK3,P27361,T202,0.9
```

Use a positive site position such as `202` or `T202`. An explicitly measured
multi-site observation such as `S125;T127` produces one shape with both
positions. Separate input rows produce separate observations. Hover over a
shape to see available site-specific annotations.

Put the header on the first row and save spreadsheet data as comma-delimited
CSV or tab-delimited TSV/TXT before uploading.

### Bundled examples

On the Input page, choose **Example datasets** to load Aldehoff, Awasthi kidney,
Awasthi multi-tissue, Gassaway (`wPPN`), or Udeshi. Selecting an example loads and
validates its preset for your session. Select **Run analysis** when it is ready.
**Clear All Input** restores the Input page defaults and clears
the current session's input data and analysis state.

The datasets and their saved settings are bundled in `sample_input_files/`.
In a frozen build the app also accepts `Sample_input_files/`. The sample-file
downloads under **Your files** use the Aldehoff protein, phosphorylation, and
metabolomics tables.

The Home page checks the bundled example files, the HMDB reference, and the
two required PhosphoSitePlus files. It warns if a checked file is missing, empty,
or still an unresolved Git LFS pointer.

## Comparison and display rules

Comparison and Multi-Comparison selections are pending until the pathway **Run** button is pressed. The completed pathway and exports retain the applied comparison until the next successful Run. See [representative selection and validation](docs/representative_isoform_selection_update.md).

- In **Settings → Gradient Settings**, edit the node gradient and click **Apply node gradient** to save it. To use a separate outline gradient, clear **Use node gradient for outlines**, edit its preset or value/color stops, and click **Apply outline gradient**. The outline gradient colors protein and PTM outline comparison values across viewers; node fills keep their own gradient. Re-enable the checkbox and click **Apply outline gradient** to link outlines back to the node gradient.
- The organism-reference warning appears only when more than 50% of a dataset's unique UniProt IDs are absent from the selected organism's local mapping table. Repeated PTM sites count once per ID. This warning does not measure coverage of the organism's full proteome; unmatched rows are still excluded from analysis even when the warning is suppressed.
- The comparison alignment you confirm on the Input page determines which protein, PTM, metabolite, and outline measurements appear together. Columns can have different names and orders across uploads.
- KEGG and WikiPathways use the same rule for a node matching multiple proteins in the user's dataset: with Multi-Comparison off, display the member with the largest absolute finite protein fold change in the active comparison. With Multi-Comparison on, select one member using its largest absolute finite change across the displayed comparisons. Equal scores use ascending UniProt accession. The same representative supplies the label, fill, outline, and attached PTM sites for every comparison; PTM values never substitute for missing protein values. Hovering over the box identifies the displayed representative.
- An asterisk inside a protein node means the selected protein has more available PTMs than are currently shown on that node. It does not indicate multiple protein choices. CST uses the same PTM-overflow meaning.
- Sites use a stable list: regulatory annotations first, then largest absolute change across the configured comparisons, then numeric site position for ties. The display limit controls initial visibility; additional sites remain available in the PTM menu. Explicit member selections and recovered sites are preserved in CST state.

See [approved display rules](docs/validation/APPROVED_RULES.md) and [historical validation results and coverage limits](docs/validation/REPAIR_NOTES.md).

## Run the validation suite

The suite checks the current working tree against known inputs. It verifies protein and PTM selection, comparison alignment, and pathway rendering across CST, KEGG, and WikiPathways. It also tests upload workflows, custom layouts, exports, and enrichment calculations and jobs.

For first-time setup and a description of each test, see the [validation guide](validation/README.md). Once the validation environment is ready, run this command in PowerShell from the repository root.

```powershell
.\validation_artifacts\test_dependencies\python\Scripts\python.exe -B validation/run_tests.py
```

Each run writes its PDF, machine-readable summary (`summary.json`), and supporting evidence to a fresh folder under `validation_artifacts/current-*/`. The runner prints `Current-version PDF:` followed by the report path. Check `$LASTEXITCODE` when the command finishes. A value of **0** means all checks passed, **1** means an assertion failed, and **2** means an error or blocked check prevented a complete result.

## Configuration
Environment variables:
- `M5_HOST`: bind address (default `127.0.0.1`)
- `M5_PORT`: port (default `8004`)
- `M5_BUILD_GLOBAL_CATALOG_ON_STARTUP`: set to `1` to rebuild the protein catalog at startup
- `M5_TERMINAL_LOG_FILE`: path to write terminal logs


## Outputs and caches
- Downloaded pathways are cached under `stored_pathways\`.
- The app writes the latest pathway preview to `latest_preview.json` in the current session workspace. Use the viewer export controls to save a copy.

## Banned pathway audit
To build a manifest of pathways that appear in KEGG or WikiPathways catalogs but fail to download usable content, run:

```powershell
python MapKinase_WebApp\build_banned_pathways.py --source all --pretty
```

This writes `MapKinase_WebApp\index_files\pathway_banned_list.json`. The app uses that manifest to hide banned KEGG and WikiPathways entries from the pathway selectors.

## WikiPathways GitHub sync
To preload WikiPathways from the upstream GitHub repositories instead of downloading pathways one at a time through the API, run:

```powershell
python MapKinase_WebApp\sync_wikipathways_github_cache.py --pretty
```

This clones or updates:
- `wikipathways/wikipathways-database`
- `wikipathways/wikipathways-assets`

and syncs the pathway files into `stored_pathways\wikipathways\<species>\...`.

Useful options:
- `--org hsa --org mmu` to limit the sync to selected organisms from `species_ref_list.csv`
- `--max-pathways 25` for a small test run
- `--skip-fetch` to reuse an existing local clone without pulling updates first

After the sync, Map-Kinase will use local cached WikiPathways GPML files automatically, and can display an SVG background with a PNG fallback.

## KEGG REST cache sync
To preload KEGG KGML and PNG pathway files for selected organisms, run:

```powershell
python MapKinase_WebApp\sync_kegg_rest_cache.py --org hsa --org mmu --pretty
```

The sync writes runtime-ready files to `stored_pathways\kegg\<org>\`. Valid
existing files are reused automatically.

Useful options:
- `--max-pathways 25` to process at most 25 pathways per organism
- `--refresh` to redownload files already present in the cache
- `--no-images` to download KGML without pathway PNG files
- `--request-interval 0.5` to use a slower request rate

KEGG REST access is restricted to academic users. The sync runs serially and
defaults to 0.4 seconds between requests to remain below KEGG's limit of three
requests per second. Generated KEGG pathway files remain subject to KEGG's
terms and are not covered by the Map-Kinase MIT License.

## License

The original Map-Kinase source code is distributed under the MIT License.
See the LICENSE file for details.

Map-Kinase incorporates or accesses pathway and annotation information
from third-party resources. Those materials are not covered by the
Map-Kinase MIT License and remain subject to the terms of their
respective providers.
