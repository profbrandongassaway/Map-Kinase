# Runtime resources and the two Git ignore files

`.gitignore-public` preserves the public-facing rules. `.gitignore` is the active website version. This audit compares how the two files handle resources the app reads or features it provides.

## Pathway data omitted by the public rules

| Ignored path | How the app uses it | Effect if unavailable |
| --- | --- | --- |
| `stored_pathways/kegg/**` | `KeggAPI` reads cached KGML/XML and pathway PNGs here. The app can download missing files from KEGG when the service is reachable. | KEGG pathways may still load online, but the checked-in cache is absent; offline use and deployments without KEGG access cannot rely on these files. |
| `stored_pathways/wikipathways/**` | WikiPathways pathway assets are read from this directory by its API and index builder. The sync script populates the directory. | The checked-in pathway cache is absent. Availability depends on the app's remote retrieval path and network access. |

The public rules preserve nested directories and `.gitkeep` files for both pathway trees, but exclude the pathway data files themselves. The website rules leave these pathway files eligible for tracking.

## Annotation files and website rules

The public rules exclude the licensed annotation files below. The website rules allow the two active PhosphoSitePlus datasets, while continuing to ignore unused files inside the downloaded `phosphositeplus_files` folder.

| Path | How the app uses it | Website rule |
| --- | --- | --- |
| `MapKinase_WebApp/annotation_files/phosphositeplus_files/Regulatory_sites.gz` | Loaded by the PTM regulatory-sites feature. The loader also accepts the annotation directory root. | Eligible for tracking; the loader checks this subfolder first. |
| `MapKinase_WebApp/annotation_files/phosphositeplus_files/Kinase_Substrate_Dataset.gz` | Loaded by the kinase-substrate feature. The loader also accepts the annotation directory root. | Eligible for tracking; the loader checks this subfolder first. |
| `MapKinase_WebApp/annotation_files/Regulatory_sites.gz` and `Kinase_Substrate_Dataset.gz` | Supported fallback locations for the same two active features. | Eligible for tracking. These files already exist on `byu/main`. |
| Root `Acetylation_site_dataset.gz`, `Phosphorylation_site_dataset.gz`, `Ubiquitination_site_dataset.gz` | No direct runtime load of these exact files was found in the current Python code scan. | Remain ignored by the website rules. |
| Other files under `phosphositeplus_files/` | No direct runtime load found for the additional downloaded datasets. | Remain ignored by the website rules. |
| `MapKinase_WebApp/annotation_files/uniprot_human_function_annotations.tsv` | Read by human-mapping and pathway-label mapping code when available. | Eligible for tracking; already present on `byu/main`. |

The source files are licensed datasets. This audit records their technical use and the user's requested website-repository treatment.

## Generated caches excluded by public rules

| Ignored path | Role | Required to start? |
| --- | --- | --- |
| `.kegg_cache/` | Local KEGG sync/build cache. | No; it is a rebuildable cache. The app's stored pathway files are a separate path listed above. |
| `.wikipathways_cache/` | Local WikiPathways sync/build cache. | No; it is a rebuildable cache. The app's stored pathway files are a separate path listed above. |
| `MapKinase_WebApp/cache/global_protein_catalog.json` | Generated protein catalog used to speed up catalog access. `ensure_global_protein_catalog` builds it if it is missing. | No; it can be regenerated, though generation may take time. |

The website rules leave these cache paths eligible, but they are generated and were not included in the prepared change set.

## Relevant exclusions that are not missing pathway data

- The public rules ignore several test and smoke-script filename patterns; the website rules allow validation sources to be tracked.
- `.venv*`, `venv/`, `env/`, `ENV/`, `build`, and `dist` are local environments or build outputs.
- Session workspaces, session logs, preview JSON, and validation output are local/generated artifacts, not website pathway source data.
- Several project and reviewer documents and tools are excluded (`docs/`, `reviewer_docs/`, `/cst_mapping_editor/`, `/experiments/gcr_ssgsea3/`, and named local scripts). `experiments/gcr_ssgsea3` is not a production runtime dependency. The standard validation runner does not invoke the optional real-data parity benchmark. Its processed input and frozen reference subset now lives under `validation/pathway_enrichment_benchmark/awasthi`, so that benchmark no longer reads from the ignored experiment directory.

## Data not excluded by these rules

- `stored_pathways/cst/**` is not excluded by the pathway ignore rules. CST pathway `.ai` and `.mapkinase.json` files remain eligible for Git tracking.
- `stored_pathways/hmdb_metabolites_parsed.csv` is not ignored by the website `.gitignore`; it is tracked using Git LFS via `.gitattributes`. A fresh checkout needs the LFS object available (for example, through Git LFS pull) for metabolite pathway matching.
- The species mapping/conversion tables under `MapKinase_WebApp/annotation_files/` are not covered by the licensed-dataset ignore rules and are used by pathway mapping features.

## Scope and verification

This comparison is based on both ignore files, `git check-ignore`, and a source scan of `MapKinase_WebApp` for the named pathway and annotation resources. Some files are read only for optional features or when a local workflow enables them. The extra root annotation datasets listed above were not found as direct runtime loads, so the website rules continue to ignore them.
