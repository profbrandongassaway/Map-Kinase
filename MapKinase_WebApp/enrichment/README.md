# Opt-in pathway enrichment backend

`enrich` is inactive until explicitly called. It accepts the complete validated
signed comparison measurements, independently of any rendered pathway or viewer
settings. Protein and PTM measurements must already be on the intended fold-change
scale; this module does not derive protein effects from PTMs or normalize assays.

```python
from MapKinase_WebApp.enrichment import Config, enrich, from_table

# Input dictionaries use the existing validated headers/rows schema. Map the
# canonical comparison name to its actual header separately for each upload.
protein_input = from_table(
    protein_dataset, organism="mmu", accession_column="UniProtID",
    comparison_columns={"EGF": "C:EGF", "MEKi": "C:MEKi"},
)
ptm_input = from_table(
    ptm_dataset, organism="mmu", accession_column="UniprotID",
    site_column="Site Position", modification="phosphorylation",
    comparison_columns={"EGF": "C:EGF"},
    # Optional columns with genuine measurement/modified-peptide evidence:
    # measurement_id_column="Event ID", modified_peptide_column="Modified Peptide",
)
result = enrich(
    protein=protein_input, ptm=ptm_input, organism="mmu",
    comparisons=["EGF", "MEKi"], databases=("kegg", "wikipathways"),
    config=Config(seed=91), cancelled=lambda: False,
)
```

For the existing immutable `PTMDataset`, use `from_ptm_observations`, with an
explicit canonical-to-measurement-name mapping. Use every observation from the
complete upload, before viewer selection or site-display caps. Multiple uploads
can be represented by concatenating their adapted records into a
`MeasurementInput`, declaring the union of their comparison names and preserving
their dataset IDs. A missing value never borrows another comparison's value.

Each comparison independently selects a protein GC-max by finite absolute effect,
then lexical accession and input order. PTM selection never inspects that result.
No caller-supplied gene display label overrides accession mapping.

PTM identities: a supplied `measurement_id` asserts one measured event globally
within the submitted analysis; accession aliases of that event collapse to one
feature when gene/value agree, with every alias retained. Conflicting assignments
are excluded with an explicit audit reason. Without this evidence, the fallback
is dataset + reported accession set + modification + site + modified peptide.
Identical fallback records collapse; conflicting values are explicitly excluded.
Same modified-peptide evidence across different accession/site identities is
unresolved: default `ambiguity_policy="exclude"` records and excludes it.
`retain_reported` is an explicit sensitivity option. Distinct reported sites are
retained but labelled sequence-uniqueness unverified. No sequence equivalence is
inferred from equal or unequal coordinates. Independent uploads require distinct
dataset IDs; explicit shared measurement IDs are necessary to collapse a known
shared observation across uploads. Provenance row IDs alone do not establish
biological independence. Check `details` for all inclusion/exclusion decisions.

Output: `rows` retain every pathway/comparison/analysis, with ES, native NES,
sign-only direction, ranks, overlap/background counts, parameters, seed, status
and reason. `details` includes selected proteins, contributing PTM identities,
the complete feature/mapping audit and status counts. Raw feature provenance can
contain the caller's missing/nonfinite placeholders; serialize those with an
appropriate missing-value encoding if exposing them over JSON. Score rows use
`None` for undefined scores. No p-values, q-values or activation labels exist.

Call `service.rank_results(result["rows"], ["kegg"])` to filter and re-rank owned
results without changing scores/random draws. Rankings use absolute NES and stable
annotation order for exact ties, separately by analysis and comparison.

No global mutable cache, threads, processes, UI state or filesystem writes are
used. Resources may be supplied as a caller-owned `(Mapper, pathways)` bundle;
organisms are checked. The default loader uses existing organism-specific local
indexes and mapping tables for hsa/mmu/rno/dme/sce. A request reuses its mapper and
membership matrix across comparisons. Retaining a read-only resource bundle at
the caller level avoids repeated index loading; never cache mutable results
between sessions. Cancellation raises `InterruptedError`; unsuccessful requests
cannot mutate uploads, viewer state, or previous results.

The fixed validated settings are corrected area-under-RES, rank sample transform,
`z.score`, .75, native centered same-sign NES, ten distinct measured genes,
1,000 default row-bootstrap draws, and 32-draw bounded batches. All changed
backgrounds have their own bootstrap. Configurable draw/batch counts preserve the
native method; exact seeded reference equality requires identical batch size and
ordering, because retry draws consume RNG state. The original native 10-row
resample acceptance/200-attempt rule is separate from observed 10-gene eligibility.
Every bootstrap score must be finite for a score to be reported. No custom
same-sign-count cutoff or gene-size normalization is substituted.

Hard ceilings: 100,000 features per input, 5,000 pathways, 32 comparisons, 200,000
feature/comparison combinations and 40,000 result rows. Config can lower these.
They supplement the existing upload limits. Run substantial analyses in a
bounded application job mechanism when a future UI is added; this synchronous
backend does not introduce such a mechanism or connect to rendering.

Numerics were ported directly from the validated experimental native implementation;
Broad's license is retained in `LICENSE.ssGSEA3`. Production has no import from
`experiments/`. See `docs/pathway_enrichment_backend_implementation.md` at repo root
for validation, resource provenance, timings and limitations.
