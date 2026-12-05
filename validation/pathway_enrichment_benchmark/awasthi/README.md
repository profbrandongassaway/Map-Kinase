# Awasthi ssGSEA parity inputs

These files are the processed inputs and frozen native reference results used only by the optional real-data parity command in `validation/benchmark_pathway_enrichment.py --awasthi`. They are not needed by the live Map-Kinase app or the standard validation suite.

Run from the repository root with the validation environment:

```powershell
& .\validation_artifacts\test_dependencies\python\Scripts\python.exe -B -m validation.benchmark_pathway_enrichment --awasthi
```

`inputs/` contains two identifier audits and the 16 processed site-effect tables for two normalization variants, four tissues, and two comparisons. `reference/` contains the matching frozen pathway-score tables and run settings. The benchmark writes its comparison report under `validation_artifacts/pathway_enrichment/`.

The processed tables originate from the supplied Awasthi mouse phosphoproteomics exports. Their source SHA-256 values recorded by the research workflow are:

| Export | SHA-256 |
| --- | --- |
| `Awasthi_phos_phosprotnorm.txt` | `ed8511a81a99322ce08966a0a202dd2cb864d24867c77332daafd6e9188271a7` |
| `Awasthi_phos_noNorm.txt` | `f9cf6caa39f6fb4506d7934c6a1bb96121e15d76fb71e32e066d5913fca3e0ea` |

The original research experiment and raw input exports remain under `experiments/gcr_ssgsea3`; this validation subset is sufficient to reproduce the parity check without importing code or data from that ignored directory.
