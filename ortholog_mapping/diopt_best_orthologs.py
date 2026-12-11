"""Query DIOPT v10 for the best AGR-supported mouse and rat orthologs of human UniProt IDs."""

import argparse
import csv
from pathlib import Path
import re
import sys

from bs4 import BeautifulSoup
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


DIOPT_URL = "https://www.flyrnai.org/cgi-bin/DRSC_orthologs.pl"
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
# The sources marked with * under "AGR (Sources with *)" in DIOPT v10.
AGR_SOURCES = (
    "Compara", "HGNC", "Hieranoid", "Inparanoid", "OMA", "OrthoFinder",
    "OrthoInspector", "Panther", "Phylome", "SonicParanoid", "ZFIN",
)
SPECIES = {"mouse": ("10090", "Mouse"), "rat": ("10116", "Rat")}
LOCAL_SPECIES = {"mouse": "mmu", "rat": "rno"}
ACCESSION = re.compile(r"[A-Z0-9]{6,10}(?:-[1-9][0-9]*)?")
RAW_FIELDS = (
    "Input Order", "Search Term", "Input GeneID", "HGNCID", "Input Gene Symbol",
    "Output Species", "Output GeneID", "Target species Gene ID", "Output Gene Symbol",
    "Ensembl ID (link HPA)", "DIOPT Score", "Weighted Score", "Rank",
    "Best Score", "Best Score Reverse", "Prediction Derived From",
    "Alignment & Scores", "Feedback", "Gene Details",
)
FIELDS = (
    "Human UniProt", "Human NCBI Gene ID", "Human gene", "Species",
    "Target NCBI Gene ID", "Target gene", "Target UniProt", "Target UniProt review status",
    "Local enrichment mapping", "DIOPT score",
    "Weighted score", "Rank", "Best score forward", "Best score reverse",
    "AGR sources supporting match", "Status", "DIOPT version", "DIOPT filter",
    "AGR sources selected", *(f"DIOPT result: {field}" for field in RAW_FIELDS),
)


def session():
    result = requests.Session()
    retries = Retry(total=3, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504),
                    allowed_methods=("GET", "POST"))
    result.mount("https://", HTTPAdapter(max_retries=retries))
    result.headers.update({"User-Agent": "MapKinase-DIOPT-ortholog-mapper/1.0"})
    return result


def read_ids(path):
    ids = []
    for number, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        accession = line.strip().upper()
        if not accession:
            continue
        if not ACCESSION.fullmatch(accession):
            raise ValueError(f"Invalid UniProt accession on line {number}: {accession}")
        if accession not in ids:
            ids.append(accession)
    if not ids:
        raise ValueError("Input file has no UniProt accessions")
    return ids


def query_diopt(client, accessions, species):
    taxon, label = SPECIES[species]
    data = [
        ("input_species", "9606"), ("output_species", taxon),
        # DIOPT splits the list only on CRLF, as a browser form sends it; plain LF reads as one term.
        ("search_fields", "Uniprot"), ("gene_list", "\r\n".join(accessions)),
        *(("search_datasets", source) for source in AGR_SOURCES),
        ("additional_filter", "Best"), ("submit", "Submit Search"),
    ]
    response = client.post(DIOPT_URL, data=data, timeout=90)
    response.raise_for_status()
    page = BeautifulSoup(response.text, "html.parser")
    summary = re.search(r"Your (\d+) query symbols mapped to (\d+) genes", page.get_text(" ", strip=True))
    if summary and int(summary.group(1)) != len(accessions):
        raise ValueError(f"DIOPT read {summary.group(1)} of {len(accessions)} submitted IDs for {label}")
    table = page.select_one("#results-table")
    if table is None:
        # A batch in which no ID matches a gene comes back with a summary line and no table.
        if summary and summary.group(2) == "0":
            return []
        raise ValueError(f"DIOPT returned no recognizable results table for {label}")
    headings = [cell.get_text(" ", strip=True) for cell in table.select("thead tr")[-1].select("th")]
    required = {"Search Term", "Input GeneID", "Input Gene Symbol", "Output GeneID",
                "Output Gene Symbol", "DIOPT Score", "Weighted Score", "Rank",
                "Best Score", "Best Score Reverse", "Prediction Derived From"}
    if not required.issubset(headings):
        raise ValueError(f"DIOPT results columns changed for {label}: {headings}")
    rows = []
    for tr in table.select("tbody tr"):
        values = [cell.get_text(" ", strip=True) for cell in tr.select("td")]
        if len(values) != len(headings):
            continue
        item = dict(zip(headings, values))
        item["Target species Gene ID"] = next(
            (item[heading] for heading in headings if heading.endswith("Species Gene ID")), ""
        )
        if item["Search Term"].upper() in accessions and item["Output GeneID"].isdigit():
            rows.append(item)
    return rows


def best_row(rows):
    # DIOPT's Best filter can retain ties; choose one deterministically.
    return sorted(rows, key=lambda row: (
        -float(row["DIOPT Score"] or 0),
        -float(row["Weighted Score"] or 0),
        -(row["Best Score Reverse"].lower() == "yes"),
        int(row["Output GeneID"]),
    ))[0]


def local_gene_map(species, mapping_dir):
    """Return accessions and Entrez IDs from the table used by CST enrichment."""
    code = LOCAL_SPECIES[species]
    path = mapping_dir / f"{code}_id_mapping_table.txt"
    if not path.is_file():
        path = mapping_dir / f"{code}_mapping_table.txt"
    if not path.is_file():
        return None
    accessions = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            accession = str(row.get("Uniprot_ID") or "").strip().upper()
            if not ACCESSION.fullmatch(accession):
                continue
            genes = {token for token in re.split(r"[,;\s]+", row.get("Entrez Gene") or "") if token.isdigit()}
            primary = str(row.get(f"KEGG_{code}") or "").strip()
            if primary.startswith(f"{code}:") and primary.split(":", 1)[1].isdigit():
                genes.add(primary.split(":", 1)[1])
            accessions.setdefault(accession, set()).update(genes)
    return accessions


def target_uniprot(client, gene_id, taxon, local_genes=None):
    response = client.get(UNIPROT_URL, params={
        "query": f"xref:GeneID-{gene_id} AND organism_id:{taxon}",
        "fields": "accession,reviewed,xref_geneid,annotation_score,protein_existence",
        "format": "json", "size": 100,
    }, timeout=30)
    response.raise_for_status()
    candidates = [entry for entry in response.json().get("results", [])
                  if any(ref.get("database") == "GeneID" and ref.get("id") == gene_id
                         for ref in entry.get("uniProtKBCrossReferences", []))]
    if not candidates:
        return "", "", "gene_only"
    # Prefer accessions the local enrichment mapper can resolve to this target
    # gene, then reviewed status and UniProt's evidence/annotation scores.
    def locally_compatible(entry):
        return local_genes is not None and gene_id in local_genes.get(entry["primaryAccession"], ())

    best = min(candidates, key=lambda entry: (
        not locally_compatible(entry) if local_genes is not None else False,
        entry.get("entryType") != "UniProtKB reviewed (Swiss-Prot)",
        -float(entry.get("annotationScore") or 0),
        int(str(entry.get("proteinExistence") or "9").split(":", 1)[0]),
        entry["primaryAccession"],
    ))
    review_status = "reviewed" if best.get("entryType") == "UniProtKB reviewed (Swiss-Prot)" else "unreviewed"
    local_status = ("not_available" if local_genes is None else
                    "compatible" if locally_compatible(best) else "not_in_local_mapping")
    return best["primaryAccession"], review_status, local_status


def run(input_path, output_path, species, mapping_dir=None):
    ids = read_ids(input_path)
    client = session()
    mapping_dir = Path(mapping_dir) if mapping_dir is not None else (
        Path(__file__).resolve().parents[1] / "MapKinase_WebApp" / "annotation_files"
    )
    local_maps = {target: local_gene_map(target, mapping_dir) for target in species}
    output = []
    uniprot_cache = {}
    for target in species:
        taxon, label = SPECIES[target]
        # Small batches keep DIOPT's HTML response manageable.
        for start in range(0, len(ids), 25):
            batch = ids[start:start + 25]
            matches = query_diopt(client, batch, target)
            for accession in batch:
                candidates = [row for row in matches if row["Search Term"].upper() == accession]
                record = dict.fromkeys(FIELDS, "")
                record.update({"Human UniProt": accession, "Species": label,
                               "DIOPT version": "10", "DIOPT filter": "Best",
                               "AGR sources selected": ", ".join(AGR_SOURCES),
                               "Status": "unmapped" if not candidates else "mapped"})
                if candidates:
                    match = best_row(candidates)
                    gene_id = match["Output GeneID"]
                    key = (gene_id, taxon)
                    if key not in uniprot_cache:
                        uniprot_cache[key] = target_uniprot(client, gene_id, taxon, local_maps[target])
                    record.update({
                        "Human NCBI Gene ID": match["Input GeneID"],
                        "Human gene": match["Input Gene Symbol"],
                        "Target NCBI Gene ID": gene_id,
                        "Target gene": match["Output Gene Symbol"],
                        "Target UniProt": uniprot_cache[key][0],
                        "Target UniProt review status": uniprot_cache[key][1],
                        "Local enrichment mapping": uniprot_cache[key][2],
                        "DIOPT score": match["DIOPT Score"],
                        "Weighted score": match["Weighted Score"],
                        "Rank": match["Rank"],
                        "Best score forward": match["Best Score"],
                        "Best score reverse": match["Best Score Reverse"],
                        "AGR sources supporting match": match["Prediction Derived From"],
                        "Status": "mapped" if uniprot_cache[key][0] else "gene_only",
                    })
                    record.update({f"DIOPT result: {field}": match.get(field, "") for field in RAW_FIELDS})
                output.append(record)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    return len(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="UTF-8 text file, one human UniProt accession per line")
    parser.add_argument("--output", required=True, type=Path, help="Output TSV path")
    parser.add_argument("--species", nargs="+", choices=SPECIES, default=list(SPECIES), help="Target species (default: mouse rat)")
    parser.add_argument("--mapping-dir", type=Path, help="Directory containing local mmu/rno mapping tables (defaults to this repository's annotation_files)")
    args = parser.parse_args()
    try:
        count = run(args.input, args.output, args.species, mapping_dir=args.mapping_dir)
    except (OSError, ValueError, requests.RequestException) as error:
        parser.exit(1, f"DIOPT mapping failed: {error}\n")
    print(f"Wrote {count} rows to {args.output}")


if __name__ == "__main__":
    sys.exit(main())
