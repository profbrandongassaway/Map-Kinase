"""Species filtering against Map-Kinase's local organism mapping tables."""
from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any, Dict, Optional, Set, Tuple


def find_species_mapping_file(species_code: str, annotation_files_dir: str | Path) -> Path:
    """Resolve only the selected organism's local UniProt mapping table."""
    code = str(species_code or "").strip().lower()
    base = Path(annotation_files_dir)
    candidates = [base / f"{code}_id_mapping_table.txt", base / f"{code}_mapping_table.txt"]
    for path in candidates:
        if path.is_file():
            return path
    raise FileNotFoundError(
        f"No local UniProt mapping table is available for selected species '{code}'. "
        f"Checked: {', '.join(str(path) for path in candidates)}"
    )


def load_species_accessions(species_code: str, annotation_files_dir: str | Path) -> Set[str]:
    """Load accession membership from the selected species' mapping table only."""
    path = find_species_mapping_file(species_code, annotation_files_dir)
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise ValueError(f"Selected species mapping table is empty: {path}")
        columns = [str(value or "").strip().lower().replace(" ", "_") for value in header]
        accession_index = next(
            (idx for idx, value in enumerate(columns) if "uniprot" in value),
            0,
        )
        accessions: Set[str] = set()
        for row in reader:
            if accession_index >= len(row):
                continue
            accession = str(row[accession_index] or "").strip()
            if accession and accession.lower() not in {"na", "nan", "uniprotid", "uniprot_id", "uniprot-id"}:
                accessions.add(accession)
    if not accessions:
        raise ValueError(f"Selected species mapping table contains no UniProt IDs: {path}")
    return accessions


def filter_dataset_rows(
    dataset: Optional[Dict[str, Any]],
    species_accessions: Set[str],
    dataset_name: str,
    *,
    allow_canonical_isoforms: bool = False,
) -> Tuple[Optional[Dict[str, Any]], str, Dict[str, int]]:
    """Filter rows; warn only when over half of distinct IDs miss the local table."""
    if not dataset:
        return dataset, "", {"total": 0, "excluded": 0}
    rows = list(dataset.get("rows") or [])
    kept = []
    kept_indices = []
    excluded = 0
    input_accessions = set()
    allowed_accessions = {str(accession).strip().upper() for accession in species_accessions}

    def matches_species(accession):
        return accession in allowed_accessions or (
            allow_canonical_isoforms and re.sub(r"-\d+$", "", accession) in allowed_accessions
        )

    for row_index, row in enumerate(rows):
        accession = str(row[0] or "").strip() if row else ""
        aliases = [token.upper() for token in re.split(r"[;,|\s]+", accession) if token]
        input_accessions.update(aliases)
        if any(matches_species(alias) for alias in aliases):
            kept.append(row)
            kept_indices.append(row_index)
        else:
            excluded += 1
    filtered = dict(dataset)
    filtered["rows"] = kept
    for key in ('source_row_ids', 'source_row_numbers'):
        if key in dataset:
            if len(dataset[key]) != len(rows):
                raise ValueError('PTM row provenance no longer matches its source rows.')
            filtered[key] = [dataset[key][index] for index in kept_indices]
    unmatched = sum(not matches_species(accession) for accession in input_accessions)
    warning = (
        f"Organism selection check: {unmatched} of {len(input_accessions)} unique UniProt IDs "
        f"in the {dataset_name} dataset did not match the selected organism's local mapping reference. "
        "Check that the selected organism is correct. This is a reference-matching check, "
        "not a comparison with the organism's full proteome. "
        f"Excluded {excluded} of {len(rows)} {dataset_name} rows from analysis."
        if unmatched * 2 > len(input_accessions) else ""
    )
    return filtered, warning, {"total": len(rows), "excluded": excluded}
