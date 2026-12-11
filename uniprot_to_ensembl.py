#!/usr/bin/env python3
"""Add Ensembl Gene IDs to a table containing UniProt accessions.

Uses the bundled human UniProt cross-reference table and does not contact a server.
"""

import argparse
import csv
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parent
DEFAULT_MAPPING = ROOT / "MapKinase_WebApp" / "annotation_files" / "hsa_id_mapping_table.txt"


def normalized_header(headers, desired):
    target = desired.strip().casefold()
    return next((name for name in headers if name.strip().casefold() == target), None)


def split_values(value):
    return [item.strip() for item in re.split(r"[,;]", value or "") if item.strip()]


def load_index(mapping_path):
    index = {}
    with mapping_path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Mapping file is empty: {mapping_path}")
        uniprot_col = normalized_header(reader.fieldnames, "Uniprot_ID") or normalized_header(reader.fieldnames, "Entry")
        ensembl_col = normalized_header(reader.fieldnames, "Ensembl_Gene")
        if not uniprot_col or not ensembl_col:
            raise ValueError("Mapping file must contain Uniprot_ID (or Entry) and Ensembl_Gene columns.")
        for row in reader:
            ensembl_ids = [value for value in split_values(row.get(ensembl_col, ""))
                           if value.casefold() not in {"na", "n/a", "nan"}]
            for accession in split_values(row.get(uniprot_col, "")):
                index.setdefault(accession.casefold(), set()).update(ensembl_ids)
    return index


def convert(input_path, mapping_path, uniprot_column, output_column, output_path, delimiter):
    index = load_index(mapping_path)
    counts = {"mapped": 0, "multiple": 0, "unmapped": 0, "blank": 0}
    with input_path.open("r", newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("Input file needs a header row.")
        source_col = normalized_header(reader.fieldnames, uniprot_column)
        if not source_col:
            raise ValueError(f"Could not find the UniProt column '{uniprot_column}'.")
        if normalized_header(reader.fieldnames, output_column) or normalized_header(reader.fieldnames, "Ensembl_Mapping_Status"):
            raise ValueError("Input already has an output column; choose another --output-column or use a fresh input file.")
        fieldnames = list(reader.fieldnames) + [output_column, "Ensembl_Mapping_Status"]
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with output_path.open("w", newline="", encoding="utf-8") as target:
            writer = csv.DictWriter(target, fieldnames=fieldnames, delimiter=delimiter, extrasaction="ignore")
            writer.writeheader()
            for row in reader:
                accessions = split_values(row.get(source_col, ""))
                matches = set()
                for accession in accessions:
                    matches.update(index.get(accession.casefold(), set()))
                row[output_column] = "; ".join(sorted(matches))
                if not accessions:
                    status = "blank"
                    counts["blank"] += 1
                elif not matches:
                    status = "unmapped"
                    counts["unmapped"] += 1
                elif len(matches) > 1:
                    status = "multiple Ensembl Gene IDs"
                    counts["multiple"] += 1
                else:
                    status = "mapped"
                    counts["mapped"] += 1
                row["Ensembl_Mapping_Status"] = status
                writer.writerow(row)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="CSV or tab-delimited input file")
    parser.add_argument("--uniprot-column", default="Uniprot", help="Input column containing UniProt accessions")
    parser.add_argument("--output-column", default="Ensembl_Gene", help="Name for the added Ensembl Gene ID column")
    parser.add_argument("--mapping-file", type=Path, default=DEFAULT_MAPPING, help="Local UniProt cross-reference TSV")
    parser.add_argument("--output", type=Path, help="Output path; defaults to <input>_with_ensembl.<extension>")
    args = parser.parse_args()

    input_path = args.input.resolve()
    mapping_path = args.mapping_file.resolve()
    delimiter = "," if input_path.suffix.casefold() == ".csv" else "\t"
    output_path = args.output.resolve() if args.output else input_path.with_name(f"{input_path.stem}_with_ensembl{input_path.suffix or '.txt'}")
    try:
        counts = convert(input_path, mapping_path, args.uniprot_column, args.output_column, output_path, delimiter)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {output_path}")
    print(f"Mapped: {counts['mapped']:,}; multiple matches: {counts['multiple']:,}; unmapped: {counts['unmapped']:,}; blank: {counts['blank']:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
