#!/usr/bin/env python3
"""Add UniProt accessions to a table containing human Ensembl Gene IDs.

Uses the bundled UniProt cross-reference table and does not contact a server.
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


def normalize_ensembl(identifier):
    return re.sub(r"\.\d+$", "", identifier.strip()).casefold()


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
            accessions = split_values(row.get(uniprot_col, ""))
            for ensembl_id in split_values(row.get(ensembl_col, "")):
                if ensembl_id.casefold() not in {"na", "n/a", "nan"}:
                    index.setdefault(normalize_ensembl(ensembl_id), set()).update(accessions)
    return index


def convert(input_path, mapping_path, ensembl_column, output_column, output_path, delimiter):
    index = load_index(mapping_path)
    counts = {"mapped": 0, "multiple": 0, "unmapped": 0, "blank": 0}
    with input_path.open("r", newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("Input file needs a header row.")
        source_col = normalized_header(reader.fieldnames, ensembl_column)
        if not source_col:
            raise ValueError(f"Could not find the Ensembl column '{ensembl_column}'.")
        if normalized_header(reader.fieldnames, output_column) or normalized_header(reader.fieldnames, "UniProt_Mapping_Status"):
            raise ValueError("Input already has an output column; choose another --output-column or use a fresh input file.")
        fieldnames = list(reader.fieldnames) + [output_column, "UniProt_Mapping_Status"]
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with output_path.open("w", newline="", encoding="utf-8") as target:
            writer = csv.DictWriter(target, fieldnames=fieldnames, delimiter=delimiter, extrasaction="ignore")
            writer.writeheader()
            for row in reader:
                identifiers = split_values(row.get(source_col, ""))
                matches = set()
                for identifier in identifiers:
                    matches.update(index.get(normalize_ensembl(identifier), set()))
                row[output_column] = "; ".join(sorted(matches))
                if not identifiers:
                    status = "blank"
                    counts["blank"] += 1
                elif not matches:
                    status = "unmapped"
                    counts["unmapped"] += 1
                elif len(matches) > 1:
                    status = "multiple UniProt accessions"
                    counts["multiple"] += 1
                else:
                    status = "mapped"
                    counts["mapped"] += 1
                row["UniProt_Mapping_Status"] = status
                writer.writerow(row)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="CSV or tab-delimited input file")
    parser.add_argument("--ensembl-column", default="Ensembl Gene ID", help="Input column containing Ensembl Gene IDs")
    parser.add_argument("--output-column", default="UniProt_ID", help="Name for the added UniProt accession column")
    parser.add_argument("--mapping-file", type=Path, default=DEFAULT_MAPPING, help="Local UniProt cross-reference TSV")
    parser.add_argument("--output", type=Path, help="Output path; defaults to <input>_with_uniprot.<extension>")
    args = parser.parse_args()

    input_path = args.input.resolve()
    mapping_path = args.mapping_file.resolve()
    delimiter = "," if input_path.suffix.casefold() == ".csv" else "\t"
    output_path = args.output.resolve() if args.output else input_path.with_name(f"{input_path.stem}_with_uniprot{input_path.suffix or '.txt'}")
    try:
        counts = convert(input_path, mapping_path, args.ensembl_column, args.output_column, output_path, delimiter)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {output_path}")
    print(f"Mapped: {counts['mapped']:,}; multiple matches: {counts['multiple']:,}; unmapped: {counts['unmapped']:,}; blank: {counts['blank']:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
