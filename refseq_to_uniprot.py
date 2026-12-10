#!/usr/bin/env python3
"""Add UniProt accessions to a table containing RefSeq protein accessions.

Uses the tab-delimited UniProt cross-reference tables distributed with this
repository. Requires only Python's standard library.
"""

import argparse
import csv
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parent
MAP_DIR = ROOT / "MapKinase_WebApp" / "annotation_files"
SPECIES_FILES = {
    "human": "hsa_id_mapping_table.txt",
    "hsa": "hsa_id_mapping_table.txt",
    "mouse": "mmu_mapping_table.txt",
    "mmu": "mmu_mapping_table.txt",
    "rat": "rno_mapping_table.txt",
    "rno": "rno_mapping_table.txt",
    "fly": "dme_mapping_table.txt",
    "dme": "dme_mapping_table.txt",
    "yeast": "sce_mapping_table.txt",
    "sce": "sce_mapping_table.txt",
}


def normalized_header(row, desired):
    wanted = desired.strip().casefold()
    return next((name for name in row if name.strip().casefold() == wanted), None)


def split_ids(value):
    return [part.strip() for part in re.split(r"[,;]", value or "") if part.strip()]


def refseq_base(identifier):
    return re.sub(r"\.\d+$", "", identifier.strip())


def load_index(path):
    exact = {}
    unversioned = {}
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Mapping file is empty: {path}")
        refseq_column = normalized_header(reader.fieldnames, "RefSeq")
        uniprot_column = normalized_header(reader.fieldnames, "Uniprot_ID") or normalized_header(reader.fieldnames, "Entry")
        if not refseq_column or not uniprot_column:
            raise ValueError("Mapping file must contain RefSeq and UniProt accession columns.")
        for row in reader:
            accessions = split_ids(row.get(uniprot_column, ""))
            for refseq in split_ids(row.get(refseq_column, "")):
                exact.setdefault(refseq.casefold(), set()).update(accessions)
                # An unversioned RefSeq input may match any version in this table.
                if not re.search(r"\.\d+$", refseq):
                    unversioned.setdefault(refseq_base(refseq).casefold(), set()).update(accessions)
                else:
                    unversioned.setdefault(refseq_base(refseq).casefold(), set()).update(accessions)
    return exact, unversioned


def convert(input_path, mapping_path, refseq_column, output_column, output_path, delimiter):
    exact, unversioned = load_index(mapping_path)
    with input_path.open("r", newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("Input file needs a header row.")
        source_refseq_column = normalized_header(reader.fieldnames, refseq_column)
        if not source_refseq_column:
            raise ValueError(f"Could not find the RefSeq column '{refseq_column}'.")
        if normalized_header(reader.fieldnames, output_column):
            raise ValueError(f"Input already has a '{output_column}' column; choose another --output-column.")
        fieldnames = list(reader.fieldnames) + [output_column, "UniProt_Mapping_Status"]
        output_path.parent.mkdir(parents=True, exist_ok=True)
        counts = {"mapped": 0, "multiple": 0, "unmapped": 0, "blank": 0}
        with output_path.open("w", newline="", encoding="utf-8") as target:
            writer = csv.DictWriter(target, fieldnames=fieldnames, delimiter=delimiter, extrasaction="ignore")
            writer.writeheader()
            for row in reader:
                ids = split_ids(row.get(source_refseq_column, ""))
                results = set()
                for refseq in ids:
                    hits = exact.get(refseq.casefold())
                    if hits is None and not re.search(r"\.\d+$", refseq):
                        hits = unversioned.get(refseq_base(refseq).casefold(), set())
                    results.update(hits or ())
                row[output_column] = "; ".join(sorted(results))
                if not ids:
                    status = "blank"
                    counts["blank"] += 1
                elif not results:
                    status = "unmapped"
                    counts["unmapped"] += 1
                elif len(results) > 1:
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
    parser.add_argument("input", type=Path, help="CSV or TSV input file")
    parser.add_argument("--refseq-column", default="RefSeq", help="Input column containing RefSeq protein IDs")
    parser.add_argument("--output-column", default="UniProt_ID", help="Name for the added UniProt accession column")
    parser.add_argument("--species", choices=sorted(SPECIES_FILES), default="human", help="Select the bundled species mapping table")
    parser.add_argument("--mapping-file", type=Path, help="Use a different UniProt mapping TSV")
    parser.add_argument("--output", type=Path, help="Output path; defaults to <input>_with_uniprot.<extension>")
    args = parser.parse_args()

    input_path = args.input.resolve()
    mapping_path = (args.mapping_file.resolve() if args.mapping_file else MAP_DIR / SPECIES_FILES[args.species])
    delimiter = "," if input_path.suffix.lower() == ".csv" else "\t"
    output_path = args.output.resolve() if args.output else input_path.with_name(f"{input_path.stem}_with_uniprot{input_path.suffix or '.tsv'}")
    try:
        counts = convert(input_path, mapping_path, args.refseq_column, args.output_column, output_path, delimiter)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {output_path}")
    print(f"Mapped: {counts['mapped']:,}; multiple matches: {counts['multiple']:,}; unmapped: {counts['unmapped']:,}; blank: {counts['blank']:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
