"""Map Human UniProt IDs to Mouse and Rat and write qualifying Swiss-Prot alternatives to a TSV."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import requests

from ensembl_mapper import chunks, run_pipeline
from uniprot import ACCESSION, lookup_ortholog_batch


SNAPSHOT = Path(__file__).resolve().parent / "data" / "hsa_uniprot_map_ortholog_map_long.tsv.gz"
BATCH_SIZE = 50
UNIPROT_BATCH_SIZE = 20
SPECIES = ("Mouse", "Rat")
HUMAN_INPUT = "Human UniProt (input)"
HUMAN_RESOLVED = "Human UniProt (resolved)"
HUMAN_FIELDS = (HUMAN_RESOLVED, "Human gene", "Human protein name", "Human Ensembl gene")
OUTPUT_FIELDS = (
    HUMAN_INPUT, *HUMAN_FIELDS, "Species", "Target gene", "Target Ensembl gene", "Target Ensembl protein",
    "Orthology type", "Ensembl % identity", "Ensembl mapping status", "Original UniProt", "UniProtKB status",
    "Added Swiss-Prot IDs", "Swiss-Prot lookup status", "Ortholog lookup status",
)


def read_human_ids(path: Path) -> list[str]:
    unique = {}
    with path.open(encoding="utf-8-sig") as handle:
        for line_number, line in enumerate(handle, 1):
            accession = line.strip().upper()
            if not accession:
                continue
            if not ACCESSION.fullmatch(accession):
                raise ValueError(f"{path}, line {line_number} has an invalid UniProt accession ({accession!r}).")
            unique[accession] = None
    if not unique:
        raise ValueError(f"{path} contains no UniProt accessions.")
    return list(unique)


def read_ensembl_tsv(path: Path, human_ids: list[str]) -> dict[str, list[dict[str, str]]]:
    requested = set(human_ids)
    exact = defaultdict(list)
    resolved = defaultdict(list)
    required = {HUMAN_INPUT, HUMAN_RESOLVED,
                *(f"{species} {field}" for species in SPECIES for field in ("gene", "UniProt", "Ensembl gene"))}
    open_file = gzip.open if path.suffix.lower() == ".gz" else open
    with open_file(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} is missing TSV columns ({', '.join(sorted(missing))}).")
        for row in reader:
            original = (row[HUMAN_INPUT] or "").strip().upper()
            primary = (row[HUMAN_RESOLVED] or "").strip().upper()
            if original not in requested and primary not in requested:
                continue
            if any(row[column] is None for column in required):
                raise ValueError(f"{path}, line {reader.line_num} is missing TSV values.")
            source = {column: (value or "").strip() for column, value in row.items() if column is not None}
            source[HUMAN_RESOLVED] = primary
            if original in requested:
                exact[original].append(source)
            if primary in requested:
                resolved[primary].append(source)
    return {accession: exact.get(accession) or resolved[accession]
            for accession in human_ids if accession in exact or accession in resolved}


def map_missing_ids(human_ids: list[str]) -> dict[str, list[dict[str, str]]]:
    print(f"Looking up {len(human_ids)} Human IDs missing from the mapping file.", flush=True)
    try:
        with TemporaryDirectory(prefix="ortholog-ensembl-") as directory:
            path = Path(directory)
            input_file = path / "human_ids.txt"
            input_file.write_text("\n".join(human_ids) + "\n", encoding="utf-8")
            long_file, _ = run_pipeline(str(input_file), str(path / "ensembl"), log=lambda msg: print(msg, flush=True))
            return read_ensembl_tsv(Path(long_file), human_ids)
    except (OSError, ValueError, requests.RequestException, KeyError, TypeError, AttributeError, csv.Error) as error:
        print(f"Ensembl mapping could not be completed ({error}).", file=sys.stderr)
        return {}


def species_rows(human: str, species: str, sources: list[dict[str, str]], *, mapping_failed: bool):
    unique = {}
    placeholder = None
    for source in sources or [{}]:
        status = source.get(f"{species} protein mapping status", "")
        base = {
            HUMAN_INPUT: human,
            **{column: source.get(column, "") for column in HUMAN_FIELDS},
            "Species": species,
            "Target gene": source.get(f"{species} gene", ""),
            "Target Ensembl gene": source.get(f"{species} Ensembl gene", ""),
            "Target Ensembl protein": source.get(f"{species} Ensembl protein", ""),
            "Orthology type": source.get(f"{species} orthology type", ""),
            "Ensembl % identity": source.get(f"{species} Ensembl % identity", source.get(f"{species} % identity", "")),
            "Ensembl mapping status": status,
        }
        gene = base["Target Ensembl gene"] or base["Target gene"]
        protein = base["Target Ensembl protein"]
        accessions = [accession.strip().upper() for accession in source.get(f"{species} UniProt", "").split(";")
                      if accession.strip()]
        for accession in accessions or [""]:
            if mapping_failed or status.endswith("_lookup_failed"):
                outcome = "lookup_failed"
            elif accession:
                outcome = "mapped"
            elif gene or protein:
                outcome = "gene_only"
            else:
                outcome = "unmapped"

            row = {**base, "Original UniProt": accession, "Ortholog lookup status": outcome}
            if outcome != "unmapped":
                key = (base[HUMAN_RESOLVED], base["Human Ensembl gene"], gene, protein, accession)
                previous = unique.setdefault(key, row)
                if outcome == "lookup_failed":
                    previous.update(row)
            elif placeholder is None:
                placeholder = row
    if unique:
        yield from unique.values()
    else:
        yield placeholder


def write_mappings(output: Path, human_ids: list[str], sources: dict[str, list[dict[str, str]]]) -> int:
    lookups = {}
    rows_written = additions = incomplete = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".ortholog-output-", dir=output.parent) as directory:
        staged = Path(directory) / output.name
        with staged.open("w", encoding="utf-8", newline="") as handle, ThreadPoolExecutor(max_workers=8) as pool:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for batch_number, batch in enumerate(chunks(human_ids, BATCH_SIZE), 1):
                print(f"Checking UniProt for batch {batch_number} ({len(batch)} Human IDs).", flush=True)
                rows = [row for human in batch for species in SPECIES
                        for row in species_rows(human, species, sources.get(human, []), mapping_failed=human not in sources)]
                pending = list(dict.fromkeys((row["Species"], row["Original UniProt"]) for row in rows if row["Original UniProt"]))
                pending = [key for key in pending if key not in lookups]
                for results in pool.map(lookup_ortholog_batch, chunks(pending, UNIPROT_BATCH_SIZE)):
                    lookups.update(results)
                    for (species, accession), result in results.items():
                        if result.error:
                            print(f"{species} {accession} {result.error}", file=sys.stderr)

                for row in rows:
                    result = lookups.get((row["Species"], row["Original UniProt"]))
                    row["UniProtKB status"] = result.entry_status if result else "not_applicable"
                    row["Swiss-Prot lookup status"] = result.isoform_status if result else "not_applicable"
                    row["Added Swiss-Prot IDs"] = ";".join(result.added_ids) if result else ""
                    if result:
                        additions += len(result.added_ids)
                    if "lookup_failed" in (row["Ortholog lookup status"], row["UniProtKB status"], row["Swiss-Prot lookup status"]):
                        incomplete += 1
                    writer.writerow(row)
                    rows_written += 1
        staged.replace(output)
    print(f"Wrote {rows_written} rows to {output} with {additions} Swiss-Prot additions and {incomplete} incomplete rows.")
    return 2 if incomplete else 0


def run(input_file: Path, output: Path, ensembl_tsv: Path = SNAPSHOT) -> int:
    if output.suffix.lower() != ".tsv" or output.resolve() in {input_file.resolve(), ensembl_tsv.resolve()}:
        raise ValueError("Choose a .tsv output path separate from both input files.")
    human_ids = read_human_ids(input_file)
    sources = read_ensembl_tsv(ensembl_tsv, human_ids)
    print(f"Found {len(sources)} of {len(human_ids)} Human IDs in {ensembl_tsv.name}.", flush=True)
    missing = [accession for accession in human_ids if accession not in sources]
    for batch in chunks(missing, BATCH_SIZE):
        sources.update(map_missing_ids(batch))
    return write_mappings(output, human_ids, sources)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, metavar="FILE", help="UTF-8 text file with one Human accession per line")
    parser.add_argument("--output", required=True, type=Path, metavar="FILE", help="Path for the output TSV")
    parser.add_argument("--ensembl-tsv", default=SNAPSHOT, type=Path, metavar="FILE", help="Use this long TSV or TSV.GZ instead of the bundled snapshot")
    args = parser.parse_args()
    try:
        return run(args.input, args.output, args.ensembl_tsv)
    except (OSError, ValueError, csv.Error) as error:
        print(error, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
