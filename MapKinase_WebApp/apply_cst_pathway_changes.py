"""Preview or apply reviewed Human UniProt assignments and Mouse and Rat orthologs."""

import argparse
from collections import Counter
from contextlib import contextmanager
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

if __name__ == "__main__" and not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from MapKinase_WebApp.mk_cst_curation import (
    CST_NODE_MAPPING_FIELDS, CURATED_ASSIGNMENT, EXCLUDED_FROM_MAPPING, HUMAN_UNIPROT_IDS,
    LEGACY_CST_ORTHOLOGS, cst_ortholog_records, curated_mapping, normalize_cst_labels,
    normalize_cst_node_mappings, remove_cst_label_aliases, review_label_matches, saved_accessions, set_cst_node_mappings,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
CST_ROOT = PROJECT_ROOT / "stored_pathways" / "cst"
MAPPER = PROJECT_ROOT / "ortholog_mapping" / "map_orthologs.py"
LAST_PATHWAY = "Inflammasome Signaling.ai"
SPECIES = ("Mouse", "Rat")
ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]*)?")
REVIEW_FIELDS = {"uniprot_ids", "complex_components"}
ASSIGNMENT_FIELDS = {
    *CST_NODE_MAPPING_FIELDS, "suggested_gene_symbols", "suggestedGeneSymbols",
    "complex_components", CURATED_ASSIGNMENT, "mappingType", "mappingConfidence", "selectedUniprot",
}


@dataclass
class Pathway:
    key: str
    path: Path
    original: bytes
    state: dict
    nodes: dict[str, dict]


def is_mapping_node(node: dict) -> bool:
    return (
        str(node.get("mappingType") or node.get("mapping_type") or "").lower() not in {"shape", "text", "metabolite_dataset"}
        and str(node.get("shapeType") or node.get("shape_type") or "").lower() not in {"text", "legend"}
        and not node.get("isCompoundNode") and not node.get("isDrawingShape")
    )


def read_pathways(root: Path, *, through: str | None = LAST_PATHWAY) -> dict[str, Pathway]:
    artwork = sorted(root.rglob("*.ai"), key=lambda path: (path.stem.casefold(), path.as_posix().casefold()))
    pathways = {}
    for source in artwork:
        if not source.is_file():
            continue
        key = source.relative_to(root).as_posix()
        path = source.with_suffix(".mapkinase.json")
        if not source.resolve().is_relative_to(root) or not path.resolve().is_relative_to(root):
            raise ValueError(f"CST pathway resolves outside the catalog ({key}).")
        original = path.read_bytes()
        state = json.loads(original)
        if not isinstance(state, dict) or not isinstance(state.get("nodes"), list):
            raise ValueError(f"Missing node list in {path}.")
        nodes = {}
        seen = set()
        for index, node in enumerate(state["nodes"]):
            if not isinstance(node, dict):
                raise ValueError(f"Invalid node {index} in {path}.")
            node_id = str(node.get("id") or node.get("node_id") or "").strip()
            if node_id in seen or (not node_id and is_mapping_node(node)):
                raise ValueError(f"Missing or duplicate node ID at node {index} in {path}.")
            if node_id:
                seen.add(node_id)
            if is_mapping_node(node):
                nodes[node_id] = node
        pathways[key] = Pathway(key, path, original, state, nodes)
        if key == through:
            return pathways
    if through is None and pathways:
        return pathways
    raise ValueError(f"Could not find {through or 'any CST pathways'} in {root}.")


def valid_accessions(ids) -> bool:
    return isinstance(ids, list) and all(isinstance(value, str) and ACCESSION.fullmatch(value) for value in ids)


def complex_accessions(components: list[dict]) -> list[str]:
    seen = {}
    for component in components:
        if not isinstance(component, dict) or not isinstance(component.get("member_groups"), list):
            raise ValueError("Invalid complex component.")
        for group in component["member_groups"]:
            if not isinstance(group, dict) or not valid_accessions(group.get("candidate_uniprot_ids")):
                raise ValueError("Invalid complex members.")
            seen.update(dict.fromkeys(group["candidate_uniprot_ids"]))
    return list(seen)


def apply_assignment(node: dict, before: dict, changes: dict) -> bool:
    current = {"uniprot_ids": saved_accessions(node), "complex_components": node.get("complex_components") or []}
    remove_cst_label_aliases(current["complex_components"])
    curated = node.get(CURATED_ASSIGNMENT)
    for field in REVIEW_FIELDS & before.keys():
        if current[field] != before[field] and not (curated and field in changes and current[field] == changes[field]):
            raise ValueError(f"Saved {field} differ from the review baseline.")
    if ("complex_components" in changes and "complex_components" not in before
            and current["complex_components"] and current["complex_components"] != changes["complex_components"]):
        raise ValueError("Saved complex components differ from the review baseline.")
    final = {**current, **changes}
    accessions, components = final["uniprot_ids"], final["complex_components"]
    if (not valid_accessions(accessions) or len(accessions) != len(set(accessions))
            or not isinstance(components, list) or (components and complex_accessions(components) != accessions)):
        raise ValueError("Invalid Human accessions or complex membership.")
    if curated and current == final:
        return False
    node[HUMAN_UNIPROT_IDS] = accessions
    node["suggested_gene_symbols"] = []
    node.pop("suggestedGeneSymbols", None)
    if components:
        node["complex_components"] = components
    elif "complex_components" in changes:
        node.pop("complex_components", None)
    node[CURATED_ASSIGNMENT] = True
    node["mappingType"] = curated_mapping({**node, EXCLUDED_FROM_MAPPING: False})["mapping_type"]
    selected = str(node.get("selectedUniprot") or "").strip().upper()
    if selected and selected not in accessions:
        node["selectedUniprot"] = ""
    return True


def apply_human_reviews(pathways: dict[str, Pathway], review_file: Path) -> int:
    exported = json.loads(review_file.read_bytes())
    if not isinstance(exported, dict) or exported.get("schema_version") != 1 or not isinstance(exported.get("reviews"), list):
        raise ValueError(f"{review_file} is not a version 1 CST review export.")
    seen = set()
    updated = 0
    for review in exported["reviews"]:
        if (not isinstance(review, dict) or not isinstance(review.get("pathway_file"), str)
                or not isinstance(review.get("node_id"), str) or not isinstance(review.get("changes"), dict)
                or review.get("status") != "reviewed"):
            raise ValueError("Invalid CST review record.")
        key, node_id = review["pathway_file"], review["node_id"]
        identity = (key, node_id)
        if identity in seen:
            raise ValueError(f"Duplicate CST review for {key} [{node_id}].")
        seen.add(identity)
        if key not in pathways or not REVIEW_FIELDS.intersection(review["changes"]):
            continue
        node = pathways[key].nodes.get(node_id)
        before = review.get("before")
        changes = {field: value for field, value in review["changes"].items() if field in REVIEW_FIELDS}
        try:
            if not isinstance(before, dict) or not valid_accessions(before.get("uniprot_ids")):
                raise ValueError("The review is missing its Human accession baseline.")
            if node is None or not review_label_matches(node, review):
                raise ValueError("The node is missing or its label has changed.")
            remove_cst_label_aliases(before)
            remove_cst_label_aliases(changes)
            updated += apply_assignment(node, before, changes)
        except ValueError as error:
            raise ValueError(f"{key} [{node_id}] {error}") from error
    return updated


def pathway_accessions(pathway: Pathway) -> set[str]:
    ids = set()
    for node in pathway.nodes.values():
        if not node.get(EXCLUDED_FROM_MAPPING):
            ids.update(saved_accessions(node))
    invalid = sorted(value for value in ids if not ACCESSION.fullmatch(value))
    if invalid:
        raise ValueError(f"{pathway.key} has invalid saved Human accessions ({', '.join(invalid)}).")
    return ids


def read_orthologs(file: Path, human_ids: list[str]) -> dict:
    mappings = {human: {species: [] for species in SPECIES} for human in human_ids}
    seen = set()
    failures = set()
    statuses = ("Ortholog lookup status", "UniProtKB status", "Swiss-Prot lookup status")
    required = {
        "Human UniProt (input)", "Species", "Target gene", "Target Ensembl gene", "Target Ensembl protein",
        "Original UniProt", "Added Swiss-Prot IDs", *statuses,
    }
    with file.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("The ortholog mapper output is missing required columns.")
        for row in reader:
            human, species = row["Human UniProt (input)"], row["Species"]
            if human not in mappings or species not in SPECIES or any(row[field] is None for field in required):
                raise ValueError(f"Unexpected ortholog mapper row {reader.line_num}.")
            seen.add((human, species))
            original = row["Original UniProt"]
            if any(row[field] == "lookup_failed" for field in statuses):
                failures.add((human, species, original))
                continue
            status = row["Ortholog lookup status"]
            if status not in {"mapped", "gene_only", "unmapped"} or (status == "mapped") != bool(original):
                raise ValueError(f"Invalid ortholog mapping status on row {reader.line_num}.")
            added = row["Added Swiss-Prot IDs"].split(";") if row["Added Swiss-Prot IDs"] else []
            if (not valid_accessions(added) or (original and not ACCESSION.fullmatch(original))
                    or (added and (not original or row["UniProtKB status"] != "TrEMBL"
                                  or row["Swiss-Prot lookup status"] != "match_found"))):
                raise ValueError(f"Invalid ortholog accessions on row {reader.line_num}.")
            if status == "unmapped":
                continue
            entry = {"original_uniprot": original or None, "added_swiss_prot_ids": sorted(set(added))}
            for column, field in (("Target gene", "target_gene"), ("Target Ensembl gene", "ensembl_gene"),
                                  ("Target Ensembl protein", "ensembl_protein")):
                if row[column]:
                    entry[field] = row[column]
            group = mappings[human][species]
            if entry not in group:
                group.append(entry)
    missing = {(human, species) for human in human_ids for species in SPECIES} - seen
    if failures or missing:
        affected = [f"{human}/{species}" + (f" ({accession})" if accession else "")
                    for human, species, accession in sorted(failures)]
        affected.extend(f"{human}/{species} (missing)" for human, species in sorted(missing))
        raise ValueError(f"Ortholog mapping is incomplete for {len(affected)} results. {', '.join(affected)}")
    for species_map in mappings.values():
        for group in species_map.values():
            group.sort(key=lambda entry: (entry.get("ensembl_gene", ""), entry.get("ensembl_protein", ""),
                                          entry["original_uniprot"] or "", entry.get("target_gene", ""),
                                          entry["added_swiss_prot_ids"]))
    return mappings


def run_ortholog_mapper(human_ids: list[str]) -> dict:
    if not human_ids:
        return {}
    with tempfile.TemporaryDirectory(prefix="cst-orthologs-") as directory:
        path = Path(directory)
        source, destination = path / "human_ids.txt", path / "orthologs.tsv"
        source.write_text("\n".join(human_ids) + "\n", encoding="utf-8")
        result = subprocess.run(
            [sys.executable, "-B", str(MAPPER), "--input", str(source), "--output", str(destination)],
            check=False,
        )
        if result.returncode not in (0, 2) or not destination.is_file():
            raise ValueError(f"The ortholog mapper did not produce a TSV (exit code {result.returncode}).")
        mappings = read_orthologs(destination, human_ids)
        if result.returncode:
            raise ValueError(f"The ortholog mapper did not complete (exit code {result.returncode}).")
        return mappings


def replacement_bytes(pathway: Pathway) -> bytes | None:
    original = json.loads(pathway.original)
    updated = pathway.state
    aliases_removed = normalize_cst_labels(original)
    normalize_cst_labels(updated)
    normalize_cst_node_mappings(updated)
    if original == updated and not aliases_removed:
        return None
    if ({key: value for key, value in original.items() if key not in {"nodes", LEGACY_CST_ORTHOLOGS}} !=
            {key: value for key, value in updated.items() if key != "nodes"}
            or len(original["nodes"]) != len(updated["nodes"])):
        raise ValueError(f"Unexpected pathway changes in {pathway.key}.")
    for before, after in zip(original["nodes"], updated["nodes"]):
        if {key: value for key, value in before.items() if key not in ASSIGNMENT_FIELDS} != {
            key: value for key, value in after.items() if key not in ASSIGNMENT_FIELDS
        }:
            raise ValueError(f"Unexpected node changes in {pathway.key}.")
    contents = json.dumps(updated, ensure_ascii=False, indent=2, allow_nan=False).encode("utf-8")
    newline = b"\r\n" if b"\r\n" in pathway.original else b"\n"
    return contents.replace(b"\n", newline) + (newline if pathway.original.endswith(b"\n") else b"")


@contextmanager
def write_lock(root: Path):
    key = sha256(os.path.normcase(str(root)).encode("utf-8")).hexdigest()[:24]
    lock_file = Path(tempfile.gettempdir()) / f"cst-mapping-apply-{key}.lock"
    with lock_file.open("a+b") as handle:
        if os.name == "nt":
            import msvcrt

            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
            try:
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            fcntl.flock(handle, fcntl.LOCK_EX)
            yield


def stage_file(path: Path, contents: bytes) -> Path:
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp", delete=False) as handle:
        staged = Path(handle.name)
        try:
            handle.write(contents)
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            handle.close()
            staged.unlink(missing_ok=True)
            raise
    return staged


def write_pathways(pathways: dict[str, Pathway], replacements: dict[str, bytes]) -> None:
    staged = {}
    replaced = []
    try:
        for key, pathway in pathways.items():
            if pathway.path.read_bytes() != pathway.original:
                raise ValueError(f"Sidecar changed during the run ({key}).")
        for key, contents in replacements.items():
            staged[key] = stage_file(pathways[key].path, contents)
        for key, temp in staged.items():
            pathway = pathways[key]
            if pathway.path.read_bytes() != pathway.original:
                raise ValueError(f"Sidecar changed during the run ({key}).")
            os.replace(temp, pathway.path)
            replaced.append(key)
    except BaseException as error:
        rollback_errors = []
        for key in reversed(replaced):
            pathway = pathways[key]
            try:
                if pathway.path.read_bytes() != replacements[key]:
                    raise ValueError("Sidecar changed after replacement.")
                staged[key] = stage_file(pathway.path, pathway.original)
                os.replace(staged[key], pathway.path)
            except (OSError, ValueError) as rollback_error:
                rollback_errors.append(f"{key} ({rollback_error})")
        if rollback_errors:
            raise RuntimeError(f"{error} Could not restore {', '.join(rollback_errors)}.") from error
        raise
    finally:
        for temp in staged.values():
            temp.unlink(missing_ok=True)


def run(review_file: Path, cst_root: Path, *, write: bool) -> None:
    root = cst_root.resolve(strict=True)
    pathways = read_pathways(root)
    edits = apply_human_reviews(pathways, review_file)
    human_ids = sorted({human for pathway in pathways.values() for human in pathway_accessions(pathway)})
    print(f"Validated {edits} Human node edits across {len(pathways)} pathways. Mapping {len(human_ids)} distinct Human IDs.", flush=True)
    orthologs = run_ortholog_mapper(human_ids)
    for pathway in pathways.values():
        for node in pathway.state["nodes"]:
            accessions = saved_accessions(node)
            lookup = orthologs if is_mapping_node(node) and not node.get(EXCLUDED_FROM_MAPPING) else {}
            set_cst_node_mappings(node, accessions, cst_ortholog_records(accessions, lookup))
        pathway.state.pop(LEGACY_CST_ORTHOLOGS, None)
    replacements = {}
    for key, pathway in pathways.items():
        if (contents := replacement_bytes(pathway)) is not None:
            replacements[key] = contents
    original_counts, added_counts = Counter(), Counter()
    for groups in orthologs.values():
        for species, group in groups.items():
            original_counts[species] += sum(bool(entry["original_uniprot"]) for entry in group)
            added_counts[species] += sum(len(entry["added_swiss_prot_ids"]) for entry in group)
    for species in SPECIES:
        print(f"{species} mappings across distinct Human IDs include {original_counts[species]} original accessions "
              f"and {added_counts[species]} Swiss-Prot additions.")
    if write and replacements:
        with write_lock(root):
            write_pathways(pathways, replacements)
        print(f"Updated {len(replacements)} CST pathway files.")
    else:
        print(f"{'Ready to update' if not write else 'Updated'} {len(replacements)} CST pathway files.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reviews", required=True, type=Path, help="CST review export JSON")
    parser.add_argument("--cst-root", default=CST_ROOT, type=Path, help="CST catalog root")
    parser.add_argument("--write", action="store_true", help="Apply the staged edits to the pathway sidecars")
    args = parser.parse_args()
    try:
        run(args.reviews, args.cst_root, write=args.write)
    except (OSError, ValueError, RuntimeError, csv.Error) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
