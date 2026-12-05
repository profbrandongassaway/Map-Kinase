import json
import os
import re
import tempfile
from contextlib import contextmanager
from copy import deepcopy
from pathlib import Path

from MapKinase_WebApp.mk_cst_curation import EXCLUDED_FROM_MAPPING
from .catalog import Node, review_values

ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]*)?")
NODE_TEXT_FIELDS = {"display_label", "uniprot_ids", "note", "evidence_url"}


def parse_accessions(text: str) -> list[str]:
    ids = list(dict.fromkeys(item for item in re.split(r"[\s,;|/]+", text.strip().upper()) if item))
    invalid = [item for item in ids if not ACCESSION.fullmatch(item)]
    if invalid:
        raise ValueError(f"Invalid UniProt accession: {', '.join(invalid)}")
    return ids


def member_groups(components: list[dict]) -> list[tuple[str, dict]]:
    return [
        (f"{component.get('component_label') or 'Component'} · member {i}", group)
        for component in components
        for i, group in enumerate(component.get("member_groups") or [], 1)
    ]


def displayed_values(node: Node, review: dict | None) -> dict:
    return {**review_values(node.source), **(review or {}).get("changes", {})}


def node_excluded(node: Node, review: dict | None) -> bool:
    return (review or {}).get("excluded", bool(node.source.get(EXCLUDED_FROM_MAPPING)))


def edited_review(pathway: str, node: Node, existing: dict | None, fields: dict) -> dict:
    if (not isinstance(fields, dict) or fields.keys() - (NODE_TEXT_FIELDS | {"groups", "excluded", "is_complex"})
            or any(not isinstance(fields[field], str) for field in fields.keys() & NODE_TEXT_FIELDS)
            or ("excluded" in fields and type(fields["excluded"]) is not bool)
            or ("is_complex" in fields and type(fields["is_complex"]) is not bool)
            or ("groups" in fields and ("uniprot_ids" in fields or not _string_list(fields["groups"])))):
        raise ValueError("Invalid node edit fields.")
    current = review_values(node.source)
    before = {**current, **(existing or {}).get("before", {})}
    desired = displayed_values(node, existing)
    if "display_label" in fields:
        label = fields["display_label"].strip()
        if len(label) > 250 or (not label and desired["display_label"]):
            raise ValueError("Enter a display label of 1–250 characters.")
        desired["display_label"] = label
    if "groups" in fields:
        components = deepcopy(desired.get("complex_components") or [])
        stored_groups = member_groups(components)
        if not stored_groups or len(fields["groups"]) != len(stored_groups):
            raise ValueError("The complex members changed. Reopen the pathway.")
        aggregate = []
        for text, (_, group) in zip(fields["groups"], stored_groups):
            previous_ids = list(group.get("candidate_uniprot_ids") or [])
            ids = previous_ids if text.strip() == ", ".join(previous_ids) else parse_accessions(text)
            if ids != previous_ids:
                group["candidate_uniprot_ids"] = ids
                group["candidate_gene_symbols"] = []
            aggregate.extend(ids)
        if components != desired.get("complex_components"):
            desired["complex_components"] = components
            desired["uniprot_ids"] = list(dict.fromkeys(aggregate))
    elif "uniprot_ids" in fields:
        if member_groups(desired.get("complex_components") or []):
            raise ValueError("Edit accessions in their complex member groups.")
        text = fields["uniprot_ids"].strip()
        if text != ", ".join(desired["uniprot_ids"]):
            desired["uniprot_ids"] = parse_accessions(text)
    if fields.get("is_complex") is True and not desired.get("complex_components"):
        desired["uniprot_ids"] = list(dict.fromkeys(desired["uniprot_ids"]))
        source_components = before.get("complex_components") or []
        source_ids = list(dict.fromkeys(accession for _, group in member_groups(source_components)
                                       for accession in group.get("candidate_uniprot_ids", [])))
        desired["complex_components"] = source_components if source_components and source_ids == desired["uniprot_ids"] else [{
            "component_label": desired["display_label"] or "Complex",
            "member_groups": [{"candidate_uniprot_ids": list(desired["uniprot_ids"]), "candidate_gene_symbols": []}],
        }]
    elif fields.get("is_complex") is False:
        member_ids = (accession for _, group in member_groups(desired.get("complex_components") or [])
                      for accession in group.get("candidate_uniprot_ids", []))
        desired["uniprot_ids"] = list(dict.fromkeys([*desired["uniprot_ids"], *member_ids]))
        desired["complex_components"] = []
    previous_changes = (existing or {}).get("changes", {})
    for field, value in previous_changes.items():
        if current.get(field, [] if field == "complex_components" else None) == value and desired.get(field) != value:
            before[field] = value
    changes = {field: value for field, value in desired.items() if value != before.get(field)}
    record = {
        "pathway_file": pathway,
        "node_id": node.id,
        "original_label": node.label,
        "before": before,
        "changes": changes,
        "status": "reviewed",
        "note": fields.get("note", (existing or {}).get("note", "")).strip(),
        "evidence_url": fields.get("evidence_url", (existing or {}).get("evidence_url", "")).strip(),
    }
    excluded = fields.get("excluded", (existing or {}).get("excluded"))
    if excluded is not None:
        record["excluded"] = excluded
    return record


def _string_list(value: object) -> bool:
    return isinstance(value, list) and all(isinstance(item, str) for item in value)


def json_bytes(value: dict) -> bytes:
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def stage_bytes(path: Path, contents: bytes) -> Path:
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


def atomic_write(path: Path, contents: bytes) -> None:
    staged = stage_bytes(path, contents)
    try:
        os.replace(staged, path)
    finally:
        staged.unlink(missing_ok=True)


@contextmanager
def exclusive_lock(path: Path):
    with path.open("a+b") as handle:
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

def load_reviews(path: Path) -> dict:
    if not path.exists():
        return {"schema_version": 1, "revision": 0, "reviews": []}
    doc = json.loads(path.read_bytes())
    if doc.get("schema_version") != 1 or not isinstance(doc.get("reviews"), list):
        raise ValueError("Unsupported review file.")
    return doc


def save_reviews(path, pathway, revision, drafts, *, revert=False):
    if not isinstance(drafts, dict) or not drafts:
        raise ValueError("Select a node and edit or mark it reviewed first.")
    with exclusive_lock(path.with_suffix(".lock")):
        doc = load_reviews(path)
        if revision != doc["revision"]:
            raise ValueError("The review file changed. Reload the page before saving.")
        records = {(r["pathway_file"], r["node_id"]): r for r in doc["reviews"]}
        for node_id, fields in drafts.items():
            if node_id not in pathway.nodes:
                raise ValueError("Unknown node in this pathway.")
            key = (pathway.key, node_id)
            if revert:
                records.pop(key, None)
                continue
            records[key] = edited_review(pathway.key, pathway.nodes[node_id], records.get(key), fields)
        doc.update(revision=revision + 1, reviews=list(records.values()))
        atomic_write(path, json_bytes(doc))
    return doc


def update_flag(path, revision, key, flagged):
    with exclusive_lock(path.with_suffix(".lock")):
        doc = load_reviews(path)
        if revision != doc["revision"]:
            raise ValueError("The review file changed. Reload reviews before saving.")
        flags = set(doc.get("pathway_flags", []))
        if flagged:
            flags.add(key)
        else:
            flags.discard(key)
        doc.update(pathway_flags=sorted(flags), revision=revision + 1)
        atomic_write(path, json_bytes(doc))
    return doc
