"""Shared fields for reviewed node assignments in CST sidecars."""

from typing import Any


CURATED_ASSIGNMENT = "curatedUniprotAssignment"
CURATED_LABEL = "curatedDisplayLabel"
EXCLUDED_FROM_MAPPING = "excludedFromProteinMapping"
CST_LABEL_ALIASES = ("displayLabel", "originalLabel")
HUMAN_UNIPROT_IDS = "human_uniprot_ids"
CST_ORTHOLOG_FIELDS = {"Mouse": "mouse_orthologs", "Rat": "rat_orthologs"}
CST_DIOPT_SOURCE = "diopt_v10_agr_best"
LEGACY_CST_ORTHOLOGS = "orthologs_by_human_uniprot"
CST_NODE_MAPPING_FIELDS = {HUMAN_UNIPROT_IDS, "suggested_uniprot_ids", "suggestedUniprotIds", *CST_ORTHOLOG_FIELDS.values()}


def remove_cst_label_aliases(document: Any) -> bool:
    """Discard obsolete CST label keys from imported or saved data."""
    changed = False
    pending = [document]
    while pending:
        value = pending.pop()
        if isinstance(value, dict):
            for field in CST_LABEL_ALIASES:
                if field in value:
                    del value[field]
                    changed = True
            pending.extend(value.values())
        elif isinstance(value, list):
            pending.extend(value)
    return changed


def normalize_cst_labels(state: dict[str, Any]) -> bool:
    """Keep a single saved label on each CST node."""
    for node in state["nodes"]:
        if "label" not in node and any(field in node for field in CST_LABEL_ALIASES):
            node["label"] = node.get("displayLabel") or node.get("originalLabel") or ""
    return remove_cst_label_aliases(state)


def original_label(node: dict[str, Any]) -> str:
    if node.get(CURATED_LABEL) and "originalLabel" in node:
        return str(node["originalLabel"]).strip()
    return str(node.get("originalLabel") or node.get("displayLabel") or node.get("label") or node.get("annotation") or "").strip()


def review_label_matches(node: dict[str, Any], review: dict[str, Any]) -> bool:
    label = original_label(node)
    if label == review.get("original_label"):
        return True
    if any(field in node for field in CST_LABEL_ALIASES):
        return False
    return (
        label == review["before"].get("display_label")
        or (node.get(CURATED_LABEL) and label == review["changes"].get("display_label"))
    )


def saved_accessions(node: dict[str, Any]) -> list[str]:
    values = node.get(HUMAN_UNIPROT_IDS)
    if values is None:
        values = node.get("suggested_uniprot_ids")
    if values is None:
        values = node.get("suggestedUniprotIds")
    return [str(value).strip().upper() for value in values or [] if str(value).strip()]


def cst_ortholog_records(human_ids, orthologs_by_human) -> dict[str, list[dict]]:
    return {
        field: [{"human_uniprot": human, **record}
                for human in dict.fromkeys(human_ids)
                for record in orthologs_by_human.get(human, {}).get(species, ())]
        for species, field in CST_ORTHOLOG_FIELDS.items()
    }


def saved_cst_orthologs(node: dict, legacy=None) -> dict[str, list[dict]]:
    human_ids = saved_accessions(node)
    fields = cst_ortholog_records(human_ids, legacy or {})
    for field in CST_ORTHOLOG_FIELDS.values():
        if field in node:
            rows = node[field] if isinstance(node[field], list) else ()
            fields[field] = [row for row in rows if isinstance(row, dict) and row.get("human_uniprot") in human_ids]
    return fields


def set_cst_node_mappings(node: dict, human_ids: list[str], orthologs: dict[str, list[dict]]) -> None:
    fields = {HUMAN_UNIPROT_IDS: human_ids, **orthologs}
    updated = {}
    for key, value in node.items():
        if key in CST_NODE_MAPPING_FIELDS:
            if HUMAN_UNIPROT_IDS not in updated:
                updated.update(fields)
        else:
            updated[key] = value
    if HUMAN_UNIPROT_IDS not in updated:
        updated.update(fields)
    node.clear()
    node.update(updated)


def normalize_cst_node_mappings(state: dict) -> None:
    legacy = state.pop(LEGACY_CST_ORTHOLOGS, {})
    for node in state["nodes"]:
        node.pop("mappingConfidence", None)
        set_cst_node_mappings(node, saved_accessions(node), saved_cst_orthologs(node, legacy))


def curated_mapping(node: dict[str, Any]) -> dict[str, Any] | None:
    if node.get(EXCLUDED_FROM_MAPPING):
        return {
            "curated_assignment": True,
            "mapping_type": "excluded",
            "suggested_uniprot_ids": [],
            "suggested_gene_symbols": [],
            "complex_components": [],
            "notes": "Excluded from protein mapping",
        }
    if not node.get(CURATED_ASSIGNMENT):
        return None
    ids = saved_accessions(node)
    components = node.get("complex_components") or []
    return {
        "curated_assignment": True,
        "mapping_type": "complex_forced" if components else ("manual_review" if ids else "unresolved"),
        "suggested_uniprot_ids": ids,
        "suggested_gene_symbols": list(node.get("suggested_gene_symbols") or []),
        "complex_components": components,
        "notes": "Curated CST accession assignment",
    }
