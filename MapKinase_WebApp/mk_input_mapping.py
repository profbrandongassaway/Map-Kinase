"""Source-column mapping and conservative comparison suggestions.

Column positions are identities: duplicate source headers remain distinct.
This module does not read untrusted files until the caller's upload gate passes.
"""
import csv
import re
from pathlib import Path
from MapKinase_WebApp.mk_ptm_datasets import PTM_INPUT_SLOTS


ROLES = {
    "ignore": "Ignore",
    "uniprot": "UniProt ID",
    "gene": "Gene symbol / label",
    "site": "Site position",
    "hmdb": "HMDB ID",
    "comparison": "Comparison value (fill)",
    "outline": "Outline value",
    "pvalue": "p/q value",
    "significance": "Significance (+ or blank)",
    "tooltip": "Tooltip",
}


def dataset_label(role):
    if role in PTM_INPUT_SLOTS:
        return f"PTM {PTM_INPUT_SLOTS.index(role) + 1}"
    return role.title()


def dataset_kind(role):
    return 'ptm' if role in PTM_INPUT_SLOTS else role


def roles_for(dataset_role):
    dataset_role = dataset_kind(dataset_role)
    allowed = {"ignore", "comparison", "tooltip", "outline", "pvalue", "significance"}
    allowed.update({"protein": {"uniprot", "gene"},
                    "ptm": {"uniprot", "site", "gene"},
                    "metabolite": {"hmdb"}}[dataset_role])
    return {key: label for key, label in ROLES.items() if key in allowed}


def required_identifiers(dataset_role, *, ptm_only=False):
    return {
        "protein": ("uniprot", "gene"),
        "ptm": ("uniprot", "site", "gene") if ptm_only else ("uniprot", "site"),
        "metabolite": ("hmdb",),
    }[dataset_kind(dataset_role)]


def roles_from_categories(source, dataset_role, selections):
    """Convert category selections to the engine's position-based column roles."""
    roles = ["ignore"] * len(source["headers"])
    for role in roles_for(dataset_role):
        if role == "ignore":
            continue
        selected = selections.get(role)
        columns = selected if isinstance(selected, (list, tuple)) else [selected]
        columns = [column for column in columns if column not in (None, "")]
        if role in {"uniprot", "gene", "site", "hmdb"} and len(columns) > 1:
            raise ValueError(f"Choose only one {ROLES[role]} column.")
        for column in columns:
            try:
                index = int(column)
            except (TypeError, ValueError):
                raise ValueError("A selected source column is invalid. Re-select your columns.") from None
            if not 0 <= index < len(roles):
                raise ValueError("A selected source column no longer exists. Re-select your columns.")
            if roles[index] != "ignore":
                raise ValueError(
                    f"Column {index + 1} ({source['headers'][index]}) is selected for both "
                    f"{ROLES[roles[index]]} and {ROLES[role]}. Assign each column to one category."
                )
            roles[index] = role
    return roles


def read_source(path, filename):
    delimiter = "," if Path(filename).suffix.lower() == ".csv" else "\t"
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter=delimiter, strict=True)
        headers = next(reader, [])
        rows = []
        row_numbers = []
        for row in reader:
            if not row:
                continue
            if len(row) != len(headers):
                raise ValueError(f"Source row ending at line {reader.line_num} has {len(row)} cells; expected {len(headers)}.")
            rows.append(row)
            row_numbers.append(reader.line_num)
    if not headers or not rows:
        raise ValueError("Include a header row and at least one data row.")
    return {"headers": headers, "rows": rows, "row_numbers": row_numbers}


def comparison_label(header):
    return re.sub(r"^[COT]:\s*", "", str(header).strip(), flags=re.I).strip()


def _tokens(header):
    text = comparison_label(header).lower()
    # Remove only recognized trailing measurement labels; retain contrast order.
    text = re.sub(r"(?:[\s_.-]+)(?:log2[\s_]*fc|log2[\s_]*fold[\s_]*change|fold[\s_]*change|fc|q[\s_]*value|p[\s_]*value|padj|fdr)$", "", text)
    return re.findall(r"[a-z]+|\d+(?:\.\d+)?|(?<![a-z0-9])[+-](?=\s*\d)", text)


def levenshtein_similarity(left, right):
    if not left or not right:
        return 0.0
    previous = list(range(len(right) + 1))
    for i, char in enumerate(left, 1):
        current = [i]
        for j, other in enumerate(right, 1):
            current.append(min(current[-1] + 1, previous[j] + 1, previous[j - 1] + (char != other)))
        previous = current
    return 1.0 - previous[-1] / max(len(left), len(right))


def _scale(header):
    text = str(header).lower()
    if re.search(r"log\s*2|log2", text):
        return "log2"
    if re.search(r"fold[\s_]*change|(?:^|[\s_.-])fc(?:$|[\s_.-])", text):
        return "fold"
    return None


def comparison_identity(header):
    """Stable union key with the existing name normalization and scale guard."""
    label=comparison_label(header)
    if not label.isascii() or not _tokens(header):
        return ('literal',label.casefold(),_scale(header))
    return (tuple(_tokens(header)), _scale(header))


# Leading words that name the measured layer rather than the contrast, so
# prot_log2(d12-d0) and phos_log2(d12-d0) describe the same comparison.
_LAYER_PREFIXES = frozenset({
    "prot", "protein", "proteins", "proteome", "proteomics", "prt",
    "phos", "phospho", "phosphorylation", "phosphoproteome", "phosphoproteomics", "phosphosite", "phosphosites",
    "acetyl", "acetylation", "acetylome", "acet", "acetylsite",
    "ubi", "ubiq", "ubiquitin", "ubiquitination", "ubiquitylation", "ubiquitome",
    "glyco", "glycosylation", "glycoproteome", "methyl", "methylation", "succinyl", "succinylation",
    "sumo", "sumoylation", "ptm",
    "transc", "transcript", "transcripts", "transcriptome", "transcriptomics", "rna", "mrna",
    "metab", "metabolite", "metabolites", "metabolome", "metabolomics",
})


def comparison_family(header):
    """comparison_identity without a leading data-layer word, for matching across datasets."""
    tokens = _tokens(header)
    if not comparison_label(header).isascii() or len(tokens) < 2 or tokens[0] not in _LAYER_PREFIXES:
        return comparison_identity(header)
    return (tuple(tokens[1:]), _scale(header))


def suggest_matches(targets, source_headers):
    """Select the closest safe candidate and retain a short ranked candidate list.

    targets and source_headers are dictionaries keyed by stable column IDs.
    Unsafe contrast direction, dose/time point, or known measurement-scale
    mismatches are never selected automatically.
    """
    result = {}
    for target_id, target in targets.items():
        candidates = []
        for column_id, header in source_headers.items():
            left, right = _tokens(target), _tokens(header)
            reason = "Similar name; review contrast direction and measurement scale"
            safe = True
            if _scale(target) and _scale(header) and _scale(target) != _scale(header):
                safe, reason = False, "Measurement scales differ; review before selecting"
            if [t for t in left if re.search(r"\d", t)] != [t for t in right if re.search(r"\d", t)]:
                safe, reason = False, "Time points or doses differ; review before selecting"
            signed_values = lambda header: re.findall(r"[+-]\s*\d+(?:\.\d+)?", comparison_label(header))
            if signed_values(target) != signed_values(header) and (signed_values(target) or signed_values(header)):
                safe, reason = False, "Signed contrast values differ; review before selecting"
            if left != right and sorted(left) == sorted(right):
                safe, reason = False, "Contrast terms change order; review direction"
            exact = target.strip().casefold() == header.strip().casefold()
            normalized = bool(left) and left == right
            score = levenshtein_similarity(" ".join(left), " ".join(right))
            if safe and exact:
                if exact:
                    reason = "Same column name"
            elif safe and normalized:
                reason = "Same name after normalizing separators and measurement suffixes"
            candidates.append({"column": column_id, "score": score, "safe": safe, "reason": reason})
        candidates.sort(key=lambda item: (not item["safe"], -item["score"], str(item["column"])))
        eligible = [item for item in candidates if item["safe"]]
        result[target_id] = {"selected": eligible[0]["column"] if eligible else None,
                             "candidates": candidates[:3]}
    # Competing targets must both be resolved explicitly, never silently reuse a column.
    selected = [item["selected"] for item in result.values() if item["selected"] is not None]
    for item in result.values():
        if item["selected"] is not None and selected.count(item["selected"]) > 1:
            item["selected"] = None
    return result


def suggest_roles(source, dataset_role):
    dataset_role = dataset_kind(dataset_role)
    # Identifier suggestions are based on each header itself, independent of
    # its column index. Include common file-specific names so an ID/site field
    # can appear after descriptive, comparison, or annotation columns.
    identifier_aliases = {
        "uniprot": (
            "uniprot", "uniprotid", "uniprotids", "uniprotaccession",
            "uniprotaccessionnumber", "accession", "accessionid",
            "proteinaccession", "proteinid", "proteinids", "proteinidentifier",
        ),
        "gene": (
            "gene", "genes", "genesymbol", "genesymbols", "genename",
            "genenames", "geneidentifier", "geneorg", "symbol", "label",
        ),
        "site": (
            "site", "siteposition", "sitepositions", "ptmsite", "ptmsites",
            "position", "positions", "residue", "residueposition",
            "residuenumber", "aminoacidposition", "modificationsite",
            "modifiedsite", "phosphosite",
        ),
        "hmdb": (
            "hmdb", "hmdbid", "hmdbids", "hmdbidentifier", "metaboliteid",
            "metaboliteidentifier", "compoundid",
        ),
    }
    allowed_identifiers = set(roles_for(dataset_role))
    suggestions = []
    for header in source["headers"]:
        text = str(header or "").strip()
        name = re.sub(r"[^a-z0-9]", "", re.sub(r"^[A-Za-z]\s*:\s*", "", text).lower())
        role = "ignore"
        for identifier_role, aliases in identifier_aliases.items():
            if identifier_role not in allowed_identifiers:
                continue
            if name and name in aliases:
                role = identifier_role
                break
        if role == "ignore" and name:
            fuzzy_scores = sorted(
                ((max(levenshtein_similarity(name, alias) for alias in aliases), identifier_role)
                 for identifier_role, aliases in identifier_aliases.items()),
                reverse=True,
            )
            fuzzy_scores = [item for item in fuzzy_scores if item[1] in allowed_identifiers]
            if fuzzy_scores and fuzzy_scores[0][0] >= 0.78 and (
                len(fuzzy_scores) == 1 or fuzzy_scores[0][0] - fuzzy_scores[1][0] >= 0.08
            ):
                role = fuzzy_scores[0][1]
        if role == "ignore" and re.search(r"log2|fold[ _-]*change|(?:^|[ _.-])fc(?:$|[ _.-])", text, re.I):
            role = "comparison"
        elif role == "ignore" and name in {"description", "notes", "annotation", "proteinname"}:
            role = "tooltip"
        suggestions.append(role if role in roles_for(dataset_role) else "ignore")
    # Ambiguous identifiers need an explicit choice.
    for role in ("uniprot", "gene", "site", "hmdb"):
        if suggestions.count(role) > 1:
            suggestions = ["ignore" if value == role else value for value in suggestions]
    return suggestions


def label_problems(comparisons):
    """Comparison IDs whose display name is empty, repeated (ignoring case) or not a single line."""
    labels = [str(item["label"]).strip() for item in comparisons]
    folded = [label.casefold() for label in labels]
    return {item["id"] for item, label, key in zip(comparisons, labels, folded)
            if not label or folded.count(key) > 1 or re.search(r"[\x00-\x1f\x7f]", label)}


def alignment_problems(dataset_role, roles, comparisons, assignments, outlines, significance=None, significance_source=None):
    """(kind, comparison ID) of the alignment cells behind canonicalize's column-assignment errors.

    kind is fill, outline or significance. A column chosen for two rows flags both rows. A column
    left out of every row flags the blank cells of that kind, since it belongs in one of them.
    """
    significance = significance or {}
    keys = [item["id"] for item in comparisons]
    measured = [key for key in keys if assignments.get(key) is not None]
    flagged = set()

    def check(kind, chosen, open_keys, role):
        values = list(chosen.values())
        flagged.update((kind, key) for key, index in chosen.items() if values.count(index) > 1)
        if {i for i, name in enumerate(roles) if name == role} - set(values):
            flagged.update((kind, key) for key in open_keys if key not in chosen)

    if dataset_kind(dataset_role) != "protein":
        check("fill", {key: assignments[key] for key in measured}, keys, "comparison")
    flagged.update(("outline", key) for key in outlines if assignments.get(key) is None)
    check("outline", {key: index for key, index in outlines.items() if assignments.get(key) is not None}, measured, "outline")
    significance_role = {"p_q": "pvalue", "plus": "significance"}.get(significance_source)
    if significance_role:
        chosen = {key: significance[key] for key in measured if key in significance}
        if dataset_kind(dataset_role) != "metabolite":
            flagged.update(("significance", key) for key in measured if key not in chosen)
        check("significance", chosen, measured, significance_role)
    return flagged


def canonicalize(source, dataset_role, roles, comparisons, assignments, outlines,
                 significance=None, significance_source=None, *, ptm_only=False):
    """Build the existing engine schema, padding explicit omissions with NA.

    assignments/outlines map comparison IDs to source positions (or None).
    Returns the canonical dataset and canonical-to-source column provenance.
    """
    dataset_role = dataset_kind(dataset_role)
    if len(roles) != len(source["headers"]):
        raise ValueError("Column mappings no longer match this file. Rebuild the alignment.")
    if any(role not in roles_for(dataset_role) for role in roles):
        raise ValueError("Unsupported column role.")
    identifiers = required_identifiers(dataset_role, ptm_only=ptm_only)
    if dataset_role == "ptm" and not ptm_only and "gene" in roles:
        identifiers += ("gene",)
    positions, headers = [], []
    for role in identifiers:
        if roles.count(role) != 1:
            raise ValueError(f"Choose exactly one {ROLES[role]} column.")
        positions.append(roles.index(role))
        headers.append("T:Gene Name" if dataset_role == "ptm" and role == "gene" else ROLES[role])
    labels = [str(item["label"]).strip() for item in comparisons]
    if not labels or any(not label for label in labels) or len(set(label.casefold() for label in labels)) != len(labels):
        raise ValueError("Comparison labels must be nonempty and unique (ignoring letter case).")
    if any(re.search(r"[\x00-\x1f\x7f]", label) for label in labels):
        raise ValueError("Comparison labels must be a single line without control characters.")
    used = []
    for item, label in zip(comparisons, labels):
        key = item["id"]
        if key not in assignments:
            raise ValueError(f"No column or Not measured choice was recorded for {label}. Rebuild the alignment.")
        index = assignments[key]
        if index is not None:
            if not 0 <= index < len(roles) or roles[index] != "comparison":
                raise ValueError(f"Invalid comparison source for {label}.")
            used.append(index)
        positions.append(index)
        headers.append("C:" + label)
    if len(set(used)) != len(used):
        raise ValueError("A comparison source column cannot be assigned to multiple comparisons.")
    unused = [i for i, role in enumerate(roles) if role == "comparison" and i not in used]
    if unused:
        names = ", ".join(f"{source['headers'][i] or '(empty header)'} (column {i + 1})" for i in unused)
        raise ValueError(f"These comparison columns are not assigned to any comparison row: {names}. "
                         "Choose them in the alignment table or change their role to Ignore.")
    if not used:
        raise ValueError("Choose at least one measured comparison, or remove this optional file.")
    outline_used = []
    for item, label in zip(comparisons, labels):
        index = outlines.get(item["id"])
        if index is None:
            continue
        if assignments[item["id"]] is None:
            raise ValueError(f"An outline for {label} needs a measured fill column.")
        if not 0 <= index < len(roles) or roles[index] != "outline":
            raise ValueError(f"Invalid outline source for {label}.")
        positions.append(index)
        headers.append("O:" + label)
        outline_used.append(index)
    if len(set(outline_used)) != len(outline_used) or set(outline_used) != {i for i, role in enumerate(roles) if role == "outline"}:
        raise ValueError("Assign each outline column once, or change its role to Ignore.")
    significance = significance or {}
    significance_role = {"p_q": "pvalue", "plus": "significance"}.get(significance_source)
    significance_used = []
    significance_headers = {}
    if significance_role:
        for comparison_index, item in enumerate(comparisons, 1):
            key = item["id"]
            if assignments[key] is None:
                continue
            index = significance.get(key)
            # Metabolite tables commonly have no statistical significance
            # column. In significance layouts, keep their fold-change data
            # and let the renderer treat missing significance as nonsignificant.
            if index is None and dataset_role == "metabolite":
                continue
            if index is None or not 0 <= index < len(roles) or roles[index] != significance_role:
                raise ValueError(f"Choose one {ROLES[significance_role]} column for {item['label']}.")
            significance_used.append(index)
            positions.append(index)
            headers.append(f"T:__MK_SIGNIFICANCE_{comparison_index}")
            significance_headers[str(comparison_index)] = source["headers"][index]
        if len(set(significance_used)) != len(significance_used) or set(significance_used) != {i for i, role in enumerate(roles) if role == significance_role}:
            raise ValueError("Assign every selected significance column exactly once.")
    for index, role in enumerate(roles):
        if role == "tooltip":
            positions.append(index)
            label = comparison_label(source["headers"][index]) or f"Column {index + 1}"
            candidate = "T:" + label
            if candidate in headers:
                candidate = f"T:{label} [column {index + 1}]"
            while candidate in headers:
                candidate += "_"
            headers.append(candidate)
    rows = []
    for row_index, row in enumerate(source["rows"]):
        if len(row) != len(roles):
            raise ValueError(f"Source row {source['row_numbers'][row_index]} has the wrong number of cells.")
        output = [str(row[index]).strip() if index is not None else "NA" for index in positions]
        if significance_role:
            for index in significance_used:
                cell = str(row[index]).strip()
                if significance_source == "plus" and cell not in {"", "+"}:
                    raise ValueError(f"Source row {source['row_numbers'][row_index]}, column {index + 1} ({source['headers'][index]}): significance must be + or blank.")
                if significance_source == "p_q" and cell and cell.lower() not in {"na", "nan"}:
                    try:
                        number = float(cell)
                    except ValueError:
                        number = float("nan")
                    if not 0 <= number <= 1:
                        raise ValueError(f"Source row {source['row_numbers'][row_index]}, column {index + 1} ({source['headers'][index]}): p/q value must be between 0 and 1.")
        if not output[0]:
            raise ValueError(f"Source row {source['row_numbers'][row_index]}: {headers[0]} is empty.")
        if dataset_role == "ptm" and ptm_only and output[2].casefold() in {"", "na", "n/a", "nan", "none", "null", "<na>"}:
            raise ValueError(f"Source row {source['row_numbers'][row_index]}, column {positions[2] + 1} "
                             f"({source['headers'][positions[2]]}): Gene Name is required for PTM-only input.")
        if dataset_role == "ptm" and ptm_only:
            output[0] = output[0].upper()
        if dataset_role == "protein" and not output[1]:
            output[1] = output[0]
        rows.append(output)
    payload = {"headers": headers, "rows": rows,
               "measured_comparison_indices": [index for index, item in enumerate(comparisons, 1)
                                               if assignments[item["id"]] is not None]}
    if significance_headers:
        payload["significance_source_headers"] = significance_headers
    if dataset_role == "ptm" and "gene" in identifiers:
        payload["gene_column"] = headers[2]
    return payload, positions


def source_error(message, source, positions):
    """Translate existing validator row/column coordinates back to the source."""
    def row(match):
        index = int(match[1]) - 2
        number = source["row_numbers"][index] if 0 <= index < len(source["rows"]) else match[1]
        return f"Source row {number}"
    def column(match):
        index = int(match[1]) - 1
        position = positions[index] if 0 <= index < len(positions) else None
        return f"source column {position + 1} ({source['headers'][position]})" if position is not None else match[0]
    message = re.sub(r"\bRow (\d+)", row, str(message))
    return re.sub(r"\bColumn (\d+)", column, message)
