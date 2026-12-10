"""Shared comparison and representative/site policies approved for pathway display."""
import math
import re
import html
import json


def comparison_headers(columns):
    return [str(c[-1] if isinstance(c, (list, tuple)) else c) for c in columns]


def aligned_columns(canonical, available):
    """Return source headers in canonical named order; never pair by position."""
    names = comparison_headers(canonical)
    available = comparison_headers(available)
    if len(set(names)) != len(names) or len(set(available)) != len(available):
        raise ValueError("Duplicate comparison names are ambiguous")
    missing = [name for name in names if name not in available]
    if missing:
        raise ValueError(f"Missing required comparison names: {missing}")
    return names


def finite_value(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def parse_site_positions(value):
    """Parse site numbers from labels such as `S185` or `K1151k;K1158k`.

    Letters decorate the displayed label only. Semicolons delimit explicitly
    supplied positions and the returned integers are used for PSP lookup.
    """
    text = str(value or "").strip()
    if not text:
        return []
    parts = [part.strip() for part in text.split(";")]
    if any(not re.fullmatch(r"[A-Za-z]*[0-9]+[A-Za-z]*", part) for part in parts):
        return []
    positions = [int(re.search(r"[0-9]+", part).group(0)) for part in parts]
    if any(position <= 0 for position in positions):
        return []
    return positions


def decode_site_annotations(value):
    """Return the explicit per-position PSP annotation list, or an empty list."""
    if isinstance(value, list):
        records = value
    else:
        try:
            records = json.loads(str(value or ""))
        except (TypeError, ValueError, json.JSONDecodeError):
            return []
    return [record for record in records if isinstance(record, dict)] if isinstance(records, list) else []


def site_annotation_tooltip_html(site_annotations):
    """Format PSP details with per-site identity; paired annotations are side by side."""
    details = []
    for record in decode_site_annotations(site_annotations):
        values = record.get("values") if isinstance(record.get("values"), dict) else {}
        lines = [f"<strong>Site {html.escape(str(record.get('site_position', '')))}</strong>"]
        for key, value in values.items():
            text = str(value or "").strip()
            if text:
                lines.append(f"<strong>{html.escape(str(key))}:</strong> {html.escape(text)}")
        if len(lines) > 1:
            details.append("<div class=\"ptm-site-annotation-card\">" + "<br>".join(lines) + "</div>")
    if not details:
        return ""
    if len(details) == 1:
        return details[0]
    return "<div class=\"ptm-site-annotation-pair\">" + "".join(details) + "</div>"


def maximum_change(row, columns):
    values = [finite_value(row.get(c)) for c in columns]
    return max((abs(v) for v in values if v is not None), default=-math.inf)


def representative_columns(columns, settings):
    """Scope protein selection without changing the measurement/PTM columns.

    Explicit displayed columns exclude hidden comparisons. Legacy callers that
    do not supply an active index retain their previous all-comparison scope.
    """
    available = comparison_headers(columns)
    displayed = settings.get('displayed_comparison_columns', available)
    displayed = [c for c in comparison_headers(displayed) if c in available]
    if settings.get('temporal_mode') or 'active_fc_index' not in settings:
        return displayed
    try:
        index = int(settings['active_fc_index']) - 1
    except (TypeError, ValueError):
        index = 0
    return available[index:index + 1] if index >= 0 else []


PTM_ONLY_PROTEIN_COLUMN = "__MK_PTM_ONLY_PROTEIN"
PTM_ONLY_PROTEIN_STATUS = "Protein abundance not measured"
# Rows added to a protein file's table for accessions that have PTMs but no protein row.
PTM_SUPPLEMENT_PROTEIN_COLUMN = "__MK_PTM_SUPPLEMENT_PROTEIN"
PTM_SUPPLEMENT_PROTEIN_STATUS = "Not in the protein file: shown because it has PTMs"


def is_ptm_supplement_row(row):
    """True for a protein-table row added only because its accession has PTMs."""
    try:
        value = row.get(PTM_SUPPLEMENT_PROTEIN_COLUMN)
    except AttributeError:
        return False
    return value is True or str(value).strip().lower() == "true"


def representative_row(rows, columns, accession_column, *, ptm_priorities=None, accession_key=None):
    """Choose the protein that represents a pathway node.

    Proteins with a finite value in `columns` come first (largest absolute change).
    A protein without one is still eligible when it has PTMs (it is shown for them),
    ranked by its highest-ranked PTM; PTM-only tables make every row eligible.
    Accession order breaks the remaining ties.
    """
    best = None
    best_key = None
    for row in rows:
        score = maximum_change(row, columns)
        accession = str(row.get(accession_column, ""))
        ptm_priority = None
        if ptm_priorities and score == -math.inf:
            ptm_priority = ptm_priorities.get(accession_key(accession) if accession_key else accession)
        if score == -math.inf and PTM_ONLY_PROTEIN_COLUMN not in row and ptm_priority is None:
            continue
        key = (-score, ptm_priority is None, ptm_priority or (), accession)
        if best is None or key < best_key:
            best, best_key = row, key
    return best


def is_regulatory(value):
    return str(value).strip().lower() in {"+", "true", "yes", "1"}


def site_priority(position, regulatory, score, accession="", modification="", dataset=""):
    positions = parse_site_positions(position)
    position_key = (0, tuple(positions)) if positions else (1, str(position))
    return (not regulatory, -score, position_key, str(accession), str(modification), str(dataset))
