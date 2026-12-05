"""Shared significance interpretation and display colors for pathway entries."""

import math


SIGNIFICANCE_HEADER = "T:__MK_SIGNIFICANCE_{}"
SIGNIFICANCE_RED = [179, 40, 48]
BLACK = [0, 0, 0]


def significance_state(raw, source, threshold, fold_change=None, fold_change_cutoff=None):
    if raw is None:
        return "unknown"
    text = str(raw).strip()
    if source == "plus":
        return "significant" if text == "+" else "not_significant"
    if not text or text.lower() in {"na", "nan"}:
        return "unknown"
    try:
        value = float(text)
    except (TypeError, ValueError):
        return "unknown"
    if not (math.isfinite(value) and 0 <= value <= threshold):
        return "not_significant"
    if fold_change_cutoff is not None:
        try:
            fold = float(fold_change)
        except (TypeError, ValueError):
            return "unknown"
        if not math.isfinite(fold):
            return "unknown"
        if abs(fold) < fold_change_cutoff:
            return "not_significant"
    return "significant"


def apply_layout_colors(entry, layout, source, threshold, zero_color, negative_color, positive_color,
                        significance_outline_color=SIGNIFICANCE_RED, fold_change_cutoff=None):
    if not isinstance(entry, dict):
        return
    indices = sorted({int(key.rsplit("_", 1)[1]) for key in entry
                      if key.startswith("fold_change_") and key.rsplit("_", 1)[1].isdigit()})
    for index in indices:
        state = significance_state(entry.get(f"significance_value_{index}"), source, threshold,
                                   entry.get(f"fold_change_{index}"), fold_change_cutoff if source == "p_q" else None)
        entry[f"significance_state_{index}"] = state
        if layout == "basic":
            entry[f"outline_color_{index}"] = list(BLACK)
            continue
        if layout == "two_dimensions":
            continue
        if layout == "outline_significance":
            entry[f"outline_color_{index}"] = list(significance_outline_color if state == "significant" else BLACK)
            continue
        if layout == "static_significance":
            try:
                fold = float(entry.get(f"fold_change_{index}"))
            except (TypeError, ValueError):
                fold = float("nan")
            if state == "significant" and math.isfinite(fold) and fold > 0:
                entry[f"fc_color_{index}"] = list(positive_color)
            elif state == "significant" and math.isfinite(fold) and fold < 0:
                entry[f"fc_color_{index}"] = list(negative_color)
            else:
                entry[f"fc_color_{index}"] = list(zero_color)
            entry[f"outline_color_{index}"] = list(BLACK)
