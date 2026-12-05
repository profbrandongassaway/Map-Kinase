"""Validation and sanitizing helpers for portable viewer appearance settings."""

import json
import math
import re
from typing import Any, Dict


APPEARANCE_RANGES = {
    "protein_scale": (50, 175), "protein_opacity": (10, 100), "protein_outline_width": (0.5, 5), "protein_label_size": (6, 24),
    "protein_handle_distance": (0, 50),
    "protein_handle_north_non_ptm": (0, 50), "protein_handle_north_ptm": (0, 50),
    "protein_handle_south_non_ptm": (0, 50), "protein_handle_south_ptm": (0, 50),
    "protein_handle_west_non_ptm": (0, 50), "protein_handle_west_ptm": (0, 50),
    "protein_handle_east_non_ptm": (0, 50), "protein_handle_east_ptm": (0, 50),
    "ptm_scale": (50, 200), "ptm_opacity": (10, 100), "ptm_outline_width": (0.5, 5), "ptm_symbol_size": (5, 24), "ptm_label_size": (5, 20), "ptm_label_offset": (0, 20),
    "metabolite_scale": (50, 175), "metabolite_opacity": (10, 100), "metabolite_outline_width": (0.5, 5), "metabolite_label_size": (6, 24),
    "edge_opacity": (10, 100), "edge_width": (1, 8), "edge_back_trim": (0, 100), "edge_front_trim": (0, 100),
}
APPEARANCE_COLORS = {"protein_outline", "protein_text", "ptm_outline", "ptm_text", "metabolite_outline", "metabolite_text", "edge_color"}
APPEARANCE_FONTS = {"protein_label_font", "ptm_label_font", "metabolite_label_font"}
APPEARANCE_FLAGS = {"protein_outline_enabled", "protein_text_enabled", "ptm_outline_enabled", "ptm_text_enabled", "metabolite_outline_enabled", "metabolite_text_enabled", "edge_color_enabled"}
APPEARANCE_FONT_CHOICES = {"Arial", "Georgia", "Verdana", "Tahoma", "Trebuchet MS", "Courier New"}
APPEARANCE_FILE_MAX_BYTES = 64 * 1024


def sanitize_appearance_settings(raw: Any) -> Dict[str, Any]:
    """Validate and bound user supplied viewer appearance values."""
    if not isinstance(raw, dict):
        return {}
    cleaned: Dict[str, Any] = {}
    for key, (minimum, maximum) in APPEARANCE_RANGES.items():
        try:
            value = float(raw.get(key))
        except (TypeError, ValueError, OverflowError):
            continue
        if not math.isfinite(value):
            continue
        bounded = max(minimum, min(maximum, value))
        cleaned[key] = int(bounded) if bounded.is_integer() else bounded
    for key in APPEARANCE_COLORS:
        value = str(raw.get(key) or "").strip()
        if re.fullmatch(r"#[0-9a-fA-F]{6}", value):
            cleaned[key] = value.upper()
    for key in APPEARANCE_FONTS:
        value = str(raw.get(key) or "").strip()
        if value in APPEARANCE_FONT_CHOICES:
            cleaned[key] = value
    for key in APPEARANCE_FLAGS:
        if isinstance(raw.get(key), bool):
            cleaned[key] = raw[key]
    return cleaned


def validate_appearance_settings_document(raw_document: Any) -> Dict[str, Any]:
    """Parse a versioned appearance-only document and reject unknown/unsafe values."""
    if not isinstance(raw_document, str):
        raise ValueError("The settings file content is missing.")
    if len(raw_document.encode("utf-8", errors="replace")) > APPEARANCE_FILE_MAX_BYTES:
        raise ValueError("Settings files must be 64 KiB or smaller.")

    def reject_non_json_constant(value: str):
        raise ValueError(f"Invalid JSON number: {value}.")

    def reject_duplicate_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("The settings file contains duplicate JSON fields.")
            result[key] = value
        return result

    try:
        document = json.loads(
            raw_document,
            parse_constant=reject_non_json_constant,
            object_pairs_hook=reject_duplicate_keys,
        )
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise ValueError("The settings file is not valid JSON.") from exc
    if not isinstance(document, dict):
        raise ValueError("The settings file must contain a JSON object.")
    if set(document) != {"format", "schema_version", "settings"}:
        raise ValueError("The settings file has an unsupported document structure.")
    if document.get("format") != "map-kinase-viewer-appearance":
        raise ValueError("This is not a Map-Kinase viewer settings file.")
    version = document.get("schema_version")
    if type(version) is not int or version != 1:
        raise ValueError("This settings file uses an unsupported version.")
    raw_settings = document.get("settings")
    if not isinstance(raw_settings, dict):
        raise ValueError("The settings field must be a JSON object.")

    allowed = set(APPEARANCE_RANGES) | APPEARANCE_COLORS | APPEARANCE_FONTS | APPEARANCE_FLAGS
    if set(raw_settings) - allowed:
        raise ValueError("The settings file contains unsupported setting names.")
    for key, value in raw_settings.items():
        if key in APPEARANCE_RANGES:
            minimum, maximum = APPEARANCE_RANGES[key]
            try:
                finite = math.isfinite(value)
            except (TypeError, OverflowError):
                finite = False
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not finite:
                raise ValueError(f"Setting '{key}' must be a finite number.")
            if value < minimum or value > maximum:
                raise ValueError(f"Setting '{key}' is outside its supported range.")
        elif key in APPEARANCE_COLORS:
            if not isinstance(value, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", value):
                raise ValueError(f"Setting '{key}' must be a six-digit color.")
        elif key in APPEARANCE_FONTS:
            if not isinstance(value, str) or value not in APPEARANCE_FONT_CHOICES:
                raise ValueError(f"Setting '{key}' uses an unsupported font.")
        elif key in APPEARANCE_FLAGS and not isinstance(value, bool):
            raise ValueError(f"Setting '{key}' must be true or false.")

    sanitized = sanitize_appearance_settings(raw_settings)
    if set(sanitized) != set(raw_settings):
        raise ValueError("The settings file contains an invalid setting value.")
    return sanitized
