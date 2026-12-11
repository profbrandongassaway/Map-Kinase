"""Validation and sanitizing helpers for portable viewer appearance settings."""

import base64
import binascii
import json
import math
import re
import zlib
from typing import Any, Dict, NamedTuple, Optional, Tuple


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
    # Label strokes (halo behind the text): size 0 = off.
    "protein_text_stroke_width": (0, 4), "protein_text_stroke_opacity": (0, 100),
    "ptm_text_stroke_width": (0, 4), "ptm_text_stroke_opacity": (0, 100),
    "ptm_symbol_stroke_width": (0, 4), "ptm_symbol_stroke_opacity": (0, 100),
    "metabolite_text_stroke_width": (0, 4), "metabolite_text_stroke_opacity": (0, 100),
}
APPEARANCE_COLORS = {"protein_outline", "protein_text", "ptm_outline", "ptm_text", "metabolite_outline", "metabolite_text", "edge_color",
                     "protein_text_stroke", "ptm_text_stroke", "metabolite_text_stroke", "ptm_symbol_stroke"}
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



# ---- Settings codes (the More popup's "Settings code" box) ---------------------------------
# Format (see docs/settings_code_v3_plan.md):
#
#   code    = "MK3."  + base64url(payload + crc8(payload))           plain
#           | "MK3z." + base64url(deflate(payload) + crc8(...))      only when that is shorter
#   payload = deterministic CBOR [schema, {id: value, ...}]          keys ascending, shortest ints
#
# Only settings that differ from the defaults of `schema` are written. The server does all
# encoding and decoding, so one implementation decides every byte and equal settings always
# give the same code.
#
# Maintenance rules (APPEARANCE_CODE_REGISTRY below):
#   * Every setting has a permanent numeric ID. Never renumber, never reuse an ID.
#   * Adding a setting: give it the next free ID and defaults=((APPEARANCE_CODE_SCHEMA, value),).
#     No schema change is needed: old codes do not mention it, so it decodes to its default.
#   * Changing an existing default: bump APPEARANCE_CODE_SCHEMA and APPEND (new_schema, value) to
#     that setting's history. Never edit an existing history entry: old codes are read against
#     the defaults of the schema they were made with, so they keep their exact meaning.
#   * Removing a setting: set retired=<schema> and leave the entry in place. Old codes that
#     carry its ID still load; the value is ignored.
#   * APPEARANCE_FONT_ORDER is append-only too: codes store a font's position in it.
APPEARANCE_CODE_PREFIX = "MK3."
APPEARANCE_CODE_DEFLATE_PREFIX = "MK3z."
# Schema history (bump only when an existing default changes):
#   1  first release of MK3 codes
APPEARANCE_CODE_SCHEMA = 1
APPEARANCE_CODE_MAX_CHARS = 2048
_CODE_MAX_PAYLOAD_BYTES = 8 * 1024
_CODE_MAX_ITEMS = 1024
_CODE_MAX_DEPTH = 8
_CODE_DAMAGED = "This settings code is damaged. Copy it again and paste the whole code."

# Append-only: a code stores the index. Never reorder or remove.
APPEARANCE_FONT_ORDER = ("Arial", "Georgia", "Verdana", "Tahoma", "Trebuchet MS", "Courier New")
assert set(APPEARANCE_FONT_ORDER) == APPEARANCE_FONT_CHOICES


class _Whole(NamedTuple):
    """Whole numbers in [minimum, maximum], written as an unsigned integer."""
    minimum: int
    maximum: int

    def encode(self, value):
        return int(round(max(self.minimum, min(self.maximum, float(value)))))

    def decode(self, raw):
        if type(raw) is not int:
            raise TypeError
        return max(self.minimum, min(self.maximum, raw))


class _Steps(NamedTuple):
    """Numbers in [minimum, maximum] on a fixed step, written as a count of steps."""
    minimum: float
    maximum: float
    step: float

    def encode(self, value):
        return int(round(max(self.minimum, min(self.maximum, float(value))) / self.step))

    def decode(self, raw):
        if type(raw) is not int:
            raise TypeError
        value = max(self.minimum, min(self.maximum, raw * self.step))
        return int(value) if float(value).is_integer() else value


class _Color(NamedTuple):
    """#RRGGBB, written as 3 bytes."""

    def encode(self, value):
        return bytes.fromhex(str(value)[1:])

    def decode(self, raw):
        if type(raw) is not bytes or len(raw) != 3:
            raise TypeError
        return "#" + raw.hex().upper()


class _Font(NamedTuple):
    """A font name, written as its index in APPEARANCE_FONT_ORDER."""

    def encode(self, value):
        return APPEARANCE_FONT_ORDER.index(value)

    def decode(self, raw):
        if type(raw) is not int or not 0 <= raw < len(APPEARANCE_FONT_ORDER):
            raise TypeError
        return APPEARANCE_FONT_ORDER[raw]


class _Flag(NamedTuple):
    def encode(self, value):
        return bool(value)

    def decode(self, raw):
        if type(raw) is not bool:
            raise TypeError
        return raw


class CodeSetting(NamedTuple):
    name: str
    codec: Any
    # ((since_schema, default), ...) oldest first; None = viewer-dependent (always written).
    defaults: Optional[Tuple[Tuple[int, Any], ...]]
    retired: Optional[int] = None


def _s(name, codec, default):
    return CodeSetting(name, codec, None if default is None else ((1, default),))


_PCT = _Whole(10, 100)
_OUTLINE = _Steps(0.5, 5, 0.5)
_STROKE = _Steps(0, 4, 0.25)
_HANDLE = _Whole(0, 50)

# id -> setting. IDs are permanent: see the rules above.
APPEARANCE_CODE_REGISTRY: Dict[int, CodeSetting] = {
    1: _s("protein_scale", _Whole(50, 175), 100),
    2: _s("protein_handle_distance", _HANDLE, 5),
    3: _s("protein_handle_north_non_ptm", _HANDLE, 5),
    4: _s("protein_handle_north_ptm", _HANDLE, 10),
    5: _s("protein_handle_south_non_ptm", _HANDLE, 5),
    6: _s("protein_handle_south_ptm", _HANDLE, 10),
    7: _s("protein_handle_west_non_ptm", _HANDLE, 5),
    8: _s("protein_handle_west_ptm", _HANDLE, 10),
    9: _s("protein_handle_east_non_ptm", _HANDLE, 5),
    10: _s("protein_handle_east_ptm", _HANDLE, 10),
    11: _s("protein_opacity", _PCT, 100),
    12: _s("protein_outline_width", _OUTLINE, 1),
    13: _s("protein_label_size", _Whole(6, 24), 9),
    14: _s("protein_label_font", _Font(), "Arial"),
    15: _s("protein_outline", _Color(), "#000000"),
    16: _s("protein_outline_enabled", _Flag(), False),
    17: _s("protein_text", _Color(), "#000000"),
    18: _s("protein_text_enabled", _Flag(), False),
    19: _s("protein_text_stroke_width", _STROKE, 0),
    20: _s("protein_text_stroke_opacity", _Whole(0, 100), 100),
    21: _s("protein_text_stroke", _Color(), "#FFFFFF"),
    22: _s("ptm_scale", _Whole(50, 200), 100),
    23: _s("ptm_opacity", _PCT, 100),
    24: _s("ptm_outline_width", _OUTLINE, 1),
    25: _s("ptm_symbol_size", _Whole(5, 24), None),  # default depends on the viewer (CST 8, else 6)
    26: _s("ptm_label_size", _Whole(5, 20), 6),
    27: _s("ptm_label_offset", _Whole(0, 20), 0),
    28: _s("ptm_label_font", _Font(), "Arial"),
    29: _s("ptm_outline", _Color(), "#000000"),
    30: _s("ptm_outline_enabled", _Flag(), False),
    31: _s("ptm_text", _Color(), "#000000"),
    32: _s("ptm_text_enabled", _Flag(), False),
    33: _s("ptm_text_stroke_width", _STROKE, 0),
    34: _s("ptm_text_stroke_opacity", _Whole(0, 100), 100),
    35: _s("ptm_text_stroke", _Color(), "#FFFFFF"),
    36: _s("metabolite_scale", _Whole(50, 175), 100),
    37: _s("metabolite_opacity", _PCT, 100),
    38: _s("metabolite_outline_width", _OUTLINE, 1),
    39: _s("metabolite_label_size", _Whole(6, 24), 10),
    40: _s("metabolite_label_font", _Font(), "Arial"),
    41: _s("metabolite_outline", _Color(), "#000000"),
    42: _s("metabolite_outline_enabled", _Flag(), False),
    43: _s("metabolite_text", _Color(), "#000000"),
    44: _s("metabolite_text_enabled", _Flag(), False),
    45: _s("metabolite_text_stroke_width", _STROKE, 0),
    46: _s("metabolite_text_stroke_opacity", _Whole(0, 100), 100),
    47: _s("metabolite_text_stroke", _Color(), "#FFFFFF"),
    48: _s("edge_opacity", _PCT, 95),
    49: _s("edge_width", _Steps(1, 8, 0.5), 1),
    50: _s("edge_back_trim", _Whole(0, 100), 6),
    51: _s("edge_front_trim", _Whole(0, 100), 6),
    52: _s("edge_color", _Color(), "#333333"),
    53: _s("edge_color_enabled", _Flag(), False),
    # PTM icon (the letter drawn on the PTM shape) stroke; text icons only, off by default.
    54: _s("ptm_symbol_stroke_width", _STROKE, 0),
    55: _s("ptm_symbol_stroke_opacity", _Whole(0, 100), 100),
    56: _s("ptm_symbol_stroke", _Color(), "#FFFFFF"),
}
_REGISTRY_BY_NAME = {setting.name: (code_id, setting) for code_id, setting in APPEARANCE_CODE_REGISTRY.items()}


def appearance_default(setting: CodeSetting, schema: Optional[int] = None) -> Any:
    """The setting's default as of `schema` (default: current; None for viewer-dependent settings)."""
    if setting.defaults is None:
        return None
    if schema is None:
        schema = APPEARANCE_CODE_SCHEMA
    value = setting.defaults[0][1]
    for since, candidate in setting.defaults:
        if since <= schema:
            value = candidate
    return value


def appearance_code_defaults(schema: Optional[int] = None) -> Dict[str, Any]:
    """Defaults of every live, non viewer-dependent setting as of `schema` (default: current)."""
    if schema is None:
        schema = APPEARANCE_CODE_SCHEMA
    return {
        setting.name: appearance_default(setting, schema)
        for setting in APPEARANCE_CODE_REGISTRY.values()
        if setting.defaults is not None and (setting.retired is None or setting.retired > schema)
    }


# The popup's defaults (the JS `defaults` object is generated from this).
APPEARANCE_DEFAULTS = appearance_code_defaults()
# Label strokes are drawn even before any settings are applied, so the viewers fall
# back to these when a stroke setting is missing.
APPEARANCE_STROKE_DEFAULTS = {
    key: value for key, value in APPEARANCE_DEFAULTS.items()
    if key.endswith(("_stroke", "_stroke_width", "_stroke_opacity"))
}
APPEARANCE_VIEWER_DEPENDENT = tuple(s.name for s in APPEARANCE_CODE_REGISTRY.values() if s.defaults is None)


# ---- Deterministic CBOR subset (RFC 8949 section 4.2.1) ------------------------------------
# Encodes ints, byte strings, booleans, lists and int-keyed dicts. The decoder also accepts text,
# null and floats, so values written by a newer version under unknown IDs still parse.

def _cbor_head(major: int, value: int) -> bytes:
    if value < 24:
        return bytes([major << 5 | value])
    for info, size in ((24, 1), (25, 2), (26, 4), (27, 8)):
        if value < 1 << (8 * size):
            return bytes([major << 5 | info]) + value.to_bytes(size, "big")
    raise ValueError("integer too large")


def _cbor_encode(item: Any) -> bytes:
    if item is False:
        return b"\xf4"
    if item is True:
        return b"\xf5"
    if type(item) is int:
        return _cbor_head(0, item) if item >= 0 else _cbor_head(1, -1 - item)
    if type(item) is bytes:
        return _cbor_head(2, len(item)) + item
    if type(item) is list:
        return _cbor_head(4, len(item)) + b"".join(_cbor_encode(part) for part in item)
    if type(item) is dict:
        out = [_cbor_head(5, len(item))]
        for key in sorted(item):  # non-negative int keys: numeric order == encoded byte order
            if type(key) is not int or key < 0:
                raise TypeError("map keys must be non-negative integers")
            out.append(_cbor_encode(key) + _cbor_encode(item[key]))
        return b"".join(out)
    raise TypeError(f"unsupported CBOR value: {type(item).__name__}")


def _cbor_decode(data: bytes) -> Any:
    import struct

    position = 0
    count = 0

    def take(size: int) -> bytes:
        nonlocal position
        if position + size > len(data):
            raise ValueError("truncated")
        chunk = data[position:position + size]
        position += size
        return chunk

    def item(depth: int) -> Any:
        nonlocal count
        count += 1
        if depth > _CODE_MAX_DEPTH or count > _CODE_MAX_ITEMS:
            raise ValueError("too deep or too large")
        head = take(1)[0]
        major, info = head >> 5, head & 31
        if major == 7:
            if info == 20:
                return False
            if info == 21:
                return True
            if info == 22:
                return None
            if info == 25:
                return struct.unpack(">e", take(2))[0]
            if info == 26:
                return struct.unpack(">f", take(4))[0]
            if info == 27:
                return struct.unpack(">d", take(8))[0]
            raise ValueError("unsupported simple value")
        if info < 24:
            argument = info
        elif info <= 27:
            argument = int.from_bytes(take(1 << (info - 24)), "big")
        else:
            raise ValueError("indefinite or reserved length")
        if major == 0:
            return argument
        if major == 1:
            return -1 - argument
        if major in (2, 3):
            if argument > len(data):
                raise ValueError("truncated")
            raw = take(argument)
            return raw if major == 2 else raw.decode("utf-8")
        if major == 4:
            if argument > _CODE_MAX_ITEMS:
                raise ValueError("too large")
            return [item(depth + 1) for _ in range(argument)]
        if major == 5:
            if argument > _CODE_MAX_ITEMS:
                raise ValueError("too large")
            result = {}
            for _ in range(argument):
                key = item(depth + 1)
                if type(key) is not int or key in result:
                    raise ValueError("bad map key")
                result[key] = item(depth + 1)
            return result
        raise ValueError("tags are not supported")

    value = item(0)
    if position != len(data):
        raise ValueError("trailing bytes")
    return value


def _crc8(data: bytes) -> int:
    """CRC-8/SMBUS (polynomial 0x07, init 0)."""
    crc = 0
    for byte in data:
        crc ^= byte
        for _ in range(8):
            crc = ((crc << 1) ^ 0x07) & 0xFF if crc & 0x80 else (crc << 1) & 0xFF
    return crc


def _b64url(data: bytes) -> str:
    return base64.urlsafe_b64encode(data).decode("ascii").rstrip("=")


def _deflate(data: bytes) -> bytes:
    packer = zlib.compressobj(9, zlib.DEFLATED, -15, 9, zlib.Z_DEFAULT_STRATEGY)
    return packer.compress(data) + packer.flush()


def encode_appearance_code(settings: Any) -> str:
    """Encode viewer appearance settings as a short, deterministic MK3 settings code.

    Settings are sanitized first (colors uppercased, numbers clamped), and compared with the
    current schema's defaults after encoding, so 1 and 1.0, or #ffff00 and #FFFF00, are equal.
    Viewer-dependent settings are written whenever present: the caller leaves them out when they
    equal the viewer's own default.
    """
    cleaned = sanitize_appearance_settings(settings)
    changes: Dict[int, Any] = {}
    for code_id, setting in APPEARANCE_CODE_REGISTRY.items():
        if setting.retired is not None or setting.name not in cleaned:
            continue
        value = setting.codec.encode(cleaned[setting.name])
        default = appearance_default(setting)
        if default is None or value != setting.codec.encode(default):
            changes[code_id] = value
    payload = _cbor_encode([APPEARANCE_CODE_SCHEMA, changes])
    best = APPEARANCE_CODE_PREFIX + _b64url(payload + bytes([_crc8(payload)]))
    packed = _deflate(payload)
    packed_code = APPEARANCE_CODE_DEFLATE_PREFIX + _b64url(packed + bytes([_crc8(packed)]))
    return packed_code if len(packed_code) < len(best) else best


def decode_appearance_code(code: Any) -> Dict[str, Any]:
    """Decode a settings code into {"settings": {...}, "skipped": int}.

    `settings` holds every setting the code's schema has a default for, plus the code's values.
    `skipped` counts values this version cannot use (unknown IDs from a newer version, or values
    of the wrong type). Raises ValueError with a user-facing message for unreadable codes.
    """
    if not isinstance(code, str) or not "".join(code.split()):
        raise ValueError("Paste a settings code first.")
    text = "".join(code.split())
    if len(text) > APPEARANCE_CODE_MAX_CHARS:
        raise ValueError("That settings code is too long.")
    if text.startswith(APPEARANCE_CODE_DEFLATE_PREFIX):
        body, packed = text[len(APPEARANCE_CODE_DEFLATE_PREFIX):], True
    elif text.startswith(APPEARANCE_CODE_PREFIX):
        body, packed = text[len(APPEARANCE_CODE_PREFIX):], False
    elif text.upper().startswith(("MKV1.", "MK2.")):
        raise ValueError("This settings code is from an older test version and can no longer be read.")
    else:
        raise ValueError("This is not a Map-Kinase settings code.")
    if not body or not re.fullmatch(r"[A-Za-z0-9_-]+", body) or len(body) % 4 == 1:
        raise ValueError(_CODE_DAMAGED)
    try:
        raw = base64.urlsafe_b64decode(body + "=" * (-len(body) % 4))
    except (binascii.Error, ValueError) as exc:
        raise ValueError(_CODE_DAMAGED) from exc
    if len(raw) < 2 or _crc8(raw[:-1]) != raw[-1]:
        raise ValueError(_CODE_DAMAGED)
    payload = raw[:-1]
    if packed:
        try:
            inflater = zlib.decompressobj(-15)
            payload = inflater.decompress(payload, _CODE_MAX_PAYLOAD_BYTES + 1)
        except zlib.error as exc:
            raise ValueError(_CODE_DAMAGED) from exc
        if len(payload) > _CODE_MAX_PAYLOAD_BYTES or inflater.unconsumed_tail or not inflater.eof:
            raise ValueError(_CODE_DAMAGED)
    try:
        document = _cbor_decode(payload)
    except (ValueError, UnicodeDecodeError, OverflowError) as exc:
        raise ValueError(_CODE_DAMAGED) from exc
    if not (isinstance(document, list) and len(document) >= 2 and type(document[0]) is int
            and document[0] >= 1 and isinstance(document[1], dict)):
        raise ValueError(_CODE_DAMAGED)
    # A schema newer than this version is read with the newest defaults known here.
    schema = min(document[0], APPEARANCE_CODE_SCHEMA)
    settings = appearance_code_defaults(schema)
    skipped = 0
    for code_id, raw_value in document[1].items():
        setting = APPEARANCE_CODE_REGISTRY.get(code_id)
        if setting is None:
            skipped += 1
            continue
        if setting.retired is not None:
            continue
        try:
            settings[setting.name] = setting.codec.decode(raw_value)
        except (TypeError, ValueError):
            skipped += 1
    # Old-schema defaults of settings retired since then are not current settings.
    live = {s.name for s in APPEARANCE_CODE_REGISTRY.values() if s.retired is None}
    settings = {key: value for key, value in settings.items() if key in live}
    return {"settings": sanitize_appearance_settings(settings), "skipped": skipped}
