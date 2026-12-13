"""Label colors that follow the fold change (docs/label_color_thresholds_plan.md).

A threshold below 0 colors the labels of nodes whose fold change is at or below it; a threshold
above 0 colors those at or above it. When several match, the most extreme one wins. Only single-
comparison pathways use them, for protein labels and WikiPathways metabolite labels inside a node.
"""
import json
import math
import re
from typing import Any, Dict, List

MAX_LABEL_COLOR_RULES = 6
_HEX_COLOR = re.compile(r"^#[0-9a-fA-F]{6}$")


def default_label_color_rules() -> Dict[str, Any]:
    """No thresholds: labels keep their usual colors until the user adds one."""
    return {"rules": [], "protein": True, "metabolite": True}


def normalize_label_color_rules(payload: Any) -> Dict[str, Any]:
    """The usable part of a saved rule set; anything malformed is dropped rather than raised.

    Accepts the dict itself or its JSON text. Values must be finite and nonzero, colors #rrggbb.
    A repeated value keeps its last color. At most MAX_LABEL_COLOR_RULES rules, sorted by value.
    """
    if isinstance(payload, str):
        try:
            payload = json.loads(payload) if payload.strip() else None
        except ValueError:
            payload = None
    result = default_label_color_rules()
    if not isinstance(payload, dict):
        return result
    for kind in ("protein", "metabolite"):
        if isinstance(payload.get(kind), bool):
            result[kind] = payload[kind]
    by_value: Dict[float, str] = {}
    raw_rules = payload.get("rules")
    # Shiny delivers arrays in input values as tuples.
    for rule in raw_rules if isinstance(raw_rules, (list, tuple)) else []:
        if not isinstance(rule, dict):
            continue
        try:
            value = round(float(rule.get("value")), 4)
        except (TypeError, ValueError, OverflowError):
            continue
        color = rule.get("color")
        if not math.isfinite(value) or value == 0 or not isinstance(color, str) or not _HEX_COLOR.match(color):
            continue
        by_value[value] = color.lower()
    kept = list(by_value.items())[:MAX_LABEL_COLOR_RULES]
    result["rules"] = [{"value": value, "color": color} for value, color in sorted(kept)]
    return result


def label_rule_color(config: Any, fold_change: Any, kind: str) -> Any:
    """Python twin of LABEL_RULE_COLOR_JS without the mode checks, for tests and server use."""
    rules = normalize_label_color_rules(config)
    try:
        fold = float(fold_change)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(fold) or not rules.get(kind, False):
        return None
    best = None
    for rule in rules["rules"]:
        value = rule["value"]
        if (fold <= value if value < 0 else fold >= value) and (best is None or abs(value) > abs(best["value"])):
            best = rule
    return best["color"] if best else None


# Shared by the pathway viewer (m3) and the Kinase-Substrate viewer (m7). Returns a color or null.
# options: kind ('protein' or 'metabolite'), multiComparison, staticSignificance, significant.
LABEL_RULE_COLOR_JS = """
const mkLabelRuleColor = (config, foldChange, options) => {
    const opts = options || {};
    if (opts.multiComparison || !config || typeof config !== 'object' || config[opts.kind] === false) return null;
    if (opts.staticSignificance && !opts.significant) return null;
    if (foldChange === null || foldChange === undefined || foldChange === '') return null;
    const fold = Number(foldChange);
    if (!Number.isFinite(fold)) return null;
    let best = null;
    (Array.isArray(config.rules) ? config.rules : []).forEach((rule) => {
        const value = Number(rule && rule.value);
        const color = String((rule && rule.color) || '');
        if (!Number.isFinite(value) || value === 0 || !/^#[0-9a-fA-F]{6}$/.test(color)) return;
        const hit = value < 0 ? fold <= value : fold >= value;
        if (hit && (!best || Math.abs(value) > Math.abs(best.value))) best = { value, color };
    });
    return best ? best.color : null;
};
"""
