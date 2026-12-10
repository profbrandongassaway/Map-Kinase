"""Controlled PTM types used by input mapping and PSP annotation."""

import re


PTM_TYPES = {
    "phosphorylation": "Phosphorylation",
    "ubiquitination": "Ubiquitination",
    "acetylation": "Acetylation",
    "methylation": "Methylation",
    "other": "Other",
}

_PSP_SUFFIX_TYPES = {
    "p": "phosphorylation",
    "ub": "ubiquitination",
    "ac": "acetylation",
    "me": "methylation",
    "m1": "methylation",
    "m2": "methylation",
    "m3": "methylation",
}


def normalize_ptm_type(value):
    key = str(value or "phosphorylation").strip().lower()
    if key not in PTM_TYPES:
        raise ValueError("Choose a supported PTM modification type.")
    return key


def psp_modification_type(mod_rsd):
    match = re.search(r"-([a-z0-9]+)$", str(mod_rsd or "").strip(), re.I)
    return _PSP_SUFFIX_TYPES.get(match.group(1).lower()) if match else None
