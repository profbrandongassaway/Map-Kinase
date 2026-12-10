import csv
import gzip
import os
import re
import sys
from pathlib import Path
from typing import Dict, Tuple, Any, List, Optional
import json

from MapKinase_WebApp.mk_selection_rules import parse_site_positions
from MapKinase_WebApp.mk_ptm_types import normalize_ptm_type, psp_modification_type


PSP_FIELDS = ["DOMAIN", "ON_FUNCTION", "ON_PROCESS", "ON_PROT_INTERACT", "ON_OTHER_INTERACT", "NOTES", "MOD_RSD"]


def _parse_mod_rsd(mod_rsd: str) -> Optional[str]:
    if not mod_rsd:
        return None
    match = re.match(r"^\D+(\d+)", mod_rsd)
    if not match:
        return None
    return match.group(1)


def load_regulatory_sites(base_dir: str, compressed_file: str = "Regulatory_sites.gz") -> Dict[Tuple[str, str, str, str], Dict[str, str]]:
    """
    Load PSP regulatory site data from annotation_files/phosphositeplus_files.
    Returns mapping: (ACC_ID, site_number, organism_lower, modification_type) -> row dict.
    """
    base_path = Path(base_dir)
    candidates = [
        base_path / "annotation_files" / "phosphositeplus_files",
        base_path / "annotation_files",
    ]
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        candidates.extend([
            Path(sys._MEIPASS) / "MapKinase_WebApp" / "annotation_files" / "phosphositeplus_files",
            Path(sys._MEIPASS) / "MapKinase_WebApp" / "annotation_files",
            Path(sys._MEIPASS) / "annotation_files" / "phosphositeplus_files",
            Path(sys._MEIPASS) / "annotation_files",
        ])
    full_path = None
    for folder in candidates:
        candidate = folder / compressed_file
        if candidate.exists():
            full_path = candidate
            break
    data: Dict[Tuple[str, str, str, str], Dict[str, str]] = {}
    if not full_path:
        print(f"PSP regulatory sites: file not found (searched: {[str(p) for p in candidates]})")
        return data
    print(f"PSP regulatory sites: loading {full_path}")
    try:
        with gzip.open(full_path, "rt", encoding="utf-8", errors="replace") as fh:
            header: List[str] = []
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if not header:
                    # Find the real header row (contains GENE and PROTEIN)
                    if "GENE" in parts and "PROTEIN" in parts:
                        header = [col.strip() for col in parts]
                    continue
                if len(parts) < len(header):
                    parts.extend([""] * (len(header) - len(parts)))
                entry = dict(zip(header, parts))
                acc_id = (entry.get("ACC_ID") or "").strip()
                mod_rsd_num = _parse_mod_rsd(entry.get("MOD_RSD", ""))
                organism = (entry.get("ORGANISM") or "").strip().lower()
                modification_type = psp_modification_type(entry.get("MOD_RSD"))
                if not acc_id or not mod_rsd_num or not organism or not modification_type:
                    continue
                key = (acc_id, mod_rsd_num, organism, modification_type)
                previous = data.get(key)
                if previous is None:
                    data[key] = entry
                else:
                    # A residue can have multiple PSP records (for example,
                    # distinct modification types or annotation contexts).
                    # Preserve all distinct values instead of silently keeping
                    # whichever row happened to be read last.
                    merged = dict(previous)
                    for field, value in entry.items():
                        old_value = str(merged.get(field) or "").strip()
                        new_value = str(value or "").strip()
                        if not new_value:
                            continue
                        if not old_value:
                            merged[field] = new_value
                            continue
                        old_parts = [part.strip() for part in old_value.split("; ") if part.strip()]
                        if new_value not in old_parts:
                            old_parts.append(new_value)
                            merged[field] = "; ".join(old_parts)
                    data[key] = merged
        print(f"PSP regulatory sites: loaded {len(data)} entries")
    except Exception as exc:
        print(f"Warning: failed to load PSP regulatory sites: {exc}")
    return data


def annotate_ptm_dataset(dataset: Dict[str, Any], species: str, regulatory_map: Dict[Tuple[str, str, str, str], Dict[str, str]], modification_type: str = "phosphorylation") -> Dict[str, Any]:
    """
    Annotate PTM dataset (dict with 'headers' and 'rows') with PSP info.
    Adds PSP: fields (including the preserved MOD_RSD values) and
    'regulatory_site' column.
    Only applies for species in {'human','mouse','rat'}.
    """
    species_key = (species or "").strip().lower()
    modification_type = normalize_ptm_type(modification_type)
    if species_key not in {"human", "mouse", "rat"}:
        return dataset
    headers: List[str] = list(dataset.get("headers") or [])
    rows: List[List[str]] = list(dataset.get("rows") or [])
    psp_headers = [f"PSP: {field}" for field in PSP_FIELDS]
    new_headers = headers + ["PSP: regulatory_site"] + psp_headers + ["PSP: Site Annotations"]
    out_rows: List[List[str]] = []
    for row in rows:
        row_vals = list(row)
        # Ensure row has base columns
        if len(row_vals) < len(headers):
            row_vals.extend([""] * (len(headers) - len(row_vals)))
        uniprot = (row_vals[0] or "").strip()
        site_raw = (row_vals[1] or "").strip()
        site_numbers = parse_site_positions(site_raw)
        reg_mark = ""
        psp_values = {field: "" for field in PSP_FIELDS}
        site_annotations = []
        for site_num in site_numbers:
            hit = regulatory_map.get((uniprot, str(site_num), species_key, modification_type)) if uniprot and modification_type != "other" else None
            # Older synthetic validation fixtures omit the modification key.
            # They are interpreted as phosphorylation only, never for another type.
            if hit is None and uniprot and modification_type == "phosphorylation":
                legacy = regulatory_map.get((uniprot, str(site_num), species_key))
                if legacy and psp_modification_type(legacy.get("MOD_RSD")) in (None, "phosphorylation"):
                    hit = legacy
            if hit:
                reg_mark = "+"
                for field in PSP_FIELDS:
                    value = str(hit.get(field, "") or "").strip()
                    if value:
                        old = [part.strip() for part in str(psp_values[field] or "").split("; ") if part.strip()]
                        if value not in old:
                            old.append(value)
                            psp_values[field] = "; ".join(old)
                if any(str(hit.get(field, "") or "").strip() for field in PSP_FIELDS):
                    site_annotations.append({
                        "site_position": site_num,
                        "annotation_source": "PhosphoSitePlus",
                        "values": {field: hit.get(field, "") for field in PSP_FIELDS if str(hit.get(field, "") or "").strip()},
                    })
        row_vals.append(reg_mark)
        row_vals.extend([psp_values[f] for f in PSP_FIELDS])
        row_vals.append(json.dumps(site_annotations, ensure_ascii=False, separators=(",", ":")))
        out_rows.append(row_vals)
    return {"headers": new_headers, "rows": out_rows}
