#!/usr/bin/env python3
"""Map human UniProt accessions to mouse and rat orthologs."""

from __future__ import annotations

import argparse
import json
import os
import re
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from itertools import product
from pathlib import Path
from typing import Dict, Iterable, List, Optional

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_REST_BASE = "https://rest.uniprot.org"
ENSEMBL_REST = "https://rest.ensembl.org"
REQUEST_TIMEOUT = 120
USER_AGENT = "OrthologMapper/1.2"
LOOKUP_CHUNK_SIZE = 500
UNIPROT_SEARCH_CHUNK_SIZE = 35
TARGET_TAXA = {"mouse": 10090, "rat": 10116}
MAX_WORKERS = min(16, max(4, (os.cpu_count() or 4) * 2))
_thread_local = threading.local()


def build_session() -> requests.Session:
    retry = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=1,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=("GET", "POST"),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=MAX_WORKERS, pool_maxsize=MAX_WORKERS)
    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session


def get_session() -> requests.Session:
    session = getattr(_thread_local, "session", None)
    if session is None:
        session = build_session()
        _thread_local.session = session
    return session


def unique_preserve(items: Iterable[str]) -> List[str]:
    out = []
    seen = set()
    for item in items:
        s = str(item).strip()
        if not s or s.lower() == "nan" or s in seen:
            continue
        seen.add(s)
        out.append(s)
    return out


def aggregate_values(series: pd.Series) -> List[str]:
    return unique_preserve(series.tolist())


def clean_uniprot_id(value):
    import pandas as pd
    import re

    if pd.isna(value):
        return None

    s = str(value).strip()
    if not s:
        return None

    # If multiple values are packed together, keep the first token only
    s = re.split(r"[;,\s]+", s)[0].strip()

    # Do NOT truncate the accession
    return s.upper()


def looks_like_uniprot_accession(value: str) -> bool:
    s = clean_uniprot_id(value)
    if not s:
        return False
    return bool(re.fullmatch(r"[A-Z0-9]{6,10}(?:-[1-9][0-9]*)?", s))


def first_existing_column(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lowered = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in lowered:
            return lowered[cand.lower()]
    return None


def chunks(seq: List[str], size: int):
    for i in range(0, len(seq), size):
        yield seq[i:i + size]


def read_input_ids(input_path: str, explicit_column: Optional[str] = None) -> pd.DataFrame:
    path = Path(input_path)
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")

    suffix = path.suffix.lower()
    if suffix in {".tsv", ".txt"}:
        try:
            df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
            col = explicit_column or first_existing_column(df, ["Entry", "UniProt", "UniProt ID", "Accession", "From"])
            if col is None and df.shape[1] == 1 and looks_like_uniprot_accession(df.columns[0]):
                df = pd.read_csv(path, sep="\t", dtype=str, header=None).fillna("")
                col = df.columns[0]
            if col is None and df.shape[1] == 1:
                col = df.columns[0]
            if col is None:
                raise ValueError("Could not determine UniProt ID column.")
            out = df[[col]].copy()
            out.columns = ["input_uniprot_id"]
        except Exception:
            with open(path, "r", encoding="utf-8") as fh:
                out = pd.DataFrame({"input_uniprot_id": [x.strip() for x in fh if x.strip()]})
    elif suffix == ".csv":
        df = pd.read_csv(path, dtype=str).fillna("")
        col = explicit_column or first_existing_column(df, ["Entry", "UniProt", "UniProt ID", "Accession", "From"])
        if col is None and df.shape[1] == 1 and looks_like_uniprot_accession(df.columns[0]):
            df = pd.read_csv(path, dtype=str, header=None).fillna("")
            col = df.columns[0]
        if col is None and df.shape[1] == 1:
            col = df.columns[0]
        if col is None:
            raise ValueError("Could not determine UniProt ID column.")
        out = df[[col]].copy()
        out.columns = ["input_uniprot_id"]
    elif suffix in {".xlsx", ".xls"}:
        df = pd.read_excel(path, dtype=str).fillna("")
        col = explicit_column or first_existing_column(df, ["Entry", "UniProt", "UniProt ID", "Accession", "From"])
        if col is None and df.shape[1] == 1:
            col = df.columns[0]
        if col is None:
            raise ValueError("Could not determine UniProt ID column.")
        out = df[[col]].copy()
        out.columns = ["input_uniprot_id"]
    else:
        with open(path, "r", encoding="utf-8") as fh:
            out = pd.DataFrame({"input_uniprot_id": [x.strip() for x in fh if x.strip()]})

    out["input_uniprot_id"] = out["input_uniprot_id"].map(clean_uniprot_id)
    out = out.dropna(subset=["input_uniprot_id"])
    out = out[out["input_uniprot_id"].astype(bool)].drop_duplicates().reset_index(drop=True)
    return out


def fetch_uniprot_entries(accessions: List[str]) -> Dict[str, List[Dict]]:
    session = get_session()
    bases = unique_preserve(accession.split("-", 1)[0] for accession in accessions if looks_like_uniprot_accession(accession))
    entries = defaultdict(list)
    for part in chunks(bases, UNIPROT_SEARCH_CHUNK_SIZE):
        query = " OR ".join(f"{field}:{acc}" for acc in part for field in ("accession", "sec_acc"))
        pending = set(part)
        url = UNIPROT_SEARCH_URL
        options = {"query": f"({query})", "format": "json", "size": 500}
        while url:
            response = session.get(url, params=options, timeout=REQUEST_TIMEOUT)
            response.raise_for_status()
            for entry in response.json()["results"]:
                known_ids = {entry["primaryAccession"], *entry.get("secondaryAccessions", [])}
                for accession in pending & known_ids:
                    entries[accession].append(entry)
            url = response.links.get("next", {}).get("url")
            options = None
    return dict(entries)


def stable_id(value: str) -> str:
    return str(value or "").split(".", 1)[0]


def normalize_sequence(value: str) -> str:
    return "".join(str(value or "").split()).rstrip("*").upper()


@lru_cache(maxsize=2048)
def uniprot_isoform_sequence(accession: str) -> str:
    response = get_session().get(f"{UNIPROT_REST_BASE}/uniprotkb/{accession}.fasta", timeout=REQUEST_TIMEOUT)
    if response.status_code in (400, 404):
        return ""
    response.raise_for_status()
    header, _, text = response.text.partition("\n")
    return normalize_sequence(text) if header.split("|")[1:2] == [accession] and ">" not in text else ""


def uniprot_sequence(entry: Dict, accession: str) -> str:
    if "-" in accession:
        return uniprot_isoform_sequence(accession)
    return normalize_sequence(entry.get("sequence", {}).get("value", ""))


def ensembl_references(entry: Dict) -> List[Dict]:
    return [
        {**{prop["key"]: stable_id(prop["value"]) for prop in crossref.get("properties", [])},
         "isoform": crossref.get("isoformId", "")}
        for crossref in entry.get("uniProtKBCrossReferences", []) if crossref.get("database") == "Ensembl"
    ]


def unique_entry(entries: Dict[str, List[Dict]], accession: str, taxon: int) -> Optional[Dict]:
    base = accession.split("-", 1)[0]
    matching = {entry["primaryAccession"]: entry for entry in entries.get(base, [])
                if entry.get("organism", {}).get("taxonId") == taxon}
    return next(iter(matching.values())) if len(matching) == 1 else None


def human_mapping(accession: str, entries: Dict[str, List[Dict]]) -> Dict:
    result = {"input_uniprot_id": accession, "human_uniprot": "", "human_gene_name": "",
              "protein_name": "", "human_ensembl_gene_id": "", "human_sequence": "",
              "human_mapping_status": "unresolved_human_accession"}
    entry = unique_entry(entries, accession, 9606)
    if not entry:
        return result
    primary = entry["primaryAccession"]
    resolved = accession if "-" in accession else primary
    genes = entry.get("genes", [])
    description = entry.get("proteinDescription", {})
    name = description.get("recommendedName") or next(iter(description.get("submissionNames", [])), {})
    gene_refs = ensembl_references(entry)
    isoform_refs = [ref for ref in gene_refs if ref["isoform"] == accession] if "-" in accession else []
    gene_ids = {ref["GeneId"] for ref in isoform_refs or gene_refs if re.fullmatch(r"ENSG\d+", ref.get("GeneId", ""))}
    result.update(
        human_uniprot=resolved,
        human_gene_name=genes[0].get("geneName", {}).get("value", "") if genes else "",
        protein_name=name.get("fullName", {}).get("value", ""),
        human_mapping_status="unique_ensembl_gene" if len(gene_ids) == 1 else
                             "ambiguous_ensembl_gene" if gene_ids else "no_ensembl_gene_cross_reference",
    )
    if len(gene_ids) == 1:
        result["human_ensembl_gene_id"] = next(iter(gene_ids))
        result["human_sequence"] = uniprot_sequence(entry, resolved)
    return result


def ensembl_species_name(target_species: str) -> str:
    species_map = {
        "mouse": "mus_musculus",
        "rat": "rattus_norvegicus",
        "human": "homo_sapiens",
    }
    return species_map.get(target_species.lower(), target_species)


def ensembl_homology_by_id(human_gene_id: str, target_species: str) -> List[Dict]:
    session = get_session()
    resp = session.get(
        f"{ENSEMBL_REST}/homology/id/human/{requests.utils.quote(human_gene_id)}",
        params={"type": "orthologues", "target_species": ensembl_species_name(target_species),
                "sequence": "protein", "aligned": 0},
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        timeout=REQUEST_TIMEOUT,
    )
    if resp.status_code in (400, 404):
        return []
    resp.raise_for_status()
    return [
        row for result in resp.json().get("data", []) for row in result.get("homologies", [])
        if row.get("type", "").startswith("ortholog_")
        and row.get("source", {}).get("id") == human_gene_id
        and row.get("target", {}).get("taxon_id") == TARGET_TAXA[target_species]
    ]


def fetch_gene_orthologs(human_gene_id: str) -> Dict:
    result = {}
    for species in TARGET_TAXA:
        try:
            result[species] = (ensembl_homology_by_id(human_gene_id, species), "")
        except requests.RequestException as error:
            result[species] = ([], str(error))
    return result


def fetch_display_name_map(ensembl_gene_ids: List[str]) -> Dict[str, str]:
    session = get_session()
    ids = unique_preserve(ensembl_gene_ids)
    if not ids:
        return {}

    out: Dict[str, str] = {}
    url = f"{ENSEMBL_REST}/lookup/id"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}

    for part in chunks(ids, LOOKUP_CHUNK_SIZE):
        resp = session.post(url, json={"ids": part}, headers=headers, timeout=REQUEST_TIMEOUT)
        resp.raise_for_status()
        payload = resp.json()
        if not isinstance(payload, dict):
            continue
        for gene_id in part:
            entry = payload.get(gene_id) or {}
            out[gene_id] = entry.get("display_name", "")

    return out


def fetch_protein_accessions(protein_id: str) -> List[str]:
    resp = get_session().get(
        f"{ENSEMBL_REST}/xrefs/id/{requests.utils.quote(protein_id)}",
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        timeout=REQUEST_TIMEOUT,
    )
    if resp.status_code in (400, 404):
        return []
    resp.raise_for_status()
    return unique_preserve(
        item.get("primary_id", "") for item in resp.json()
        if item.get("dbname") in {"Uniprot/SWISSPROT", "Uniprot/SPTREMBL"}
    )


def fetch_protein_uniprot_map(protein_ids: List[str], log=print) -> Dict[str, Optional[List[str]]]:
    ids = unique_preserve(protein_ids)
    if not ids:
        return {}

    out: Dict[str, Optional[List[str]]] = {}
    workers = min(MAX_WORKERS, len(ids))
    with ThreadPoolExecutor(max_workers=workers) as executor:
        future_to_id = {executor.submit(fetch_protein_accessions, protein_id): protein_id for protein_id in ids}
        for future in as_completed(future_to_id):
            protein_id = future_to_id[future]
            try:
                out[protein_id] = future.result()
            except Exception as exc:
                log(f"xrefs/id failed for {protein_id}: {exc}")
                out[protein_id] = None
    return out

def verified_target_accessions(target: Dict, species: str, accessions: List[str], entries: Dict[str, List[Dict]]) -> List[str]:
    reviewed, unreviewed = [], []
    sequence = normalize_sequence(target.get("seq", ""))
    if not sequence:
        return []
    for accession in accessions:
        entry = unique_entry(entries, accession, TARGET_TAXA[species])
        if not entry:
            continue
        refs = ensembl_references(entry)
        gene_ids = {ref["GeneId"] for ref in refs if ref.get("GeneId")}
        if gene_ids and stable_id(target["id"]) not in gene_ids:
            continue
        primary = entry["primaryAccession"]
        if "-" in accession:
            candidates = [accession]
        else:
            candidates = [primary] + unique_preserve(
                ref["isoform"] for ref in refs if ref.get("ProteinId") == stable_id(target["protein_id"])
                and ref["isoform"].startswith(primary + "-")
            )
        for candidate in candidates:
            if uniprot_sequence(entry, candidate) == sequence:
                bucket = reviewed if entry.get("entryType") == "UniProtKB reviewed (Swiss-Prot)" else unreviewed
                bucket.append(candidate)
                break
    return unique_preserve(reviewed or unreviewed)


def species_rows(human: Dict, species: str, homologies: List[Dict], failed: bool,
                 gene_names: Dict[str, str], xrefs: Dict[str, Optional[List[str]]],
                 entries: Dict[str, List[Dict]]) -> List[Dict]:
    if not homologies:
        status = "orthology_lookup_failed" if failed else "no_ortholog" if human["human_ensembl_gene_id"] else "no_verified_human_gene"
        return [{f"{species}_{field}": value for field, value in {
            "gene": "", "uniprot": "", "ensembl_gene_id": "", "protein_ensembl_id": "", "source_protein_ensembl_id": "",
            "orthology_type": "", "perc_id": "", "ensembl_perc_id": "", "protein_mapping_status": status,
        }.items()}]
    rows = []
    for item in homologies:
        target, source = item["target"], item["source"]
        protein = target.get("protein_id", "")
        candidates = xrefs.get(protein, [])
        identity = target.get("perc_id", "")
        source_sequence = normalize_sequence(source.get("seq", ""))
        matches_source = bool(source_sequence and source_sequence == human["human_sequence"])
        verified = []
        if not human["human_sequence"] or not source_sequence:
            status = "missing_human_protein_sequence"
        elif not matches_source:
            status = "human_sequence_differs_from_ensembl_peptide"
        elif candidates is None:
            status = "target_cross_reference_lookup_failed"
        elif not protein or not candidates:
            status = "no_target_protein_cross_reference"
        elif not normalize_sequence(target.get("seq", "")):
            status = "missing_target_protein_sequence"
        else:
            verified = verified_target_accessions(target, species, candidates, entries)
            status = "verified_exact_sequence" if verified else "target_accession_not_verified"
        for accession in verified or [""]:
            fields = {
                "gene": gene_names.get(target["id"], ""), "uniprot": accession, "ensembl_gene_id": target["id"],
                "protein_ensembl_id": protein, "source_protein_ensembl_id": source.get("protein_id", ""),
                "orthology_type": item["type"], "perc_id": identity if matches_source else "",
                "ensembl_perc_id": identity, "protein_mapping_status": status,
            }
            rows.append({f"{species}_{field}": value for field, value in fields.items()})
    return rows


def run_pipeline(
    input_path: str,
    out_prefix: str,
    explicit_column: Optional[str] = None,
    log=print,
):
    ids_df = read_input_ids(input_path, explicit_column=explicit_column)
    input_ids = ids_df["input_uniprot_id"].tolist()
    if not input_ids:
        raise ValueError("The input contains no UniProt accessions.")
    log(f"Found {len(input_ids)} unique UniProt IDs")

    log("Resolving human UniProt accessions to Ensembl gene IDs...")
    human_entries = fetch_uniprot_entries(input_ids)
    humans = [human_mapping(accession, human_entries) for accession in input_ids]
    genes = unique_preserve(human["human_ensembl_gene_id"] for human in humans)
    log(f"Fetching Ensembl orthologs for {len(genes)} human genes...")
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as pool:
        orthologs = dict(zip(genes, pool.map(fetch_gene_orthologs, genes)))
    for gene, related in orthologs.items():
        for species, (_, error) in related.items():
            if error:
                log(f"{species} homology failed for {gene}: {error}")
    targets = [item["target"] for related in orthologs.values() for rows, _ in related.values() for item in rows]
    gene_names = fetch_display_name_map([target["id"] for target in targets])
    xrefs = fetch_protein_uniprot_map([target.get("protein_id", "") for target in targets], log=log)
    log("Verifying target UniProt sequences...")
    target_entries = fetch_uniprot_entries([acc for ids in xrefs.values() for acc in (ids or [])])
    rows = []
    for human in humans:
        audit = {field: value for field, value in human.items() if field != "human_sequence"}
        related = orthologs.get(human["human_ensembl_gene_id"], {})
        by_species = []
        for species in TARGET_TAXA:
            homologies, error = related.get(species, ([], ""))
            by_species.append(species_rows(human, species, homologies, bool(error), gene_names, xrefs, target_entries))
        rows.extend({**audit, **mouse, **rat} for mouse, rat in product(*by_species))
    merged = pd.DataFrame(rows)

    long_df = merged[
        [
            "input_uniprot_id",
            "human_uniprot",
            "human_gene_name",
            "human_ensembl_gene_id",
            "protein_name",
            "mouse_gene",
            "mouse_uniprot",
            "mouse_ensembl_gene_id",
            "mouse_orthology_type",
            "mouse_perc_id",
            "rat_gene",
            "rat_uniprot",
            "rat_ensembl_gene_id",
            "rat_orthology_type",
            "rat_perc_id",
            "human_mapping_status",
            "mouse_source_protein_ensembl_id",
            "mouse_protein_ensembl_id",
            "mouse_ensembl_perc_id",
            "mouse_protein_mapping_status",
            "rat_source_protein_ensembl_id",
            "rat_protein_ensembl_id",
            "rat_ensembl_perc_id",
            "rat_protein_mapping_status",
        ]
    ].rename(
        columns={
            "input_uniprot_id": "Human UniProt (input)",
            "human_uniprot": "Human UniProt (resolved)",
            "human_gene_name": "Human gene",
            "human_ensembl_gene_id": "Human Ensembl gene",
            "protein_name": "Human protein name",
            "mouse_gene": "Mouse gene",
            "mouse_uniprot": "Mouse UniProt",
            "mouse_ensembl_gene_id": "Mouse Ensembl gene",
            "mouse_orthology_type": "Mouse orthology type",
            "mouse_perc_id": "Mouse % identity",
            "rat_gene": "Rat gene",
            "rat_uniprot": "Rat UniProt",
            "rat_ensembl_gene_id": "Rat Ensembl gene",
            "rat_orthology_type": "Rat orthology type",
            "rat_perc_id": "Rat % identity",
            "human_mapping_status": "Human mapping status",
            "mouse_source_protein_ensembl_id": "Human Ensembl protein (mouse comparison)",
            "mouse_protein_ensembl_id": "Mouse Ensembl protein",
            "mouse_ensembl_perc_id": "Mouse Ensembl % identity",
            "mouse_protein_mapping_status": "Mouse protein mapping status",
            "rat_source_protein_ensembl_id": "Human Ensembl protein (rat comparison)",
            "rat_protein_ensembl_id": "Rat Ensembl protein",
            "rat_ensembl_perc_id": "Rat Ensembl % identity",
            "rat_protein_mapping_status": "Rat protein mapping status",
        }
    ).drop_duplicates().sort_values(
        ["Human UniProt (input)", "Mouse gene", "Rat gene"],
        na_position="last"
    )

    agg = (
        long_df.groupby(
            ["Human UniProt (input)", "Human UniProt (resolved)", "Human gene", "Human Ensembl gene", "Human protein name"],
            dropna=False,
        )
        .agg(
            {
                "Mouse gene": aggregate_values,
                "Mouse UniProt": aggregate_values,
                "Mouse Ensembl gene": aggregate_values,
                "Mouse orthology type": aggregate_values,
                "Mouse % identity": aggregate_values,
                "Rat gene": aggregate_values,
                "Rat UniProt": aggregate_values,
                "Rat Ensembl gene": aggregate_values,
                "Rat orthology type": aggregate_values,
                "Rat % identity": aggregate_values,
            }
        )
        .reset_index()
    )

    for col in [
        "Mouse gene", "Mouse UniProt", "Mouse Ensembl gene", "Mouse orthology type", "Mouse % identity",
        "Rat gene", "Rat UniProt", "Rat Ensembl gene", "Rat orthology type", "Rat % identity",
    ]:
        agg[f"{col} JSON"] = agg[col].map(json.dumps)

    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    long_path = str(prefix) + "_long.tsv"
    agg_path = str(prefix) + "_aggregated.tsv"
    long_df.to_csv(long_path, sep="\t", index=False)
    agg.to_csv(agg_path, sep="\t", index=False)

    log(f"Wrote: {long_path}")
    log(f"Wrote: {agg_path}")

    return long_path, agg_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", required=True, metavar="FILE", help="TXT, TSV, CSV, or Excel file with human UniProt accessions",
    )
    parser.add_argument(
        "--out-prefix", required=True, metavar="PREFIX", help="Prefix for the _long.tsv and _aggregated.tsv outputs",
    )
    parser.add_argument("--column", metavar="NAME", help="Name of the UniProt accession column")
    args = parser.parse_args()
    run_pipeline(args.input, args.out_prefix, explicit_column=args.column)


if __name__ == "__main__":
    main()
