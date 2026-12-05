import requests
from concurrent.futures import ThreadPoolExecutor
from .reviews import ACCESSION

def uniprot_entry_contains(entry: dict, accession: str) -> bool:
    primary, separator, _ = accession.partition("-")
    if primary not in {entry["primaryAccession"], *entry.get("secondaryAccessions", [])}:
        return False
    return not separator or any(
        accession in isoform.get("isoformIds", [])
        for comment in entry.get("comments", []) if comment.get("commentType") == "ALTERNATIVE PRODUCTS"
        for isoform in comment.get("isoforms", [])
    )

def _uniprot_entry(accession: str, taxon_id: int) -> dict | None:
    primary = accession.split("-", 1)[0]
    try:
        with requests.get(f"https://rest.uniprot.org/uniprotkb/{primary}.json", timeout=(5, 12)) as response:
            response.raise_for_status()
            entry = response.json()
        if isinstance(entry, dict) and entry.get("entryType") == "Inactive":
            return None
        if entry["organism"]["taxonId"] == taxon_id and uniprot_entry_contains(entry, accession):
            return entry
    except (requests.RequestException, ValueError, TypeError, KeyError):
        pass
    return None

def lookup_human_uniprot_sources(accessions: set[str]) -> dict[str, str]:
    def lookup(accession: str) -> str:
        entry = _uniprot_entry(accession, 9606) if ACCESSION.fullmatch(accession) else None
        return {
            "UniProtKB reviewed (Swiss-Prot)": "Swiss-Prot",
            "UniProtKB unreviewed (TrEMBL)": "TrEMBL",
        }.get((entry or {}).get("entryType"), "Unresolved")

    ordered = sorted(accessions)
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(zip(ordered, pool.map(lookup, ordered)))

