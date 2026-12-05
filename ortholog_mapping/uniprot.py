"""Classify ortholog accessions and find same-gene Swiss-Prot entries in their mapped isoform groups."""

from dataclasses import dataclass
import re

import requests

from ensembl_mapper import TARGET_TAXA, UNIPROT_REST_BASE, fetch_uniprot_entries, get_session


ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]*)?")
ENTRY_TYPES = {
    "UniProtKB reviewed (Swiss-Prot)": "Swiss-Prot",
    "UniProtKB unreviewed (TrEMBL)": "TrEMBL",
}
TIMEOUT = (5, 12)
LOOKUP_ERRORS = (requests.RequestException, KeyError, TypeError, ValueError, AttributeError)


@dataclass(frozen=True)
class UniProtResult:
    entry_status: str
    isoform_status: str = "not_applicable"
    added_ids: tuple[str, ...] = ()
    error: str = ""


def has_accession(entry: dict, accession: str) -> bool:
    base, separator, _ = accession.partition("-")
    if base not in (entry["primaryAccession"], *entry.get("secondaryAccessions", [])):
        return False
    return not separator or any(
        accession in isoform.get("isoformIds", [])
        for comment in entry.get("comments", []) if comment.get("commentType") == "ALTERNATIVE PRODUCTS"
        for isoform in comment.get("isoforms", [])
    )


def find_entry(session: requests.Session, accession: str, taxon: int) -> dict | None:
    base = accession.split("-", 1)[0]
    with session.get(f"{UNIPROT_REST_BASE}/uniprotkb/{base}.json", timeout=TIMEOUT) as response:
        if response.status_code in (400, 404, 410):
            return None
        response.raise_for_status()
        entry = response.json()
    if entry["entryType"] == "Inactive" or entry["organism"]["taxonId"] != taxon or not has_accession(entry, accession):
        return None
    return entry


def isoform_groups(session: requests.Session, accessions: list[str]):
    url = f"{UNIPROT_REST_BASE}/genecentric/search"
    params = {"query": " OR ".join(f"accession:{accession}" for accession in accessions), "size": 50}
    while url:
        with session.get(url, params=params, timeout=TIMEOUT) as response:
            response.raise_for_status()
            groups = response.json()["results"]
            url = response.links.get("next", {}).get("url")
            params = None
        yield from groups


def mapped_swiss_prot_ids(session: requests.Session, targets: set[tuple[int, str]]) -> dict[tuple[int, str], tuple[str, ...]]:
    added_ids = {target: set() for target in targets}
    for group in isoform_groups(session, sorted({primary for _, primary in targets})):
        members = (group["canonicalProtein"], *group.get("relatedProteins", []))
        for original in members:
            target = (original["organism"]["taxonId"], original["id"])
            if target not in added_ids:
                continue
            gene = original.get("geneName")
            if not isinstance(gene, str) or not gene.strip():
                continue

            for member in members:
                accession = member["id"]
                if (accession != target[1] and ACCESSION.fullmatch(accession)
                        and ENTRY_TYPES.get(member["entryType"]) == "Swiss-Prot"
                        and member["organism"]["taxonId"] == target[0] and member.get("geneName") == gene):
                    added_ids[target].add(accession)
    return {target: tuple(sorted(choices)) for target, choices in added_ids.items()}


def lookup_ortholog(species: str, accession: str) -> UniProtResult:
    if not ACCESSION.fullmatch(accession):
        return UniProtResult("unresolved")
    taxon = TARGET_TAXA[species.lower()]
    session = get_session()
    try:
        entry = find_entry(session, accession, taxon)
        status = ENTRY_TYPES.get(entry["entryType"], "unresolved") if entry else "unresolved"
    except LOOKUP_ERRORS as error:
        return UniProtResult("lookup_failed", error=f"UniProtKB lookup failed ({error})")

    if status != "TrEMBL":
        return UniProtResult(status)

    return lookup_single_isoform_group(session, (taxon, entry["primaryAccession"]))


def lookup_single_isoform_group(session: requests.Session, source: tuple[int, str]) -> UniProtResult:
    try:
        added_ids = mapped_swiss_prot_ids(session, {source})[source]
    except LOOKUP_ERRORS as error:
        return UniProtResult("TrEMBL", "lookup_failed", error=f"Mapped isoform lookup failed ({error})")
    return UniProtResult("TrEMBL", "match_found" if added_ids else "no_match", added_ids)


def lookup_ortholog_batch(targets: list[tuple[str, str]]) -> dict[tuple[str, str], UniProtResult]:
    if len(targets) == 1:
        species, accession = targets[0]
        return {targets[0]: lookup_ortholog(species, accession)}

    results = {}
    trembl = {}
    try:
        entries = fetch_uniprot_entries([accession for _, accession in targets])
        for species, accession in targets:
            taxon = TARGET_TAXA[species.lower()]
            base = accession.split("-", 1)[0]
            verified = {
                entry["primaryAccession"]: entry for entry in entries.get(base, [])
                if entry["entryType"] in ENTRY_TYPES and entry["organism"]["taxonId"] == taxon
                and has_accession(entry, accession)
            }
            entry = verified.get(base) or (next(iter(verified.values())) if len(verified) == 1 else None)
            status = ENTRY_TYPES[entry["entryType"]] if entry else "unresolved"
            key = (species, accession)
            if status == "TrEMBL":
                trembl[key] = (taxon, entry["primaryAccession"])
            else:
                results[key] = UniProtResult(status)
    except LOOKUP_ERRORS:
        return {key: lookup_ortholog(*key) for key in targets}

    if trembl:
        session = get_session()
        sources = set(trembl.values())
        try:
            matches = mapped_swiss_prot_ids(session, sources)
        except LOOKUP_ERRORS:
            by_source = {source: lookup_single_isoform_group(session, source) for source in sources}
        else:
            by_source = {source: UniProtResult("TrEMBL", "match_found" if choices else "no_match", choices)
                         for source, choices in matches.items()}
        results.update({key: by_source[source] for key, source in trembl.items()})
    return results
