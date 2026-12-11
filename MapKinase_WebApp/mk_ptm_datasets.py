"""Dataset-scoped PTM identity and combined display ranking.

Stamp provenance at ingestion, before species filtering or annotation. Filters
must carry source_row_ids with retained rows. Dataset IDs identify upload
instances, not modification types or filenames. This module does no annotation,
protein matching, placement, or measurement aggregation.
"""
from collections import Counter
from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass
import hashlib
import json
import math
import re
from types import MappingProxyType
from uuid import uuid4

from MapKinase_WebApp.mk_ptm_types import normalize_ptm_type
from MapKinase_WebApp.mk_selection_rules import (
    PTM_ONLY_PROTEIN_COLUMN, PTM_SUPPLEMENT_PROTEIN_COLUMN, comparison_headers, decode_site_annotations, is_regulatory,
    parse_site_positions, site_priority,
)


SUPPORTED_PTM_SHAPES = ("Circle", "Diamond", "Square")
PTM_INPUT_SLOTS = ("ptm", "ptm2", "ptm3")


def single_ptm_accession(value):
    accessions = set(re.split(r"[;,|/\s]+", str(value or "").strip().upper())) - {""}
    return next(iter(accessions)) if len(accessions) == 1 else ""


_MISSING_GENE = {"", "na", "n/a", "nan", "none", "null", "<na>"}


def ptm_protein_labels(datasets):
    """Protein labels from the PTM files' Gene Name columns, by UniProt ID.

    PTMs belong to a protein by UniProt ID alone. When they disagree on the gene
    name, the first name alphabetically (ignoring letter case) is the label.
    Accessions without any gene name are returned with their UniProt ID as label.
    Rows listing several accessions in one cell are skipped (no single protein).
    """
    names = {}
    for dataset in datasets:
        headers = list(dataset["headers"])
        gene_column = dataset.get("gene_column")
        gene_index = headers.index(gene_column) if gene_column in headers else None
        for row in dataset["rows"]:
            accession = single_ptm_accession(row[0])
            if not accession:
                continue
            name = str(row[gene_index] if gene_index is not None else "").strip()
            if name.casefold() in _MISSING_GENE:
                names.setdefault(accession, None)
                continue
            current = names.get(accession) or name
            names[accession] = min((current, name), key=lambda label: (label.casefold(), label))
    return {accession: name or accession for accession, name in names.items()}


def ptm_only_protein_table(datasets):
    """Build pathway identities from species-filtered PTMs without abundance values."""
    comparisons = list(dict.fromkeys(
        column for dataset in datasets for column in dataset["headers"] if column.startswith("C:")
    ))
    return unmeasured_protein_table(comparisons, ptm_protein_labels(datasets))


def _accession_tokens(value):
    tokens = set(re.split(r"[;,|/\s]+", str(value or "").strip().upper())) - {""}
    return tokens | {re.sub(r"-\d+$", "", token) for token in tokens}


def ptm_supplement_protein_table(protein_dataset, datasets):
    """Protein rows for PTM accessions that the protein file does not list.

    With a protein file, a PTM whose protein has no row would otherwise have no
    node to sit on. These rows carry no measurements (the node stays unfilled);
    their label comes from the PTM files' optional Gene Name column, else the
    UniProt ID. Returns None when every PTM protein is already in the protein file.
    """
    headers = list((protein_dataset or {}).get("headers") or [])
    if len(headers) < 2:
        return None
    listed = set()
    for row in (protein_dataset or {}).get("rows") or []:
        if row:
            listed |= _accession_tokens(row[0])
    labels = {accession: label for accession, label in ptm_protein_labels(datasets).items()
              if accession not in listed and re.sub(r"-\d+$", "", accession) not in listed}
    if not labels:
        return None
    comparisons = [header for header in headers if str(header).startswith("C:")]
    return {
        "headers": [headers[0], headers[1], *comparisons, PTM_SUPPLEMENT_PROTEIN_COLUMN],
        "rows": [[accession, label, *([None] * len(comparisons)), True]
                 for accession, label in sorted(labels.items())],
    }


def merge_protein_tables(measured, supplement):
    """The protein file's table followed by supplement rows, aligned by header name."""
    if not supplement or not supplement.get("rows"):
        return measured
    headers = list(measured.get("headers") or [])
    if PTM_SUPPLEMENT_PROTEIN_COLUMN not in headers:
        headers.append(PTM_SUPPLEMENT_PROTEIN_COLUMN)
    width = len(headers)
    rows = [list(row) + [None] * (width - len(row)) for row in measured.get("rows") or []]
    source = list(supplement["headers"])
    for row in supplement["rows"]:
        values = dict(zip(source, row))
        rows.append([values.get(header) for header in headers])
    return {**measured, "headers": headers, "rows": rows}


def unmeasured_protein_table(comparisons, names=None):
    """Supply viewer comparison columns and optional protein labels without abundance data."""
    return {
        "headers": ["UniProt ID", "Gene symbol / label", *comparisons, PTM_ONLY_PROTEIN_COLUMN],
        "rows": [[accession, name, *([None] * len(comparisons)), True]
                 for accession, name in sorted((names or {}).items())],
    }


def ptm_engine_configs(datasets, comparisons, symbol_template, include_psp=False):
    """Build independent engine configurations from processed upload instances."""
    configs = []
    for source in datasets:
        dataset = deepcopy(source)
        headers, rows = _table(dataset)
        rows = [list(row) for row in rows]
        modification = normalize_ptm_type(dataset.get('modification_type', dataset.get('type')))
        symbols = deepcopy(symbol_template) if modification != 'other' else []
        for rule in symbols:
            for key, value in rule.items():
                if isinstance(value, dict):
                    value['header_to_search'] = 'PSP: regulatory_site' if key == 'symbol_label_4_dict' else 'PSP: ON_FUNCTION'
        for column in (('PSP: regulatory_site', 'PSP: ON_FUNCTION') if modification != 'other' else ()):
            if column not in headers:
                headers.append(column)
                for row in rows:
                    row.append('')
        names = comparison_headers(comparisons)
        if any(name not in headers for name in names):
            raise ValueError('Missing required PTM comparison names.')
        tooltip_columns = [column for column in headers if column.startswith('T:')
                           and not column.startswith('T:__MK_SIGNIFICANCE_')]
        if include_psp:
            tooltip_columns.extend(column for column in headers if column.startswith('PSP:') and column not in {'PSP: regulatory_site', 'PSP: Site Annotations', 'PSP: MOD_RSD'})
        def suffix(column):
            return re.sub(r'\s+', ' ', column.split(':', 1)[-1].strip()).lower()
        outlines = {suffix(column): column for column in headers if column.lower().startswith('o:')}
        configs.append({
            **{key: deepcopy(dataset[key]) for key in ('dataset_id','name','source_revision','source_row_ids','source_row_numbers') if key in dataset},
            **({'measured_comparison_indices': list(dataset['measured_comparison_indices'])}
               if 'measured_comparison_indices' in dataset else {}),
            'type': modification.title(), 'modification_type': modification,
            'shape': dataset.get('shape', 'Circle'), 'file_path': dataset.get('source_label', ''),
            'data_headers': headers, 'data_rows': rows, 'uniprot_column': headers[0], 'site_column': headers[1],
            'main_columns': [(name, name) for name in names], 'outline_columns': [outlines.get(suffix(name)) for name in names],
            'modulation_column': 'PSP: regulatory_site' if modification != 'other' else '',
            'tooltip_columns': tooltip_columns, 'ptm_symbol_list': symbols,
        })
    return configs


def combined_ptm_table(datasets, modification_type=None):
    """Pool independent rows for consumers that still accept one aligned table.

    Pathway rendering uses the original collection, never this compatibility
    table. Dataset ownership remains explicit; rows are not grouped or averaged.
    """
    sources = [source for source in datasets if modification_type is None or
               normalize_ptm_type(source.get('modification_type')) == modification_type]
    if not sources:
        return None
    metadata = ['T: PTM Dataset ID', 'T: PTM Type', 'T: PTM Dataset Name', 'T: PTM Shape', 'T: PTM Observation ID', 'T: PTM Tie Token']
    headers = ['UniProt ID', 'Site Position']
    for source in sources:
        for header in source['headers'][2:]:
            if header not in headers and header not in metadata:
                headers.append(header)
    headers.extend(metadata)
    rows = []
    for source in sources:
        model = normalize_ptm_dataset(source, [header for header in source['headers'] if header.startswith('C:')])
        for row, observation in zip(source['rows'], model.observations):
            values = dict(zip(source['headers'][2:], row[2:]))
            values.update({'UniProt ID': row[0], 'Site Position': row[1],
                           'T: PTM Dataset ID': observation.dataset_id, 'T: PTM Type': observation.modification_type,
                           'T: PTM Dataset Name': source.get('name', 'PTM'), 'T: PTM Shape': source.get('shape', 'Circle'),
                           'T: PTM Observation ID': observation.observation_id, 'T: PTM Tie Token': observation.tie_token})
            rows.append([values.get(header, 'NA' if header.startswith('C:') else '') for header in headers])
    return {'headers': headers, 'rows': rows, 'main_columns': [header for header in headers if header.startswith('C:')]}


def _digest(value):
    """Version-1 canonical identity: UTF-8, sorted JSON keys, SHA-256."""
    encoded = json.dumps(value, sort_keys=True, ensure_ascii=True,
                         separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _text(value):
    return "" if value is None else str(value).strip()


def _table(dataset):
    headers = list(dataset.get("headers", dataset.get("data_headers", [])))
    rows = list(dataset.get("rows", dataset.get("data_rows", [])))
    if len(headers) < 2 or any(not isinstance(h, str) for h in headers):
        raise ValueError("PTM tables require identifier and site column headers.")
    if len(set(headers)) != len(headers):
        raise ValueError("Duplicate PTM column headers are ambiguous.")
    if any(len(row) != len(headers) for row in rows):
        raise ValueError("PTM row widths must match their column headers.")
    return headers, rows


def _source_records(headers, rows):
    # Strings also make source checksums safe for NaN placeholders. Measurement
    # parsing below separately rejects infinities and invalid numeric strings.
    return [dict(zip(headers, map(_text, row))) for row in rows]


def prepare_ptm_dataset(dataset, *, dataset_id=None):
    """Copy an upload and stamp persistent provenance before processing it.

    Call once per new upload. Reusing a stamped dataset preserves its identity;
    new uploads, including identical files, receive distinct IDs. Shape/name
    edits do not create new IDs. Source revisions describe the ingested table.
    """
    result = deepcopy(dataset)
    headers, rows = _table(result)
    identity = dataset_id if dataset_id is not None else result.get("dataset_id")
    identity = _text(identity) if identity is not None else "dataset-" + uuid4().hex
    if not identity:
        raise ValueError("PTM dataset ID must be nonempty.")
    if dataset_id is not None and result.get("dataset_id") not in (None, identity):
        raise ValueError("Cannot replace an existing PTM dataset identity.")
    result["dataset_id"] = identity
    records = _source_records(headers, rows)
    fingerprints = [_digest(record) for record in records]
    result.setdefault("source_revision", _digest(sorted(fingerprints)))
    if "source_row_ids" not in result:
        occurrences = Counter()
        row_ids = []
        for fingerprint in fingerprints:
            occurrences[fingerprint] += 1
            row_ids.append("row-" + _digest([fingerprint, occurrences[fingerprint]]))
        result["source_row_ids"] = row_ids
    row_ids = result["source_row_ids"]
    if (not isinstance(row_ids, (list, tuple)) or len(row_ids) != len(rows)
            or any(not isinstance(key, str) or not key.strip() for key in row_ids)
            or len(set(row_ids)) != len(row_ids)):
        raise ValueError("PTM source row IDs must be unique and accompany every row.")
    if "source_row_numbers" not in result:
        result["source_row_numbers"] = list(range(2, len(rows) + 2))
    numbers = result["source_row_numbers"]
    if (not isinstance(numbers, (list, tuple)) or len(numbers) != len(rows)
            or any(type(number) is not int or number < 2 for number in numbers)):
        raise ValueError("PTM source row numbers must accompany every row.")
    return result


def _measurement(value):
    text = _text(value)
    if not text or text.lower() in {"na", "nan"}:
        return None
    try:
        number = float(text)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid PTM measurement: {text!r}") from exc
    if not math.isfinite(number):
        raise ValueError(f"PTM measurements must be finite: {text!r}")
    return 0.0 if number == 0 else number


def select_ptm_source_rows(dataset, row_indices):
    """Copy a stamped table while carrying provenance through row filtering.

    Indices refer to the current table, not original line numbers. A filter may
    reorder rows but cannot duplicate an observation. This leaves the ingested
    source revision unchanged; processing caches must additionally key settings.
    """
    prepared = prepare_ptm_dataset(dataset)
    _, rows = _table(prepared)
    indices = tuple(row_indices)
    if (any(type(index) is not int or not 0 <= index < len(rows) for index in indices)
            or len(set(indices)) != len(indices)):
        raise ValueError("PTM row filters require unique valid row indices.")
    row_key = "rows" if "rows" in prepared else "data_rows"
    prepared[row_key] = [rows[index] for index in indices]
    for key in ("source_row_ids", "source_row_numbers"):
        prepared[key] = [prepared[key][index] for index in indices]
    return prepared


def _freeze(value):
    if isinstance(value, Mapping):
        return MappingProxyType({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(item) for item in value)
    return value


def _thaw(value):
    if isinstance(value, Mapping):
        return {key: _thaw(item) for key, item in value.items()}
    if isinstance(value, tuple):
        return [_thaw(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


@dataclass(frozen=True)
class PTMObservation:
    observation_id: str
    dataset_id: str
    dataset_name: str
    source_row_id: str
    source_row_number: int
    source_accession: str
    matched_accession: str
    site_label: str
    site_positions: tuple
    modification_type: str
    shape: str
    measurements: Mapping
    outlines: Mapping
    tooltip_values: Mapping
    site_annotations: tuple
    is_regulatory: bool
    selection_score: float
    tie_token: str

    def to_dict(self):
        """Return owned, JSON-safe values for payloads and saved projects."""
        return {name: _thaw(getattr(self, name)) for name in self.__dataclass_fields__}


@dataclass(frozen=True)
class PTMDataset:
    dataset_id: str
    name: str
    source_label: str
    source_revision: str
    modification_type: str
    shape: str
    observations: tuple


def normalize_ptm_dataset(dataset, comparisons):
    """Adapt one stamped canonical table/config without mutating the source.

    Legacy unstamped single datasets get a deterministic content ID. Identical
    independent uploads must be stamped with prepare_ptm_dataset first. Missing
    comparison coverage must already have explicit NA columns from input mapping;
    absent columns are an error rather than silently paired by position.
    """
    headers, rows = _table(dataset)
    revision = _digest(sorted(_digest(row) for row in _source_records(headers, rows)))
    prepared = prepare_ptm_dataset(
        dataset, dataset_id=dataset.get("dataset_id", "legacy-" + revision))
    dataset_id = prepared["dataset_id"]
    names = comparison_headers(comparisons)
    if not names or len(names) != len(set(names)):
        raise ValueError("PTM comparison names must be nonempty and unique.")
    if any(name not in headers for name in names):
        raise ValueError("Missing required PTM comparison names.")
    accession_column = dataset.get("uniprot_column", headers[0])
    site_column = dataset.get("site_column", headers[1])
    matched_column = dataset.get("matched_uniprot_column", accession_column)
    if any(column not in headers for column in (accession_column, site_column, matched_column)):
        raise ValueError("PTM identifier/site columns are missing.")
    modification = normalize_ptm_type(dataset.get("modification_type", dataset.get("type")))
    shape = _text(dataset.get("shape", "Circle")).title()
    if shape not in SUPPORTED_PTM_SHAPES:
        raise ValueError(f"Unsupported PTM shape: {shape!r}")
    name = _text(dataset.get("name")) or "PTM dataset"
    tooltip_columns = list(dataset.get("tooltip_columns", [h for h in headers if h.startswith("T:")]))
    if any(column not in headers for column in tooltip_columns):
        raise ValueError("PTM tooltip columns are missing.")
    regulatory_column = dataset.get("modulation_column", "PSP: regulatory_site")
    # Match the viewers' existing case/whitespace-normalized outline suffix
    # policy, independently of physical column order. Reject ambiguous aliases.
    def suffix(column):
        return re.sub(r"\s+", " ", column.split(":", 1)[-1].strip()).lower()

    outline_columns = {}
    for header in headers:
        if header.strip().lower().startswith("o:"):
            key = suffix(header)
            if key in outline_columns:
                raise ValueError("Duplicate PTM outline comparison suffixes are ambiguous.")
            outline_columns[key] = header
    observations = []
    for row, source_id, source_number in zip(rows, prepared["source_row_ids"], prepared["source_row_numbers"]):
        values = dict(zip(headers, row))
        accession, matched, label = (_text(values[column]) for column in
                                      (accession_column, matched_column, site_column))
        matched = matched or accession
        positions = tuple(parse_site_positions(label))
        if not accession or not matched or not positions:
            raise ValueError(f"Invalid PTM accession/site at source row {source_number}.")
        measurements = {column: _measurement(values[column]) for column in names}
        outlines = {column: _measurement(values.get(outline_columns.get(suffix(column)))) for column in names}
        regulatory = is_regulatory(values.get(regulatory_column, ""))
        annotations = decode_site_annotations(values.get("PSP: Site Annotations"))
        score = max((abs(value) for value in measurements.values() if value is not None), default=-math.inf)
        # Presentation and upload-instance identity deliberately do not contribute
        # to scientific ties. Hashing avoids alphabetical type precedence.
        tie_token = _digest({"accession": accession, "matched": matched,
                             "positions": positions, "modification": modification,
                             "measurements": measurements})
        observations.append(PTMObservation(
            observation_id="observation-" + _digest([dataset_id, source_id]),
            dataset_id=dataset_id, dataset_name=name, source_row_id=source_id,
            source_row_number=source_number, source_accession=accession,
            matched_accession=matched, site_label=label, site_positions=positions,
            modification_type=modification, shape=shape,
            measurements=_freeze(measurements), outlines=_freeze(outlines),
            tooltip_values=_freeze({column: deepcopy(values[column]) for column in tooltip_columns}),
            site_annotations=_freeze(deepcopy(annotations)), is_regulatory=regulatory,
            selection_score=score, tie_token=tie_token,
        ))
    return PTMDataset(dataset_id=dataset_id, name=name,
                      source_label=_text(dataset.get("source_label", dataset.get("file_path"))),
                      source_revision=prepared["source_revision"],
                      modification_type=modification, shape=shape,
                      observations=tuple(observations))


def observation_priority(observation):
    """Approved scientific priorities, followed by a neutral stable identity tie."""
    scientific = site_priority(observation.site_label, observation.is_regulatory,
                               observation.selection_score)[:3]
    return (*scientific, observation.tie_token, observation.observation_id)


def ranked_ptm_inventory(datasets, accession):
    """Return the full combined inventory; the display cap never discards data."""
    return build_ptm_inventory_index(datasets).get(accession, ())


def build_ptm_inventory_index(datasets, accession_key=None):
    """Group and rank once, allowing pathway catalogs to use indexed lookups.

    accession_key is an adapter-owned matching rule (for example CST's existing
    accession normalization). Source identity and source accessions stay intact.
    """
    datasets = tuple(datasets)
    ids = [dataset.dataset_id for dataset in datasets]
    if len(ids) != len(set(ids)):
        raise ValueError("Independent PTM datasets require distinct dataset IDs.")
    grouped = {}
    seen = set()
    for dataset in datasets:
        for observation in dataset.observations:
            if observation.observation_id in seen:
                raise ValueError("PTM observations require distinct observation IDs.")
            seen.add(observation.observation_id)
            accession = observation.matched_accession
            key = accession_key(accession) if accession_key else accession
            if key:
                grouped.setdefault(key, []).append(observation)
    return {key: tuple(sorted(items, key=observation_priority)) for key, items in grouped.items()}


def top_ptm_priorities(inventory):
    """Use each accession's highest-ranked observation from the complete PTM inventory."""
    return {accession: observation_priority(observations[0])
            for accession, observations in inventory.items() if observations}


def ptm_observation_metadata(observation):
    """Explicit ownership metadata shared by both payload adapters."""
    return {key: getattr(observation, key) for key in (
        "observation_id", "dataset_id", "dataset_name", "source_row_id",
        "source_row_number", "source_accession", "matched_accession",
        "modification_type", "shape",
    )}


def initial_ptm_observations(inventory, max_display):
    """Apply one total cap to an already combined, ranked inventory."""
    if type(max_display) is not int or max_display < 0:
        raise ValueError("PTM display cap must be a nonnegative integer.")
    return tuple(inventory[:max_display])
