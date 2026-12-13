"""Session-scoped upload, map, align, review workflow for the Shiny app."""
import csv
import asyncio
import json
import logging
import math
from pathlib import Path

from shiny import reactive, render, ui
from shiny.types import SilentException

from MapKinase_WebApp.m1_file_processor import validate_session_upload, validate_protein_file, validate_ptm_file
from MapKinase_WebApp.mk_example_citations import example_citation
from MapKinase_WebApp.mk_input_mapping import (
    alignment_problems, canonicalize, comparison_family, label_problems, comparison_label, comparison_identity, dataset_kind, dataset_label, read_source, required_identifiers, roles_for, roles_from_categories, source_error, suggest_roles,
)
from MapKinase_WebApp.mk_input_mapping_ui import ALIGNMENT_SCRIPT, STYLES, alignment_table, preview, category_selectors, required_marker, section, table
from MapKinase_WebApp.mk_input_layout_ui import layout_selector_card
from MapKinase_WebApp.mk_security_limits import MAX_TOTAL_UPLOAD_SIZE_MB, validate_total_upload_size_from_sizes
from MapKinase_WebApp.mk_session_workspace import safe_session_path
from MapKinase_WebApp.mk_ptm_types import PTM_TYPES, normalize_ptm_type
from MapKinase_WebApp.mk_ptm_datasets import PTM_INPUT_SLOTS, SUPPORTED_PTM_SHAPES, prepare_ptm_dataset

LOGGER = logging.getLogger(__name__)


_SETTINGS_FORMAT = "map-kinase-input-settings"
_SETTINGS_VERSION = 4
_MAX_SETTINGS_FILE_BYTES = 1024 * 1024
_PROTEIN_PTM_ROLES = ("protein", *PTM_INPUT_SLOTS)
_INPUT_EXAMPLE_CHOICES = {
    "": "Choose an example",
    "aldehoff": "Aldehoff et al. (acetylation in adipocytes)",
    "awasthi_multitissue": "Awasthi et al. (multi-tissue) (EGF stimulation)",
    "awasthi_kidney": "Awasthi et al. (kidney tissue) (EGF stimulation)",
    "gassaway": "Gassaway et al. (T-cell activation)",
    "udeshi": "Udeshi et al. (ubiquitylation profiling)",
}
INPUT_EXAMPLES = {
    "aldehoff": ("Aldehoff", "aldehoff_map-kinase-input-settings.json", {
        "protein": "aldehoff_protein.txt", "ptm": "aldehoff_phospho.txt",
        "ptm2": "aldehoff_acetylation.txt", "metabolite": "aldehoff_metabolomics.txt",
    }),
    "awasthi_kidney": ("Awasthi kidney", "awasthi_kidney_map-kinase-input-settings (1).json", {
        "protein": "awasthi_kidney_protein.txt", "ptm": "awasthi_kidney_phospho.txt",
    }),
    "awasthi_multitissue": ("Awasthi multi-tissue", "awasthi_multitissue_map-kinase-input-settings (1).json", {
        "protein": "awasthi_multitissue_protein.txt", "ptm": "awasthi_multitissue_phospho.txt",
    }),
    "gassaway": ("Gassaway", "gassaway_map-kinase-input-settings.json", {
        "protein": "gassaway_protein.txt", "ptm": "gassaway_phospho_wPPN.txt",
    }),
    "udeshi": ("Udeshi", "udeshi_map-kinase-input-settings.json", {
        "protein": "udeshi_protein.txt", "ptm": "udeshi_ubiquitylome.txt", "ptm2": "udeshi_acetylome.txt",
    }),
}
_DEFAULT_LAYOUT_OPTIONS = {
    "layout": "basic", "significance_source": "p_q", "threshold": 0.05,
    "multi_comparison": False, "fold_cutoff_enabled": False, "fold_cutoff": 1.0,
}
_DEFAULT_PTM_SHAPES = dict(zip(PTM_INPUT_SLOTS, ("circle", "diamond", "square")))
_SETTINGS_INITIAL_STATUS = "Restore a saved settings file after uploading tables, or download settings after applying mappings."
_PROFILE_CATEGORIES = {
    "protein": ("uniprot", "gene", "comparison", "outline", "pvalue", "significance", "tooltip"),
    **{role: ("uniprot", "site", "gene", "comparison", "outline", "pvalue", "significance", "tooltip")
       for role in PTM_INPUT_SLOTS},
    "metabolite": ("hmdb", "comparison", "outline", "pvalue", "significance", "tooltip"),
}


def _column_ref(source, index):
    header = str(source["headers"][index])
    occurrence = sum(1 for prior in source["headers"][:index] if str(prior) == header)
    return {"header": header, "occurrence": occurrence}


def _validate_settings_document(document):
    """Accept only the small, versioned data-only input mapping schema."""
    def exact_keys(value, expected, label):
        if not isinstance(value, dict) or set(value) != set(expected):
            raise ValueError(f"Settings file has an invalid {label} structure.")

    def valid_ref(value, nullable=False):
        if value is None and nullable:
            return None
        exact_keys(value, ("header", "occurrence"), "column reference")
        header, occurrence = value["header"], value["occurrence"]
        if (not isinstance(header, str) or len(header) > 512
                or any(ord(char) < 32 or ord(char) == 127 for char in header)
                or any(0xD800 <= ord(char) <= 0xDFFF for char in header)
                or not isinstance(occurrence, int) or isinstance(occurrence, bool)
                or occurrence < 0 or occurrence > 10000):
            raise ValueError("Settings file contains an invalid column reference.")
        return {"header": header, "occurrence": occurrence}

    required_keys = {"format", "version", "datasets", "comparisons"}
    if not isinstance(document, dict) or not required_keys.issubset(document) or not set(document).issubset(required_keys | {"species", "ptm_type", "ptm_settings", "layout_options"}):
        raise ValueError("Settings file has an invalid top-level structure.")
    if document["format"] != _SETTINGS_FORMAT or type(document["version"]) is not int or document["version"] not in {1, 2, 3, _SETTINGS_VERSION}:
        raise ValueError("This settings file format or version is not supported.")
    datasets = document["datasets"]
    if not isinstance(datasets, dict) or not datasets or not set(datasets).issubset(_PROFILE_CATEGORIES):
        raise ValueError("Settings file must include protein, PTM, or metabolite column mappings.")
    metabolite_only = set(datasets) == {"metabolite"}
    clean_datasets = {}
    required = {"protein": ("uniprot", "gene", "comparison"),
                "ptm": ("uniprot", "site", "comparison"),
                "ptm2": ("uniprot", "site", "comparison"),
                "ptm3": ("uniprot", "site", "comparison"),
                "metabolite": ("hmdb", "comparison")}
    for role, dataset in datasets.items():
        exact_keys(dataset, ("columns",), f"{role} dataset")
        columns = dataset["columns"]
        if not isinstance(columns, dict) or not set(columns).issubset(_PROFILE_CATEGORIES[role]):
            raise ValueError(f"Settings file has invalid {role} column categories.")
        if not set(required[role]).issubset(columns):
            raise ValueError(f"Settings file is missing required {role} columns.")
        clean_columns = {}
        for category, raw in columns.items():
            many = category in {"comparison", "outline", "pvalue", "significance", "tooltip"}
            values = raw if many else [raw]
            if not isinstance(values, list) or (category in required[role] and not values):
                raise ValueError(f"Settings file has invalid {role} {category} mappings.")
            if len(values) > 1000:
                raise ValueError("Settings file contains too many columns.")
            refs = [valid_ref(item) for item in values]
            keys = [(item["header"], item["occurrence"]) for item in refs]
            if len(keys) != len(set(keys)):
                raise ValueError(f"Settings file repeats a {role} column mapping.")
            clean_columns[category] = refs if many else refs[0]
        clean_datasets[role] = {"columns": clean_columns}

    comparisons = document["comparisons"]
    if not isinstance(comparisons, list) or not 1 <= len(comparisons) <= 500:
        raise ValueError("Settings file must contain between 1 and 500 comparisons.")
    clean_comparisons = []
    labels = []
    for item in comparisons:
        item = dict(item) if isinstance(item, dict) else item
        if document['version'] == 1 and isinstance(item, dict):
            item.update(ptm2_fill=None, ptm2_outline=None)
        if document['version'] < 3 and isinstance(item, dict):
            item.update(protein_significance=None, ptm_significance=None, ptm2_significance=None, ptm3_significance=None,
                        metabolite_significance=None, metabolite_outline=None)
        if document['version'] < 4 and isinstance(item, dict):
            item.update(ptm3_fill=None, ptm3_outline=None, ptm3_significance=None)
        exact_keys(item, ("label", "protein", "protein_outline", "protein_significance", "ptm_fill", "ptm_outline",
                          "ptm_significance", "ptm2_fill", "ptm2_outline", "ptm2_significance",
                          "ptm3_fill", "ptm3_outline", "ptm3_significance", "metabolite_fill",
                          "metabolite_outline", "metabolite_significance"), "comparison")
        label = item["label"]
        if (not isinstance(label, str) or not label.strip() or len(label) > 200
                or any(ord(char) < 32 or ord(char) == 127 or 0xD800 <= ord(char) <= 0xDFFF for char in label)):
            raise ValueError("Settings file contains an invalid comparison name.")
        labels.append(label.strip().casefold())
        clean_comparisons.append({
            "label": label.strip(),
            "protein": valid_ref(item["protein"], nullable=True),
            "protein_outline": valid_ref(item["protein_outline"], nullable=True),
            "protein_significance": valid_ref(item["protein_significance"], nullable=True),
            "ptm_fill": valid_ref(item["ptm_fill"], nullable=True),
            "ptm_outline": valid_ref(item["ptm_outline"], nullable=True),
            "ptm_significance": valid_ref(item["ptm_significance"], nullable=True),
            "ptm2_fill": valid_ref(item["ptm2_fill"], nullable=True),
            "ptm2_outline": valid_ref(item["ptm2_outline"], nullable=True),
            "ptm2_significance": valid_ref(item["ptm2_significance"], nullable=True),
            "ptm3_fill": valid_ref(item["ptm3_fill"], nullable=True),
            "ptm3_outline": valid_ref(item["ptm3_outline"], nullable=True),
            "ptm3_significance": valid_ref(item["ptm3_significance"], nullable=True),
            "metabolite_fill": valid_ref(item["metabolite_fill"], nullable=True),
            "metabolite_outline": valid_ref(item["metabolite_outline"], nullable=True),
            "metabolite_significance": valid_ref(item["metabolite_significance"], nullable=True),
        })
    for row in clean_comparisons:
        if row['protein'] is not None and 'protein' not in clean_datasets:
            raise ValueError('The settings file references a protein comparison without a protein file mapping.')
        if metabolite_only and row["metabolite_fill"] is None:
            raise ValueError("Each comparison requires a metabolite measurement in a metabolite-only run.")
        if not metabolite_only and row['protein'] is None and not any(row[role+'_fill'] is not None for role in PTM_INPUT_SLOTS):
            raise ValueError('Each comparison requires a protein or PTM measurement.')
    if len(labels) != len(set(labels)):
        raise ValueError("Settings file comparison names must be unique.")
    if "ptm" not in clean_datasets and any(row["ptm_fill"] is not None or row["ptm_outline"] is not None for row in clean_comparisons):
        raise ValueError("Settings file contains PTM alignment without PTM column mappings.")
    if "ptm2" not in clean_datasets and any(row["ptm2_fill"] is not None or row["ptm2_outline"] is not None for row in clean_comparisons):
        raise ValueError("Settings file contains PTM 2 alignment without PTM column mappings.")
    if "ptm3" not in clean_datasets and any(row["ptm3_fill"] is not None or row["ptm3_outline"] is not None for row in clean_comparisons):
        raise ValueError("Settings file contains PTM 3 alignment without PTM column mappings.")
    if "metabolite" not in clean_datasets and any(row["metabolite_fill"] is not None for row in clean_comparisons):
        raise ValueError("Settings file contains metabolite alignment without metabolite column mappings.")
    clean = {"format": _SETTINGS_FORMAT, "version": _SETTINGS_VERSION,
             "datasets": clean_datasets, "comparisons": clean_comparisons}
    raw_layout = document.get("layout_options")
    if raw_layout is None:
        has_outline = any(row[f"{role}_outline"] is not None for row in clean_comparisons
                          for role in ("protein", *PTM_INPUT_SLOTS, "metabolite"))
        raw_layout = {"layout": "two_dimensions" if has_outline else "basic",
                      "significance_source": "p_q", "threshold": 0.05, "multi_comparison": False}
    if isinstance(raw_layout, dict):
        raw_layout = {"fold_cutoff_enabled": False, "fold_cutoff": 1.0, **raw_layout}
    exact_keys(raw_layout, ("layout", "significance_source", "threshold", "multi_comparison",
                            "fold_cutoff_enabled", "fold_cutoff"), "layout options")
    layout = raw_layout["layout"]
    significance_source = raw_layout["significance_source"]
    if (not isinstance(layout, str) or layout not in {"basic", "two_dimensions", "outline_significance", "static_significance"}
            or not isinstance(significance_source, str) or significance_source not in {"p_q", "plus"}):
        raise ValueError("Settings file has an invalid layout selection.")
    try:
        threshold = float(raw_layout["threshold"])
    except (TypeError, ValueError, OverflowError):
        raise ValueError("Settings file has an invalid significance threshold.") from None
    if not 0 <= threshold <= 1 or type(raw_layout["multi_comparison"]) is not bool:
        raise ValueError("Settings file has invalid layout options.")
    fold_enabled = raw_layout.get("fold_cutoff_enabled", False)
    fold_cutoff = raw_layout.get("fold_cutoff", 1.0)
    if type(fold_enabled) is not bool or type(fold_cutoff) not in (int, float):
        raise ValueError("Settings file has an invalid fold-change cutoff.")
    try:
        fold_cutoff = float(fold_cutoff)
    except OverflowError:
        raise ValueError("Settings file has an invalid fold-change cutoff.") from None
    if not math.isfinite(fold_cutoff) or fold_cutoff < 0:
        raise ValueError("Settings file has an invalid fold-change cutoff.")
    clean["layout_options"] = {"layout": layout, "significance_source": significance_source,
                               "threshold": threshold, "multi_comparison": raw_layout["multi_comparison"],
                               "fold_cutoff_enabled": fold_enabled, "fold_cutoff": fold_cutoff}
    significance_layout = raw_layout["layout"] in {"outline_significance", "static_significance"}
    for row in clean_comparisons:
        for role in ("protein", *PTM_INPUT_SLOTS, "metabolite"):
            measured = row["protein"] is not None if role == "protein" else row[f"{role}_fill"] is not None
            sig = row[f"{role}_significance"]
            outline = row[f"{role}_outline"]
            if (not measured or role not in clean_datasets) and (sig is not None or outline is not None):
                raise ValueError("Unmeasured datasets cannot carry outline or significance alignments.")
            if significance_layout and role != "metabolite" and role in clean_datasets and measured and sig is None:
                raise ValueError(f"Settings file is missing a {role} significance alignment for {row['label']}.")
            if (not significance_layout or not measured) and sig is not None:
                raise ValueError("Settings file has a significance alignment outside a measured significance layout.")
            if raw_layout["layout"] != "two_dimensions" and outline is not None:
                raise ValueError("Settings file has an outline alignment outside Two-Dimensions layout.")
    if "species" in document:
        species = document["species"]
        if not isinstance(species, str) or not species or len(species) > 80 or any(ord(char) < 32 for char in species):
            raise ValueError("Settings file contains an invalid species selection.")
        clean["species"] = species
    if "ptm_type" in document:
        ptm_type = document["ptm_type"]
        if not isinstance(ptm_type, str) or ptm_type not in PTM_TYPES:
            raise ValueError("Settings file contains an invalid PTM modification type.")
        clean["ptm_type"] = ptm_type
    options = document.get('ptm_settings', {})
    if not isinstance(options, dict) or not set(options).issubset(PTM_INPUT_SLOTS):
        raise ValueError('Invalid per-dataset PTM settings.')
    clean['ptm_settings'] = {}
    for role, option in options.items():
        exact_keys(option, ('name', 'type', 'shape'), 'PTM settings')
        clean['ptm_settings'][role] = _validate_ptm_options(option)
    return clean


def _validate_ptm_options(option):
    name = option.get('name')
    if not isinstance(name, str) or not name.strip() or len(name) > 80 or any(ord(char) < 32 or 0xD800 <= ord(char) <= 0xDFFF for char in name):
        raise ValueError('PTM dataset names must contain 1–80 printable characters.')
    shape = option.get('shape')
    if not isinstance(shape, str) or shape not in {shape.lower() for shape in SUPPORTED_PTM_SHAPES}:
        raise ValueError('Choose a supported PTM shape.')
    ptm_type = option.get('type')
    if not isinstance(ptm_type, str):
        raise ValueError('Choose a supported PTM modification type.')
    return {'name': name.strip(), 'type': normalize_ptm_type(ptm_type), 'shape': shape}


def register_input_mapping(input, output, session, states, helpers, settings):
    sources = reactive.Value({})
    failures = reactive.Value({})
    staged = reactive.Value(None)
    generation = reactive.Value(0)
    alignment_generation = reactive.Value(0)
    committed = reactive.Value(None)
    feedback = reactive.Value({"errors": [], "text": "Upload a protein, PTM, or metabolite table to begin. PTM-only inputs require a Gene Name column in each PTM table; with a protein table it is optional and labels proteins that only have PTMs."})
    validation_progress = reactive.Value({"stage": "Waiting to validate", "detail": "", "state": "idle"})
    settings_feedback = reactive.Value(_SETTINGS_INITIAL_STATUS)
    example_feedback = reactive.Value("")
    active_example_settings = reactive.Value(None)
    active_source_mode = reactive.Value("user")
    dataset_roles = (*_PROTEIN_PTM_ROLES, "metabolite")
    visible_ptm_slots = reactive.Value({PTM_INPUT_SLOTS[0]})
    role_drafts = {}

    def value(key):
        try:
            return input[key]()
        except (KeyError, AttributeError, SilentException):
            # Shiny raises SilentException for controls that were not rendered,
            # such as metabolite p/q selectors when that file has no p/q column.
            return None

    def ptm_options(role):
        slot_number = PTM_INPUT_SLOTS.index(role) + 1
        return _validate_ptm_options({'name': f'PTM {slot_number}',
                                      'type': value(f'input_{role}_type') or 'phosphorylation',
                                      'shape': value(f'input_{role}_shape') or _DEFAULT_PTM_SHAPES[role]})

    def layout_options():
        layout = str(value("input_layout") or "basic")
        if layout not in {"basic", "two_dimensions", "outline_significance", "static_significance"}:
            raise ValueError("Choose a supported layout.")
        source = str(value("input_significance_source") or "p_q")
        if source not in {"p_q", "plus"}:
            raise ValueError("Choose p/q values or + flags for significance.")
        active_threshold = layout in {"outline_significance", "static_significance"} and source == "p_q"
        try:
            threshold = float(value("input_significance_threshold") if value("input_significance_threshold") is not None else 0.05)
        except (TypeError, ValueError):
            if active_threshold:
                raise ValueError("The p/q threshold must be between 0 and 1.") from None
            threshold = 0.05
        if not 0 <= threshold <= 1:
            if active_threshold:
                raise ValueError("The p/q threshold must be between 0 and 1.")
            threshold = 0.05
        fold_enabled = bool(value("input_significance_fold_cutoff_enabled")) if active_threshold else False
        try:
            fold_cutoff = float(value("input_significance_fold_cutoff") if value("input_significance_fold_cutoff") is not None else 1.0)
        except (TypeError, ValueError):
            if fold_enabled:
                raise ValueError("The minimum fold-change magnitude must be zero or greater.") from None
            fold_cutoff = 1.0
        if not math.isfinite(fold_cutoff) or fold_cutoff < 0:
            if fold_enabled:
                raise ValueError("The minimum fold-change magnitude must be zero or greater.")
            fold_cutoff = 1.0
        return {"layout": layout, "significance_source": source, "threshold": threshold,
                "fold_cutoff_enabled": fold_enabled, "fold_cutoff": fold_cutoff,
                "multi_comparison": bool(value("input_multi_comparison"))}

    def clear_validated(message):
        committed.set(None)
        for role in dataset_roles:
            states[role]["validated"].set(None)
            states[role]["validation"].set({"valid": False, "comparisons": [], "errors": [], "status": message})
            states[role]["preview"].set(None)
        helpers["invalidate"](message)

    def reset_role(role):
        # Preserve unrelated manual role choices when another file is added/replaced.
        epoch = generation.get()
        for other, source in sources.get().items():
            try:
                role_drafts[other] = read_dataset_roles(other, source, epoch)
            except ValueError:
                pass
        role_drafts.pop(role, None)
        current = dict(sources.get())
        current.pop(role, None)
        sources.set(current)
        errors = dict(failures.get())
        errors.pop(role, None)
        failures.set(errors)
        states[role]["size"].set(0)
        states[role]["path"].set(None)
        generation.set(generation.get() + 1)
        staged.set(None)
        clear_validated("Files changed. Assign columns and review the alignment before running.")

    def read_dataset_source(path, filename, role, size):
        source = read_source(path, filename)
        source.update(filename=filename, size=size)
        if role in PTM_INPUT_SLOTS:
            source['source_row_numbers'] = list(source['row_numbers'])
            source = prepare_ptm_dataset(source)
        return source

    def stage_upload(role):
        if value("input_mode") == "examples":
            return
        upload = value(f"input_{role}_upload")
        if not upload:
            # Empty initial file controls must not clear another dataset's mapping.
            if role in sources.get() or role in failures.get():
                reset_role(role)
            return
        reset_role(role)
        info = upload[0] if isinstance(upload, list) else None
        path = ""
        try:
            result = validate_session_upload(info, session=session, expected_role=dataset_kind(role), session_id=helpers["session_id"]())
            path = result.datapath
            if not result.valid:
                raise ValueError(result.user_message)
            size = helpers["file_size"](path)
            sizes = [entry["size"] for entry in sources.get().values()] + [size]
            if not validate_total_upload_size_from_sizes(sizes)[0]:
                raise ValueError(f"Combined upload size cannot exceed {MAX_TOTAL_UPLOAD_SIZE_MB} MB.")
            source = read_dataset_source(path, result.sanitized_filename, role, size)
            current = dict(sources.get())
            current[role] = source
            sources.set(current)
            states[role]["size"].set(size)
            states[role]["path"].set(result.sanitized_filename)
            feedback.set({"errors": [], "text": "File read. Review the suggested column roles, then build the comparison alignment."})
        except (ValueError, OSError, UnicodeError, csv.Error) as exc:
            errors = dict(failures.get())
            errors[role] = str(exc)
            failures.set(errors)
            states[role]["validation"].set({"valid": False, "comparisons": [], "errors": [str(exc)], "status": "File could not be read."})
            feedback.set({"errors": [f"{dataset_label(role)}: {exc}"], "text": "Replace or remove the file to continue."})
        finally:
            helpers["cleanup"](path, f"{role} source parsed for mapping")
            helpers["clear_busy"]("File read. Review the column mappings.")

    def register_upload(role):
        @reactive.Effect
        @reactive.event(input[f"input_{role}_upload"])
        def _upload():
            stage_upload(role)

        @reactive.Effect
        @reactive.event(input[f"map_remove_{role}"])
        def _remove():
            if value("input_mode") == "examples":
                return
            reset_role(role)
            helpers["send"]("mk_mapping_clear_file", {"id": f"input_{role}_upload"})
            feedback.set({"errors": [], "text": f"{dataset_label(role)} file removed. Rebuild the alignment for the remaining files."})

        @output(id=f"map_file_{role}")
        @render.ui
        def _file_status():
            source = sources.get().get(role)
            error = failures.get().get(role)
            if error:
                return ui.div(error, class_="mk-import-error", role="alert")
            if not source:
                return ui.div("No file loaded", class_="mk-import-small")
            return ui.div(f"File read · {source['filename']} · {len(source['rows']):,} rows · {len(source['headers'])} columns", class_="mk-import-file")

    for role in dataset_roles:
        register_upload(role)

    @reactive.Effect
    @reactive.event(input.input_add_ptm_dataset)
    def _add_ptm_slot():
        if value("input_mode") == "examples":
            return
        visible = set(visible_ptm_slots.get())
        next_role = next((role for role in PTM_INPUT_SLOTS if role not in visible), None)
        if next_role is None:
            return
        visible.add(next_role)
        visible_ptm_slots.set(visible)
        helpers["send"]("mk_mapping_show_ptm_slot", {"role": next_role, "at_max": len(visible) == len(PTM_INPUT_SLOTS)})

    @reactive.Effect
    @reactive.event(input.input_hide_ptm_slot)
    def _hide_ptm_slot():
        if value("input_mode") == "examples":
            return
        request = value("input_hide_ptm_slot")
        role = request.get("role") if isinstance(request, dict) else None
        if role not in PTM_INPUT_SLOTS[1:]:
            return
        visible = set(visible_ptm_slots.get())
        visible.discard(role)
        visible_ptm_slots.set(visible)
        helpers["send"]("mk_mapping_set_ptm_add_enabled", {"enabled": len(visible) < len(PTM_INPUT_SLOTS)})

    def read_dataset_roles(role, source, epoch):
        selections = {category: value(f"map_category_{epoch}_{role}_{category}")
                      for category in roles_for(role) if category != "ignore"}
        controls_missing = all(selection is None for selection in selections.values())
        options = layout_options()
        active = {"comparison", "tooltip", "uniprot", "gene", "site", "hmdb"}
        if options["layout"] == "two_dimensions":
            active.add("outline")
        elif options["layout"] in {"outline_significance", "static_significance"}:
            active.add("pvalue" if options["significance_source"] == "p_q" else "significance")
        selections = {category: selected if category in active else [] for category, selected in selections.items()}
        if controls_missing:
            return [candidate if candidate in active else "ignore" for candidate in suggest_roles(source, role)]
        return roles_from_categories(source, role, selections)

    def read_roles():
        result = {}
        epoch = generation.get()
        for role, source in sources.get().items():
            result[role] = read_dataset_roles(role, source, epoch)
        return result

    def resolve_ref(source, ref):
        matches = [index for index, header in enumerate(source["headers"]) if str(header) == ref["header"]]
        occurrence = ref["occurrence"]
        if occurrence >= len(matches):
            raise ValueError(f"Column '{ref['header']}' was not found in the uploaded file. Check that you selected the matching data file.")
        return matches[occurrence]

    def _parse_settings_file(path):
        def object_without_duplicates(pairs):
            result = {}
            for key, item in pairs:
                if key in result:
                    raise ValueError("Settings file contains a duplicate JSON key.")
                result[key] = item
            return result

        def reject_constant(_value):
            raise ValueError("Settings file contains an invalid JSON number.")

        size = Path(path).stat().st_size
        if size == 0 or size > _MAX_SETTINGS_FILE_BYTES:
            raise ValueError("Settings files must be nonempty and no larger than 1 MB.")
        text = Path(path).read_text(encoding="utf-8")
        document = json.loads(text, object_pairs_hook=object_without_duplicates, parse_constant=reject_constant)
        return _validate_settings_document(document)

    def restored_mapping(document, current_sources):
        species = document.get("species")
        if species is not None:
            if species not in settings.get("species", {}):
                raise ValueError("Saved species is not available in this version of Map-Kinase.")
        if not current_sources:
            raise ValueError("Upload the matching data files before restoring saved settings.")
        missing = set(document["datasets"]) - set(current_sources)
        if missing:
            labels = ", ".join(dataset_label(role) for role in sorted(missing))
            raise ValueError(f"Upload the matching {labels} file(s) before restoring these settings.")

        new_role_drafts = {}
        category_positions = {}
        current_epoch = generation.get()
        for role, source in current_sources.items():
            if role not in document["datasets"]:
                mapped = read_dataset_roles(role, source, current_epoch)
                new_role_drafts[role] = mapped
                category_positions[role] = {
                    category: [index for index, assigned in enumerate(mapped) if assigned == category]
                    for category in _PROFILE_CATEGORIES[role]
                }
                continue
            columns = document["datasets"][role]["columns"]
            selections = {}
            resolved = {}
            for category, refs in columns.items():
                values = refs if isinstance(refs, list) else [refs]
                indexes = [resolve_ref(source, ref) for ref in values]
                resolved[category] = indexes
                selections[category] = [str(index) for index in indexes] if category in {"comparison", "outline", "pvalue", "significance", "tooltip"} else str(indexes[0])
            mapped = roles_from_categories(source, role, selections)
            required = {"protein": ("uniprot", "gene", "comparison"),
                        "ptm": ("uniprot", "site", "comparison"),
                        "metabolite": ("hmdb", "comparison")}[dataset_kind(role)]
            for category in required:
                if mapped.count(category) != 1 and category != "comparison":
                    raise ValueError(f"The restored {dataset_label(role)} mapping needs exactly one {category} column.")
            if not resolved.get("comparison"):
                raise ValueError(f"The restored {dataset_label(role)} mapping has no comparison columns.")
            new_role_drafts[role] = mapped
            category_positions[role] = resolved

        protein = current_sources.get("protein")
        protein_comparisons = category_positions.get("protein", {}).get("comparison", [])
        comparison_rows = document["comparisons"]
        profile_protein_columns = [resolve_ref(protein, row["protein"]) if row["protein"] is not None and protein else None for row in comparison_rows]
        if [c for c in profile_protein_columns if c is not None] != protein_comparisons:
            raise ValueError("Saved comparisons do not match the protein comparison columns in this file.")

        alignments = {role: {"fill": {}, "outline": {}, "significance": {}} for role in current_sources}
        seen = {role: {"comparison": [], "outline": [], "pvalue": [], "significance": []} for role in current_sources}
        saved_layout = document["layout_options"]
        significance_category = "pvalue" if saved_layout["significance_source"] == "p_q" else "significance"
        comparisons = []
        for index, row in enumerate(comparison_rows):
            comparison_id = f"p{index}"
            protein_index = profile_protein_columns[index]
            label = row["label"]
            comparisons.append({"id": comparison_id, "label": label, "column": protein_index,
                                "source_header": protein["headers"][protein_index] if protein is not None and protein_index is not None else label})
            if protein_index is not None:seen["protein"]["comparison"].append(protein_index)
            protein_outline = row["protein_outline"]
            if protein_outline is not None:
                column = resolve_ref(protein, protein_outline)
                if column not in category_positions["protein"].get("outline", []):
                    raise ValueError("Saved protein outline alignment does not match its selected outline columns.")
                alignments["protein"]["outline"][comparison_id] = str(column)
                seen["protein"]["outline"].append(column)
            elif "outline" in category_positions.get("protein", {}):
                alignments["protein"]["outline"][comparison_id] = ""
            protein_significance = row.get("protein_significance")
            if protein_significance is not None:
                column = resolve_ref(protein, protein_significance)
                alignments["protein"]["significance"][comparison_id] = str(column)
                seen["protein"][significance_category].append(column)

            for role in (*PTM_INPUT_SLOTS, "metabolite"):
                fill_key = f"{role}_fill"
                outline_key = f"{role}_outline"
                if role not in current_sources or role not in document["datasets"]:
                    continue
                fill_ref = row[fill_key]
                if fill_ref is None:
                    alignments[role]["fill"][comparison_id] = ""
                else:
                    column = resolve_ref(current_sources[role], fill_ref)
                    if column not in category_positions[role].get("comparison", []):
                        raise ValueError(f"Saved {dataset_label(role)} comparison alignment does not match its selected columns.")
                    alignments[role]["fill"][comparison_id] = str(column)
                    seen[role]["comparison"].append(column)
                if outline_key and outline_key in row and row[outline_key] is not None:
                    column = resolve_ref(current_sources[role], row[outline_key])
                    if column not in category_positions[role].get("outline", []):
                        raise ValueError("Saved PTM outline alignment does not match its selected outline columns.")
                    alignments[role]["outline"][comparison_id] = str(column)
                    seen[role]["outline"].append(column)
                elif outline_key and "outline" in category_positions[role]:
                    alignments[role]["outline"][comparison_id] = ""
                significance_ref = row.get(f"{role}_significance")
                if significance_ref is not None:
                    column = resolve_ref(current_sources[role], significance_ref)
                    alignments[role]["significance"][comparison_id] = str(column)
                    seen[role][significance_category].append(column)

        for role in current_sources:
            for category in ("comparison", "outline", "pvalue", "significance"):
                expected = category_positions[role].get(category, [])
                if sorted(seen[role][category]) != sorted(expected):
                    # An omitted optional dataset can keep its existing automatic suggestions.
                    if role in document["datasets"]:
                        raise ValueError(f"Saved {dataset_label(role)} {category} columns are not each assigned exactly once.")

        return {"roles": new_role_drafts, "comparisons": comparisons, "alignments": alignments, **saved_layout}

    def _restore_settings(document):
        config = restored_mapping(document, sources.get())
        role_drafts.clear()
        role_drafts.update(config["roles"])
        species = document.get("species")
        if species is not None:
            helpers["send"]("mk_mapping_restore_species", {"value": species})
        helpers["send"]("mk_mapping_restore_ptm_type", {"value": document.get("ptm_type", "phosphorylation")})
        for role, option in document.get("ptm_settings", {}).items():
            helpers['send']('mk_mapping_restore_ptm_options', {'role': role, **option})
        helpers["send"]("mk_mapping_restore_layout", document["layout_options"])
        generation.set(generation.get() + 1)
        alignment_generation.set(alignment_generation.get() + 1)
        staged.set(config)
        clear_validated("Saved settings loaded. Review the restored mappings and apply them to validate.")
        if "protein" not in config["roles"] and any(
            "gene" not in roles for role, roles in config["roles"].items() if role in PTM_INPUT_SLOTS
        ):
            settings_feedback.set("Saved settings loaded. Choose a Gene Name column in each PTM table, then rebuild the comparison alignment.")
        else:
            settings_feedback.set("Saved settings loaded. Review the column and comparison selections before applying.")

    @reactive.Effect
    @reactive.event(input.input_example, ignore_init=True)
    async def _load_example():
        if value("input_mode") != "examples":
            return
        key = value("input_example")
        if key in (None, ""):
            if active_example_settings.get() is not None:
                reset_input()
            return
        if not isinstance(key, str) or key not in INPUT_EXAMPLES:
            example_feedback.set("Choose an example from the list.")
            return
        label, preset, files = INPUT_EXAMPLES[key]
        directory = Path(settings["sample_dir"])
        try:
            document = _parse_settings_file(directory / preset)
            if set(document["datasets"]) != set(files):
                raise ValueError("Bundled files and saved dataset roles differ.")
            loaded = {}
            for role, filename in files.items():
                path = directory / filename
                size = path.stat().st_size
                loaded[role] = read_dataset_source(path, filename, role, size)
            config = restored_mapping(document, loaded)
            ptm_settings = {
                role: document["ptm_settings"].get(role, {"name": dataset_label(role), "type": "phosphorylation", "shape": _DEFAULT_PTM_SHAPES[role]})
                for role in PTM_INPUT_SLOTS if role in loaded
            }
            example_feedback.set(f"Validating {label}…")
            result = await validate_mappings(config, loaded, config["comparisons"], document["layout_options"], ptm_settings,
                                             lambda role, kind, key: config["alignments"][role][kind].get(key))
            if result is None:
                example_feedback.set(f"Could not validate {label}.")
                return
        except (ValueError, OSError, UnicodeError, csv.Error, RecursionError) as exc:
            LOGGER.warning("Example dataset could not be loaded | example=%s | error=%s", key, exc)
            example_feedback.set(f"Could not load the {label} example. Check its bundled data and settings files.")
            return
        replace_sources(loaded)
        clear_validated("Example mappings validated.")
        publish_mappings(*result)
        active_example_settings.set(document)
        # The example starts in the Multi-Comparison mode saved with it; the user can change it afterwards.
        helpers["send"]("mk_mapping_restore_layout", document["layout_options"])
        await report_validation("Validation complete", f"{len(loaded)} dataset(s) ready.", "complete")
        example_feedback.set("")
        settings_feedback.set("The example's saved mappings are available to download.")

    @reactive.Effect
    @reactive.event(input.input_mapping_settings_upload)
    def _import_settings_file():
        uploads = value("input_mapping_settings_upload")
        if not uploads or value("input_mode") == "examples":
            return
        info = uploads[0] if isinstance(uploads, list) else None
        path = ""
        try:
            checked = validate_session_upload(info, session=session, expected_role="custom_pathway", session_id=helpers["session_id"]())
            path = checked.datapath
            if not checked.valid:
                raise ValueError(checked.user_message)
            document = _parse_settings_file(path)
            _restore_settings(document)
        except (ValueError, OSError, UnicodeError, RecursionError, json.JSONDecodeError) as exc:
            settings_feedback.set(f"Could not load settings: {exc}")
        finally:
            helpers["cleanup"](path, "input mapping settings import")
            helpers["send"]("mk_mapping_clear_file", {"id": "input_mapping_settings_upload"})

    def export_settings_document():
        if not mapping_is_current():
            raise ValueError("Apply and validate the current mappings before downloading settings.")
        if value("input_mode") == "examples":
            return active_example_settings.get()
        current_sources = sources.get()
        roles = read_roles()
        config = staged.get()
        epoch = alignment_generation.get()
        document_datasets = {}
        for role, source in current_sources.items():
            selected_roles = roles[role]
            columns = {}
            for category in _PROFILE_CATEGORIES[role]:
                indexes = [index for index, assigned in enumerate(selected_roles) if assigned == category]
                if category in {"comparison", "outline", "pvalue", "significance", "tooltip"}:
                    columns[category] = [_column_ref(source, index) for index in indexes]
                elif indexes:
                    if len(indexes) != 1:
                        raise ValueError(f"{dataset_label(role)} must have exactly one {category} column.")
                    columns[category] = _column_ref(source, indexes[0])
            document_datasets[role] = {"columns": columns}

        rows = []
        for item in config["comparisons"]:
            key = item["id"]
            label = str(value(f"map_label_{epoch}_{key}") or "").strip()
            protein_source = current_sources.get("protein")
            protein_column = item.get("column")
            protein_outline = None
            if "outline" in roles.get("protein", []):
                selected = value(f"map_outline_{epoch}_protein_{key}")
                if selected not in (None, ""):
                    protein_outline = _column_ref(protein_source, int(selected))
            row = {"label": label, "protein": _column_ref(protein_source, protein_column) if protein_source is not None and protein_column is not None else None,
                   "protein_outline": protein_outline, "protein_significance": None,
                   **{f"{role}_{kind}": None for role in (*PTM_INPUT_SLOTS, "metabolite")
                      for kind in ("fill", "outline", "significance")}}
            if layout_options()["layout"] in {"outline_significance", "static_significance"}:
                selected = value(f"map_significance_{epoch}_protein_{key}")
                if selected not in (None, ""):
                    row["protein_significance"] = _column_ref(protein_source, int(selected))
            for role in (*PTM_INPUT_SLOTS, "metabolite"):
                if role not in current_sources:
                    continue
                selected = value(f"map_fill_{epoch}_{role}_{key}")
                if selected not in (None, "", "__missing__"):
                    row[f'{role}_fill'] = _column_ref(current_sources[role], int(selected))
                if "outline" in roles[role]:
                    selected_outline = value(f"map_outline_{epoch}_{role}_{key}")
                    if selected_outline not in (None, ""):
                        row[f'{role}_outline'] = _column_ref(current_sources[role], int(selected_outline))
                if layout_options()["layout"] in {"outline_significance", "static_significance"}:
                    selected_sig = value(f"map_significance_{epoch}_{role}_{key}")
                    if selected_sig not in (None, ""):
                        row[f'{role}_significance'] = _column_ref(current_sources[role], int(selected_sig))
            rows.append(row)
        return _validate_settings_document({"format": _SETTINGS_FORMAT, "version": _SETTINGS_VERSION,
                                            "species": value("input_species") or settings.get("default_species"),
                                            "ptm_type": normalize_ptm_type(value("input_ptm_type")),
                                            "ptm_settings": {role: ptm_options(role) for role in PTM_INPUT_SLOTS if role in current_sources},
                                            "datasets": document_datasets, "comparisons": rows,
                                            "layout_options": layout_options()})

    def download_settings_file():
        try:
            document = export_settings_document()
            settings_feedback.set("Input settings file is ready. It contains mappings only, with no data rows or file paths.")
            return json.dumps(document, indent=2, ensure_ascii=True).encode("utf-8")
        except (ValueError, TypeError, KeyError, OSError) as exc:
            settings_feedback.set(str(exc))
            raise

    @output(id="input_mapping_settings_status")
    @render.text
    def _settings_status():
        return settings_feedback.get()

    def signature():
        config = staged.get()
        if not config:
            return None
        epoch = alignment_generation.get()
        options = layout_options()
        mapping_options = {"layout": options["layout"]}
        if options["layout"] in {"outline_significance", "static_significance"}:
            mapping_options.update(significance_source=options["significance_source"],
                                   threshold=options["threshold"])
            if options["significance_source"] == "p_q":
                mapping_options.update(fold_cutoff_enabled=options["fold_cutoff_enabled"],
                                       fold_cutoff=options["fold_cutoff"] if options["fold_cutoff_enabled"] else None)
        parts = [read_roles(), mapping_options]
        for role in PTM_INPUT_SLOTS:
            if role in sources.get():
                parts.append(ptm_options(role))
        for item in config["comparisons"]:
            key = item["id"]
            parts.append(value(f"map_label_{epoch}_{key}"))
            for role in dataset_roles:
                if role not in sources.get():
                    continue
                if role != "protein":
                    parts.append(value(f"map_fill_{epoch}_{role}_{key}"))
                if "outline" in config["roles"][role]:
                    parts.append(value(f"map_outline_{epoch}_{role}_{key}"))
                if options["layout"] in {"outline_significance", "static_significance"}:
                    parts.append(value(f"map_significance_{epoch}_{role}_{key}"))
        return parts

    def mapping_is_current():
        if value("input_mode") == "examples":
            return active_example_settings.get() is not None
        try:
            return committed.get() is not None and signature() == committed.get()
        except ValueError:
            return False

    @reactive.Effect
    def _invalidate_edits():
        previous = committed.get()
        if previous is None:
            return
        try:
            changed = signature() != previous
        except ValueError:
            changed = True
        if changed:
            clear_validated("Mapping changed. Review and apply the mappings again before running.")
            feedback.set({"errors": [], "text": "Mapping changed. Apply mappings again to validate your current choices."})

    @reactive.Effect
    @reactive.event(input.map_build_alignment)
    def _build_alignment():
        if value("input_mode") == "examples":
            return
        clear_validated("Review comparison alignment, then apply mappings.")
        try:
            if failures.get():
                raise ValueError("Replace or remove files that could not be read.")
            current_sources = sources.get()
            if not current_sources:
                raise ValueError("Upload a protein, PTM, or metabolite file first.")
            roles = read_roles()
            for role, selected in roles.items():
                for name in required_identifiers(role, ptm_only="protein" not in roles):
                    if selected.count(name) != 1:
                        label = "Gene Name" if name == "gene" and role in PTM_INPUT_SLOTS else roles_for(role)[name]
                        raise ValueError(f"{dataset_label(role)}: choose exactly one {label} column.")
                if "comparison" not in selected:
                    raise ValueError(f"{dataset_label(role)}: choose at least one comparison value column.")
            comparisons = []
            seen_labels = set()
            # Rows by comparison family (name without a data-layer word such as prot_/phos_).
            family_rows = {}
            comparison_sources = _PROTEIN_PTM_ROLES if any(role in roles for role in _PROTEIN_PTM_ROLES) else ("metabolite",)
            for role in comparison_sources:
                source = current_sources.get(role)
                if not source:
                    continue
                # Rows from earlier datasets this dataset can fill, each with at most one of its columns.
                open_rows = {family: list(ids) for family, ids in family_rows.items()}
                for index, header in enumerate(source['headers']):
                    if roles[role][index] != 'comparison':
                        continue
                    family = comparison_family(header)
                    if open_rows.get(family):
                        open_rows[family].pop(0)
                        continue
                    label = comparison_label(header)
                    if comparison_identity(header) in seen_labels:
                        continue
                    seen_labels.add(comparison_identity(header))
                    row_id = f'p{index}' if role == 'protein' else f'extra{len(comparisons)}'
                    family_rows.setdefault(family, []).append(row_id)
                    comparisons.append({'id': row_id, 'label': label,
                                        'column': index if role == 'protein' else None, 'source_header': header})
            alignment_generation.set(alignment_generation.get() + 1)
            staged.set({"roles": roles, "comparisons": comparisons, **layout_options()})
            feedback.set({"errors": [], "text": "Alignment built. Review every suggested match. A comparison with no column chosen is treated as not measured."})
        except ValueError as exc:
            staged.set(None)
            feedback.set({"errors": [str(exc)], "text": "Check the column roles above."})

    async def report_validation(stage, detail="", state="running"):
        validation_progress.set({"stage": stage, "detail": detail, "state": state})
        LOGGER.info("Input mapping validation | stage=%s | detail=%s | state=%s", stage, detail, state)
        try:
            message = session.send_custom_message("mk_mapping_progress", {"stage": stage, "detail": detail, "state": state})
            if asyncio.iscoroutine(message):
                await message
        except Exception:
            LOGGER.exception("Could not send input mapping progress to browser")
        await asyncio.sleep(0)

    async def flag_alignment_cells(flagged):
        """Outline the alignment cells behind validation errors; an empty list clears them."""
        with reactive.isolate():
            epoch = alignment_generation.get()
        ids = sorted(f"map_label_{epoch}_{key}" if kind == "label" else f"map_{kind}_{epoch}_{role}_{key}"
                     for role, kind, key in flagged)
        try:
            message = session.send_custom_message("mk_mapping_flag_cells", {"ids": ids})
            if asyncio.iscoroutine(message):
                await message
        except Exception:
            LOGGER.exception("Could not send flagged alignment cells to browser")

    async def validate_mappings(config, current_sources, comparisons, options, ptm_settings, selection):
        flagged = {(None, "label", key) for key in label_problems(comparisons)}
        try:
            return await _validate_mappings(config, current_sources, comparisons, options, ptm_settings, selection, flagged)
        finally:
            await flag_alignment_cells(flagged)

    async def _validate_mappings(config, current_sources, comparisons, options, ptm_settings, selection, flagged):
        stage = "Checking column choices"
        try:
            if len({option['shape'] for option in ptm_settings.values()}) != len(ptm_settings):
                raise ValueError('Choose a different shape for each PTM dataset so they can be distinguished in pathways.')
            prepared = {}
            omissions = []
            errors = []
            for role, source in current_sources.items():
                stage = f"Mapping {dataset_label(role)}"
                await report_validation(stage, source.get("filename", ""))
                assignments, outlines, significance = {}, {}, {}
                for item in comparisons:
                    key = item["id"]
                    if role == "protein":
                        assignments[key] = item["column"]
                    else:
                        selected = selection(role, "fill", key)
                        if selected in (None, "", "__missing__"):
                            assignments[key] = None
                            omissions.append(f"{dataset_label(role)}: {item['label']}")
                        else:
                            assignments[key] = int(selected)
                    if "outline" in config["roles"][role]:
                        selected = selection(role, "outline", key)
                        if selected not in (None, ""):
                            outlines[key] = int(selected)
                    if options["layout"] in {"outline_significance", "static_significance"} and assignments.get(key) is not None:
                        selected = selection(role, "significance", key)
                        if selected not in (None, ""):
                            significance[key] = int(selected)
                significance_source = (options["significance_source"]
                                       if options["layout"] in {"outline_significance", "static_significance"} else None)
                flagged.update((role, kind, key) for kind, key in alignment_problems(
                    role, config["roles"][role], comparisons, assignments, outlines, significance, significance_source))
                try:
                    stage = f"Preparing {dataset_label(role)} values"
                    await report_validation(stage, source.get("filename", ""))
                    payload, positions = canonicalize(
                        source, role, config["roles"][role], comparisons, assignments, outlines,
                        significance=significance,
                        significance_source=significance_source,
                        ptm_only="protein" not in current_sources,
                    )
                    if role in PTM_INPUT_SLOTS:
                        payload.update({key: source[key] for key in ('dataset_id', 'source_revision', 'source_row_ids', 'source_row_numbers')})
                        payload.update(name=ptm_settings[role]['name'], modification_type=ptm_settings[role]['type'],
                                       shape=ptm_settings[role]['shape'].title(), source_label=source['filename'])
                    path = safe_session_path(session, f"mapped_{role}.csv")
                    try:
                        stage = f"Validating {dataset_label(role)} file"
                        await report_validation(stage, source.get("filename", ""))
                        with path.open("w", encoding="utf-8", newline="") as handle:
                            writer = csv.writer(handle)
                            writer.writerow(payload["headers"])
                            writer.writerows(payload["rows"])
                        expected = ["C:" + item["label"] for item in comparisons]
                        if role == "protein":
                            validation = validate_protein_file(str(path))
                        elif role in PTM_INPUT_SLOTS:
                            validation = validate_ptm_file(str(path), expected)
                        else:
                            validation = helpers["validate_metabolite"](str(path), expected)
                    finally:
                        path.unlink(missing_ok=True)
                    if not validation.valid:
                        errors.extend(f"{dataset_label(role)}: {source_error(error, source, positions)}" for error in validation.errors[:50])
                        await report_validation(f"Issues in {dataset_label(role)}", errors[-1], "error")
                    else:
                        prepared[role] = payload
                except ValueError as exc:
                    errors.append(f"{dataset_label(role)}: {exc}")
                    await report_validation(f"Issues in {dataset_label(role)}", str(exc), "error")
            if errors:
                await report_validation("Validation needs changes", f"{len(errors)} issue(s). First: {errors[0]}", "error")
                feedback.set({"errors": errors, "text": "Correct these mappings or source values, then apply again."})
                return None
            result = {"errors": [], "text": f"{len(comparisons)} comparisons ready · " +
                      " + ".join(dataset_label(role) for role in dataset_roles if role in prepared),
                      "omissions": omissions, "comparisons": comparisons}
            return prepared, result
        except (ValueError, OSError) as exc:
            await report_validation("Validation stopped", f"{stage}: {exc}", "error")
            feedback.set({"errors": [str(exc)], "text": "Review the validation details."})
        except Exception as exc:
            LOGGER.exception("Input mapping validation failed unexpectedly at %s", stage)
            await report_validation("Validation stopped unexpectedly", f"{stage}: {type(exc).__name__}: {exc}", "error")
            feedback.set({"errors": [f"Validation stopped at {stage}: {type(exc).__name__}: {exc}"],
                          "text": "Review the validation details."})
        return None

    def publish_mappings(prepared, result):
        comparisons = result["comparisons"]
        for role, payload in prepared.items():
            states[role]["validated"].set(payload)
            states[role]["preview"].set(payload)
            states[role]["validation"].set({"valid": True, "errors": [], "comparisons": ["C:" + item["label"] for item in comparisons],
                                              "status": f"{dataset_label(role)} mapping validated. {len(payload['rows']):,} rows."})
        feedback.set(result)

    @reactive.Effect
    @reactive.event(input.map_apply)
    async def _apply():
        if value("input_mode") == "examples":
            return
        await report_validation("Preparing mappings")
        clear_validated("Validating mapped columns.")
        try:
            config = staged.get()
            options = layout_options()
            if not config or read_roles() != config["roles"] or options["layout"] != config.get("layout") or options["significance_source"] != config.get("significance_source"):
                raise ValueError("Column roles changed. Build the comparison alignment again.")
            if failures.get():
                raise ValueError("Replace or remove files that could not be read.")
            epoch = alignment_generation.get()
            comparisons = [dict(item, label=str(value(f"map_label_{epoch}_{item['id']}") or "").strip()) for item in config["comparisons"]]
            current_sources = sources.get()
            ptm_settings = {role: ptm_options(role) for role in PTM_INPUT_SLOTS if role in current_sources}
            result = await validate_mappings(config, current_sources, comparisons, options, ptm_settings,
                                             lambda role, kind, key: value(f"map_{kind}_{epoch}_{role}_{key}"))
            if result is not None:
                publish_mappings(*result)
                committed.set(signature())
                await report_validation("Validation complete", f"{len(result[0])} dataset(s) ready.", "complete")
        except (ValueError, OSError) as exc:
            await report_validation("Validation stopped", str(exc), "error")
            feedback.set({"errors": [str(exc)], "text": "Review your mappings and try again."})

    @output
    @render.ui
    def map_roles_panel():
        current = sources.get()
        epoch = generation.get()
        if not current:
            return ui.div("Your uploaded columns will appear here. Column names and order can stay as they are.", class_="mk-import-notice")
        tabs = []
        any_missing = False
        for role in dataset_roles:
            if role not in current:
                continue
            source = current[role]
            suggestions = role_drafts.get(role, suggest_roles(source, role))
            required_roles = (*required_identifiers(role, ptm_only="protein" not in current), "comparison")
            missing = any(category not in suggestions for category in required_roles)
            any_missing = any_missing or missing
            tabs.append(ui.nav_panel(ui.TagList(dataset_label(role), required_marker(f"map_required_tab_{epoch}_{role}", missing)),
                ui.div(f"{source['filename']} · Suggestions are based on header names. Review them before continuing.", class_="mk-import-file"),
                category_selectors(source, role, suggestions, epoch, required_roles), preview(source), value=role,
            ))
        return ui.TagList(
            ui.div("*Action Needed", id="mk_import_action_needed", class_="mk-import-action-needed", hidden=not any_missing),
            ui.navset_tab(*tabs), ui.div(
            ui.input_action_button("map_build_alignment", "Build comparison alignment", class_="btn-primary"),
            ui.span("Changed column roles? Rebuild the alignment to use them.", class_="mk-import-small"), class_="mk-import-actions"))

    @output
    @render.ui
    def map_alignment_panel():
        config = staged.get()
        if not config:
            return ui.div("Assign your column roles above, then build the comparison alignment.", class_="mk-import-notice")
        return ui.TagList(
            ui.div("Matching column names are prefilled, including outline and p/q columns. Protein columns define the rows and are locked. Leave a dataset on Not measured in this dataset when it has no column for that comparison; its values stay missing, never zero. Values are never transformed automatically.", class_="mk-import-notice"),
            alignment_table(sources.get(), config, alignment_generation.get()),
            ui.div("Validation has not started.", id="mk_mapping_live_progress", class_="mk-import-notice", role="status", **{"aria-live": "polite"}),
            ui.div(ui.input_action_button("map_apply", "Apply mappings and validate", class_="btn-primary"),
                   ui.span("By applying, you confirm the selected matches.", class_="mk-import-small"), class_="mk-import-actions"),
        )

    @output
    @render.ui
    def map_review_panel():
        current = feedback.get()
        progress = validation_progress.get()
        ready = committed.get() is not None or active_example_settings.get() is not None
        children = [ui.div("Validation stage: " + progress["stage"] + (" — " + progress["detail"] if progress["detail"] else ""),
                           class_="mk-import-error" if progress["state"] == "error" else "mk-import-success" if progress["state"] == "complete" else "mk-import-notice", role="status"),
                    ui.div(current["text"], class_="mk-import-success" if ready else "mk-import-notice", role="status")]
        if current.get("errors"):
            children.append(ui.div(ui.tags.ul(*[ui.tags.li(error) for error in current["errors"]]), class_="mk-import-error", role="alert"))
        if ready:
            children.append(ui.p("Comparison order: " + " → ".join(item["label"] for item in current["comparisons"])))
            if current.get("omissions"):
                children.append(ui.div("Not measured (kept as missing values): " + "; ".join(current["omissions"]), class_="mk-import-notice"))
            for role in dataset_roles:
                payload = states[role]["validated"].get()
                if payload:
                    children.append(ui.tags.details(ui.tags.summary(f"{dataset_label(role)} · preview mapped data"), table(payload["headers"], payload["rows"][:5], "mk-import-preview")))
        return ui.TagList(*children)

    @output
    @render.ui
    def input_data_inputs_panel():
        # This shell has no reactive dependencies: editing mappings never remounts uploads.
        uploads = []
        for role in dataset_roles:
            ptm_slot = role in PTM_INPUT_SLOTS
            slot_number = PTM_INPUT_SLOTS.index(role) + 1 if ptm_slot else None
            default_shape = _DEFAULT_PTM_SHAPES.get(role)
            uploads.append(ui.div(
                ui.h3(dataset_label(role)),
                ui.panel_conditional("input.input_mode === 'user'",
                    ui.tags.button("×", type="button", class_="mk-ptm-slot-remove", title=f"Remove {dataset_label(role)} dataset",
                                   **{"aria-label": f"Remove {dataset_label(role)} dataset", "data-ptm-slot": role}))
                if ptm_slot and slot_number > 1 else None,
                ui.panel_conditional("input.input_mode === 'user'",
                    ui.input_file(f"input_{role}_upload", "Choose a table", accept=settings["accept"], multiple=False)),
                ui.panel_conditional("input.input_mode === 'user'",
                    ui.input_select(f'input_{role}_type', "Modification type", choices=PTM_TYPES, selected="phosphorylation"),
                    ui.input_select(f'input_{role}_shape', 'Modification Shape', choices={shape.lower(): shape for shape in SUPPORTED_PTM_SHAPES}, selected=default_shape)) if ptm_slot else None,
                ui.output_ui(f"map_file_{role}"),
                ui.panel_conditional("input.input_mode === 'user'", ui.div(ui.input_action_button(f"map_remove_{role}", "Remove", class_="btn btn-outline-secondary btn-sm"),
                       ui.download_button(f"download_sample_{'ptm' if ptm_slot else role}_dataset", "Sample file", class_="btn btn-link btn-sm") if role not in {'ptm2', 'ptm3'} else None,
                       class_="mk-import-actions")),
                class_="mk-import-upload" + (" mk-ptm-upload" if ptm_slot else ""),
                **({"data-ptm-slot": role, "hidden": True} if role in PTM_INPUT_SLOTS[1:] else {}),
            ))
        return ui.div(
            ui.tags.style(STYLES),
            ui.tags.script(ALIGNMENT_SCRIPT),
            ui.tags.script("""
                document.addEventListener('click', function(event) {
                    if (!event.target.closest || !event.target.closest('#map_apply')) return;
                    const status = document.getElementById('mk_mapping_live_progress');
                    if (status) {
                        status.textContent = 'Validation request sent. Waiting for the server…';
                        status.className = 'mk-import-notice';
                    }
                });
                Shiny.addCustomMessageHandler('mk_mapping_progress', function(message) {
                    const status = document.getElementById('mk_mapping_live_progress');
                    if (!status || !message) return;
                    status.textContent = 'Validation stage: ' + (message.stage || 'Working') +
                        (message.detail ? ' — ' + message.detail : '');
                    status.className = message.state === 'error' ? 'mk-import-error' :
                        message.state === 'complete' ? 'mk-import-success' : 'mk-import-notice';
                });
                document.addEventListener('click', function(event) {
                    const button = event.target.closest && event.target.closest('.mk-import-number[data-mk-collapse="true"]');
                    if (!button) return;
                    const card = button.closest('.mk-import-section');
                    const title = card && card.querySelector('.mk-import-section-heading h2');
                    if (!card || !title) return;
                    const expanded = button.getAttribute('aria-expanded') !== 'false';
                    card.classList.toggle('is-collapsed', expanded);
                    button.setAttribute('aria-expanded', String(!expanded));
                    button.setAttribute('aria-label', (expanded ? 'Expand ' : 'Collapse ') + title.textContent.trim());
                });
                Shiny.addCustomMessageHandler('mk_mapping_clear_file', function(message) {
                    const element = document.getElementById(message.id);
                    if (!element) return;
                    element.value = '';
                    const container = element.closest('.shiny-input-container');
                    if (container) {
                        const display = container.querySelector('input[type=text]');
                        if (display) display.value = '';
                        const progress = container.querySelector('.progress');
                        if (progress) progress.style.display = 'none';
                    }
                    Shiny.setInputValue(message.id, null, {priority: 'event'});
                });
                Shiny.addCustomMessageHandler('mk_mapping_restore_species', function(message) {
                    if (message && typeof message.value === 'string') {
                        const element = document.getElementById('input_species');
                        if (element) {
                            if (element.selectize) {
                                element.selectize.setValue(message.value);
                            } else {
                                element.value = message.value;
                                element.dispatchEvent(new Event('change', {bubbles: true}));
                            }
                        }
                        Shiny.setInputValue('input_species', message.value, {priority: 'event'});
                    }
                });
                Shiny.addCustomMessageHandler('mk_mapping_restore_ptm_type', function(message) {
                    const select = document.getElementById('input_ptm_type');
                    if (select && message && typeof message.value === 'string') {
                        if (select.selectize) select.selectize.setValue(message.value);
                        else {select.value = message.value; select.dispatchEvent(new Event('change', {bubbles: true}));}
                    }
                });
                Shiny.addCustomMessageHandler('mk_mapping_restore_ptm_options', function(message) {
                    if (!message || !['ptm','ptm2','ptm3'].includes(message.role)) return;
                    for (const key of ['type','shape']) {
                        const element = document.getElementById('input_' + message.role + '_' + key);
                        if (!element) continue;
                        if (element.selectize) element.selectize.setValue(message[key]);
                        else {element.value = message[key]; element.dispatchEvent(new Event('change', {bubbles:true}));}
                    }
                });
                Shiny.addCustomMessageHandler('mk_mapping_show_ptm_slot', function(message) {
                    if (!message || !['ptm2','ptm3'].includes(message.role)) return;
                    const card = document.querySelector('.mk-ptm-upload[data-ptm-slot="' + message.role + '"]');
                    if (!card) return;
                    card.hidden = false;
                    card.scrollIntoView({behavior: 'smooth', block: 'nearest', inline: 'start'});
                    const add = document.getElementById('input_add_ptm_dataset');
                    if (add) add.disabled = !!message.at_max;
                });
                Shiny.addCustomMessageHandler('mk_mapping_set_ptm_add_enabled', function(message) {
                    const add = document.getElementById('input_add_ptm_dataset');
                    if (add && message) add.disabled = !message.enabled;
                });
                Shiny.addCustomMessageHandler('mk_mapping_set_ptm_slots', function(message) {
                    for (const card of document.querySelectorAll('.mk-ptm-upload[data-ptm-slot]')) {
                        card.hidden = !message.visible.includes(card.dataset.ptmSlot);
                    }
                    const add = document.getElementById('input_add_ptm_dataset');
                    if (add) add.disabled = message.visible.length === 3;
                });
                Shiny.addCustomMessageHandler('mk_mapping_restore_layout', function(message) {
                    if (!message) return;
                    if (message.layout) {
                        window.mkSelectInputLayout(message.layout);
                    }
                    for (const [name, selected] of [['input_significance_source', message.significance_source]]) {
                        const radio = document.querySelector('#' + name + ' input[value="' + selected + '"]');
                        if (radio) radio.click();
                    }
                    const threshold = document.getElementById('input_significance_threshold');
                    if (threshold) { threshold.value = message.threshold; threshold.dispatchEvent(new Event('change', {bubbles:true})); }
                    const foldEnabled = document.getElementById('input_significance_fold_cutoff_enabled');
                    if (foldEnabled) { foldEnabled.checked = !!message.fold_cutoff_enabled; foldEnabled.dispatchEvent(new Event('change', {bubbles:true})); }
                    const foldCutoff = document.getElementById('input_significance_fold_cutoff');
                    if (foldCutoff) { foldCutoff.value = message.fold_cutoff ?? 1; foldCutoff.dispatchEvent(new Event('change', {bubbles:true})); }
                    const multi = document.getElementById('input_multi_comparison');
                    if (multi && 'multi_comparison' in message) { multi.checked = !!message.multi_comparison; multi.dispatchEvent(new Event('change', {bubbles:true})); }
                });
                document.addEventListener('change', function(event) {
                    if (!['input_multi_comparison', 'settings_temporal_mode'].includes(event.target.id)) return;
                    const otherId = event.target.id === 'input_multi_comparison' ? 'settings_temporal_mode' : 'input_multi_comparison';
                    const other = document.getElementById(otherId);
                    if (other && other.checked !== event.target.checked) {
                        other.checked = event.target.checked;
                        other.dispatchEvent(new Event('change', {bubbles:true}));
                    }
                });
                document.addEventListener('click', function(event) {
                    const remove = event.target.closest && event.target.closest('.mk-ptm-slot-remove');
                    if (!remove) return;
                    const role = remove.dataset.ptmSlot;
                    const card = document.querySelector('.mk-ptm-upload[data-ptm-slot="' + role + '"]');
                    if (!card) return;
                    const removeButton = document.getElementById('map_remove_' + role);
                    if (removeButton) removeButton.click();
                    card.hidden = true;
                    Shiny.setInputValue('input_hide_ptm_slot', {role: role, nonce: Date.now()}, {priority: 'event'});
                });
            """),
            ui.div(
                ui.div(ui.div("Map-Kinase / Data setup", class_="mk-eyebrow"), ui.h1("Set up your data"),
                       ui.p("Upload your tables, choose what each column means, and connect matching comparisons.")),
                ui.div(ui.panel_conditional("input.input_mode === 'user'",
                           ui.input_select("input_species", "Species", choices=settings["species"], selected=settings["default_species"])),
                       ui.div(
                           ui.input_radio_buttons("input_mode", "Data source", choices={"user": "Your files", "examples": "Example datasets"}, selected="user", inline=True),
                           class_="mk-data-source-row",
                       ), class_="mk-import-setup"),
                class_="mk-import-hero",
            ),
            ui.div(settings["data_warning"], class_="mk-import-small"),
            section(1, "Data files", "Choose an example dataset or upload protein, PTM, or metabolite data as CSV, TSV, or tab-delimited TXT files.",
                    ui.div(
                        ui.panel_conditional("input.input_mode === 'examples'",
                            ui.div(
                                ui.input_select("input_example", "Example dataset",
                                    choices=_INPUT_EXAMPLE_CHOICES, selected=""),
                                ui.popover(
                                    ui.tags.button("i", type="button", class_="mk-example-citation-button",
                                                   aria_label="Example dataset citation"),
                                    ui.output_ui("input_example_citation"),
                                    title="Dataset source", placement="bottom",
                                ),
                                class_="mk-example-picker",
                            ),
                            ui.output_text("input_example_status")),
                        ui.div(*uploads, class_="mk-import-upload-grid"),
                        ui.div(
                            ui.panel_conditional("input.input_mode === 'user'",
                                ui.input_action_button("input_add_ptm_dataset", "Add PTM dataset", class_="btn btn-outline-primary")),
                            ui.div(
                                ui.input_action_button("input_clear", "Clear All Input", class_="btn btn-outline-secondary"),
                                ui.panel_conditional("input.input_mode === 'user'",
                                    ui.input_file("input_mapping_settings_upload", "Restore settings file", accept=[".json"], multiple=False)),
                                class_="mk-import-file-controls"),
                            class_="mk-import-upload-actions"),
                        class_="mk-import-uploads")),
            ui.panel_conditional("input.input_mode === 'user'",
                section(2, "Select layout", "Choose how fold changes and statistical significance appear in pathways.", layout_selector_card()),
                section(3, "Assign columns", "Choose the source columns for the selected layout. Tooltip columns are always optional.", ui.output_ui("map_roles_panel")),
                section(4, "Align comparisons", "Connect measurements across datasets. Protein and PTM columns define the comparison list when present. In a metabolite-only run, the metabolite columns define the list.", ui.output_ui("map_alignment_panel"))),
            section(5, "Review and run", "Review the prepared data and any missing measurements before running the analysis.", ui.output_ui("map_review_panel")),
            ui.output_ui("input_species_filter_warning"),
            ui.div(ui.output_text("input_protein_kegg_warning"), class_="mk-import-small"),
            ui.div(ui.div(ui.strong("Ready when your mappings are"), ui.div(ui.output_text("input_nav_lock_status"), class_="input-run-status")),
                   ui.input_action_button("input_run_pipeline", "Run analysis", class_="btn-primary input-run-btn"),
                   ui.output_ui("input_run_button_state"), class_="mk-import-footer"),
            section(6, "Save input settings",
                    "Download your selected species, PTM modification type, column choices, and comparison alignment as a small JSON file. It does not include your data or file locations.",
                    ui.div(
                        ui.download_button("download_input_mapping_settings", "Download input settings", class_="btn-outline-primary"),
                        ui.output_text("input_mapping_settings_status"),
                        class_="mk-import-actions",
                    )),
            ui.div(ui.output_text("input_analysis_runtime"), class_="mk-analysis-runtime"),
            class_="mk-import",
        )

    @render.text
    def input_example_status():
        return example_feedback.get()

    @render.ui
    def input_example_citation():
        key = value("input_example")
        if not isinstance(key, str) or key not in INPUT_EXAMPLES:
            return ui.p("Choose an example to see its citation.")
        study = "awasthi" if key in ("awasthi_multitissue", "awasthi_kidney") else key
        return example_citation(study)

    def replace_sources(new_sources):
        sources.set(new_sources)
        failures.set({})
        visible = [role for role in PTM_INPUT_SLOTS if role == PTM_INPUT_SLOTS[0] or role in new_sources]
        visible_ptm_slots.set(set(visible))
        helpers["send"]("mk_mapping_set_ptm_slots", {"visible": visible})
        for role in dataset_roles:
            source = new_sources.get(role, {})
            states[role]["size"].set(source.get("size", 0))
            states[role]["path"].set(source.get("filename"))
            helpers["send"]("mk_mapping_clear_file", {"id": f"input_{role}_upload"})
        helpers["send"]("mk_mapping_clear_file", {"id": "input_mapping_settings_upload"})
        validation_progress.set({"stage": "Waiting to validate", "detail": "", "state": "idle"})

    def reset_input(*, clear_example_choice=True):
        replace_sources({})
        active_example_settings.set(None)
        role_drafts.clear()
        staged.set(None)
        generation.set(generation.get() + 1)
        alignment_generation.set(alignment_generation.get() + 1)
        settings_feedback.set(_SETTINGS_INITIAL_STATUS)
        example_feedback.set("")
        if clear_example_choice:
            ui.update_select("input_example", selected="", session=session)
        helpers["send"]("mk_mapping_restore_species", {"value": settings["default_species"]})
        for role, shape in _DEFAULT_PTM_SHAPES.items():
            helpers["send"]("mk_mapping_restore_ptm_options", {"role": role, "type": "phosphorylation", "shape": shape})
        # Multi-Comparison stays as the user set it (it is also a Global Settings display choice).
        helpers["send"]("mk_mapping_restore_layout",
                        {key: item for key, item in _DEFAULT_LAYOUT_OPTIONS.items() if key != "multi_comparison"})
        message = "Upload tables or load an example to begin."
        clear_validated(message)
        feedback.set({"errors": [], "text": message})

    @reactive.Effect(priority=1)
    @reactive.event(input.input_mode, ignore_init=True)
    def _reset_mode_mapping():
        mode = value("input_mode")
        if mode in ("user", "examples") and mode != active_source_mode.get():
            active_source_mode.set(mode)
            reset_input(clear_example_choice=mode == "user")

    @reactive.Effect
    @reactive.event(input.input_clear)
    def _clear_input():
        active_source_mode.set("user")
        ui.update_radio_buttons("input_mode", selected="user", session=session)
        reset_input()

    def example_settings():
        with reactive.isolate():
            return active_example_settings.get() if value("input_mode") == "examples" else None

    return {"is_current": mapping_is_current, "download": download_settings_file, "example_settings": example_settings}
