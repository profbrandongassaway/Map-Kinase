"""Presentation helpers for the Input workspace (no reactive state)."""
from shiny import ui

from MapKinase_WebApp.mk_input_mapping import comparison_family, comparison_label, dataset_kind, dataset_label, roles_for, suggest_matches

# A comparison left on this default option has no column in that dataset; its values stay missing.
NOT_MEASURED = "Not measured in this dataset"


STYLES = """
.input-bg { background: #f1f5fa !important; padding: 28px 24px 48px !important; }
.input-wrapper { display: block !important; padding: 0 !important; min-height: auto !important; }
.mk-import { max-width: 1320px; margin: 0 auto; color: #142d48; }
.mk-import h1 { font-size: 32px; font-weight: 800; letter-spacing: -.025em; margin: 4px 0 8px; }
.mk-import h2 { font-size: 19px; font-weight: 750; margin: 0; }
.mk-import p { color: #53677d; line-height: 1.6; }
.mk-import .mk-eyebrow { color: #176e93; font-size: 11px; font-weight: 800; letter-spacing: .13em; text-transform: uppercase; }
.mk-import-hero { display: flex; align-items: center; justify-content: space-between; gap: 24px; margin-bottom: 24px; }
.mk-import-setup { display: flex; align-items: flex-start; gap: 22px; padding: 16px 20px; background: white; border: 1px solid #dce5ee; border-radius: 14px; }
.mk-import-setup { position: relative; }
.mk-import-setup .form-group { margin-bottom: 0; }
.mk-data-source-row { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 9px; }
.mk-example-picker { display: flex; align-items: flex-end; gap: 8px; }
.mk-example-picker .shiny-input-container { min-width: 0; margin-bottom: 0; }
.mk-example-citation-button { display: grid; place-items: center; width: 24px; height: 24px; margin-bottom: 7px; padding: 0; border: 1px solid #a5bad2; border-radius: 50%; background: #eff6ff; color: #1757a0; font-weight: 800; cursor: pointer; }
.mk-example-citation-button:hover, .mk-example-citation-button:focus-visible { background: #d8e8fb; }
#input_example_citation p { margin: 0; }
.mk-import-section { background: white; border: 1px solid #dce5ee; border-radius: 18px; padding: 24px; margin: 18px 0; box-shadow: 0 5px 20px #17355705; scroll-margin-top: 24px; }
.mk-import-section-heading { display: flex; align-items: center; gap: 12px; margin-bottom: 8px; }
.mk-import-number { display: inline-flex; justify-content: center; align-items: center; background: #e8f1fd; color: #1757a0; width: 30px; height: 30px; padding: 0; border: 0; border-radius: 10px; font: inherit; font-weight: 800; cursor: pointer; }
.mk-import-number:hover, .mk-import-number:focus-visible { background: #d8e8fb; outline: 2px solid #1757a055; outline-offset: 2px; }
.mk-import-section-heading h2 { margin: 0; }
.mk-import-section-body { display: block; }
.mk-import-section.is-collapsed { padding-top: 16px; padding-bottom: 16px; }
.mk-import-section.is-collapsed .mk-import-section-heading { margin-bottom: 0; }
.mk-import-section.is-collapsed > p, .mk-import-section.is-collapsed > .mk-import-section-body { display: none; }
.mk-import-upload-grid { display: flex; gap: 16px; overflow-x: auto; padding: 2px 2px 12px; scroll-snap-type: x proximity; }
.mk-import-upload { border: 1px dashed #a5bad2; border-radius: 14px; background: #f8fbff; padding: 20px; min-width: 0; }
.mk-import-upload { flex: 0 0 300px; width: 300px; scroll-snap-align: start; }
.mk-import-upload[hidden] { display: none !important; }
.mk-import-upload { position: relative; }
.mk-ptm-slot-remove { position: absolute; top: 10px; right: 10px; display: inline-flex; align-items: center; justify-content: center; width: 28px; height: 28px; padding: 0; border: 0; border-radius: 50%; background: #fff0f0; color: #c62828; font-size: 22px; font-weight: 700; line-height: 1; cursor: pointer; }
.mk-ptm-slot-remove:hover, .mk-ptm-slot-remove:focus-visible { background: #ffdada; color: #9e1f1f; outline: 2px solid #c6282840; }
.mk-import-upload-actions { display: flex; align-items: flex-end; justify-content: space-between; gap: 20px; flex-wrap: wrap; }
.mk-import-file-controls { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 12px; margin-left: auto; max-width: 100%; }
.mk-import-file-controls > div { max-width: 100%; }
.mk-import-file-controls .shiny-input-container { width: 280px; max-width: 100%; margin: 0; }
.mk-import-upload h3 { font-size: 16px; font-weight: 750; }
.mk-import-file { font-size: 12px; color: #49627d; margin: 10px 0; overflow-wrap: anywhere; }
.mk-import-small { font-size: 12px; color: #667b90; }
.mk-analysis-runtime { margin-top: 6px; text-align: right; color: #9aa7b4; font-size: 9px; line-height: 1.2; }
.mk-import-table-wrap { overflow-x: auto; margin: 16px 0; border: 1px solid #e0e7ef; border-radius: 12px; }
.mk-import-table { border-collapse: collapse; width: 100%; font-size: 13px; }
.mk-import-table th { background: #f5f8fc; color: #53677d; font-size: 11px; text-transform: uppercase; letter-spacing: .04em; padding: 12px 14px; text-align: left; }
.mk-import-table td { padding: 12px 14px; border-top: 1px solid #e7edf3; vertical-align: top; min-width: 160px; max-width: 360px; overflow-wrap: anywhere; }
.mk-import-table td:first-child { min-width: 200px; }
.mk-import-table .form-group, .mk-import-table .shiny-input-container { margin-bottom: 0; width: 100% !important; }
.mk-import-table select { min-width: 160px; }
.mk-align-cell { display: grid; gap: 10px; }
.mk-align-cell .control-label { font-size: 12px; margin-bottom: 4px; }
.mk-align-locked:disabled { background-color: #eef3f8; color: #142d48; opacity: 1; cursor: not-allowed; background-image: none; }
.mk-align-cell select:has(option[value=""]:checked), .mk-align-locked.is-missing { color: #8193a6; font-style: italic; }
.mk-align-table .mk-align-invalid select, .mk-align-table .mk-align-invalid input { border-color: #c62828; box-shadow: 0 0 0 3px #c6282826; }
.mk-align-table .mk-align-invalid .control-label { color: #c62828; }
.mk-import-category-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 260px), 1fr)); gap: 16px; margin: 16px 0; }
.mk-import-category { padding: 18px; border: 1px solid #e0e7ef; border-radius: 12px; background: #f8fbff; min-width: 0; }
.mk-import-category .shiny-input-container { width: 100% !important; margin-bottom: 8px; }
.mk-import-category .selectize-input { min-height: 38px; }
.mk-import-category .selectize-input .item { overflow-wrap: anywhere; max-width: 100%; }
.mk-import-category .selectize-dropdown-content .option { overflow-wrap: anywhere; }
.mk-import-required-marker { color: #c62828; font-weight: 800; margin-left: 5px; }
.mk-import-required-marker[hidden] { display: none; }
.mk-import-action-needed { color: #c62828; font-size: 12px; font-style: italic; font-weight: 650; text-align: right; margin: 0 2px 4px 0; }
.mk-import-action-needed[hidden] { display: none; }
.mk-import-category-multi .selectize-dropdown-content { overflow-anchor: none; }
.mk-import-category-multi .selectize-input { height: 38px; min-height: 38px; }
.mk-import-category-multi .selectize-input > .item { display: none; }
.mk-import-category-multi .selectize-input > input { width: 100% !important; }
.mk-import-selected-columns { display: grid; gap: 4px; margin: 8px 0 0; padding: 0; list-style: none; max-height: 180px; overflow-y: auto; }
.mk-import-selected-columns:empty { display: none; }
.mk-import-selected-column { display: flex; align-items: center; gap: 8px; height: 32px; padding: 3px 6px 3px 10px; background: #e8f0fa; border-radius: 6px; }
.mk-import-selected-column span { flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; font-size: 12px; }
.mk-import-selected-column button { flex: 0 0 24px; width: 24px; height: 24px; padding: 0; border: 0; border-radius: 4px; background: transparent; color: #315779; font-size: 18px; line-height: 1; }
.mk-import-selected-column button:hover, .mk-import-selected-column button:focus-visible { background: #cedff2; }
.mk-import-preview td { white-space: nowrap; min-width: 100px; max-width: 260px; overflow: hidden; text-overflow: ellipsis; }
.mk-import-notice { background: #eff6ff; color: #315779; padding: 12px 16px; border-radius: 10px; font-size: 13px; margin: 12px 0; }
.mk-import-error { background: #fff2f0; border: 1px solid #f1c5bf; color: #952f24; padding: 12px 16px; border-radius: 10px; margin: 12px 0; }
.mk-import-error ul { margin-bottom: 0; }
.mk-import-success { background: #edf9f3; color: #176746; padding: 14px 16px; border-radius: 10px; margin-bottom: 16px; }
.mk-import-actions { display: flex; align-items: center; gap: 14px; flex-wrap: wrap; margin-top: 18px; }
.mk-import .btn-primary { background: #185ca8; border-color: #185ca8; border-radius: 9px; padding: 10px 18px; font-weight: 650; }
.mk-import-footer { display: flex; gap: 20px; align-items: center; justify-content: space-between; position: sticky; bottom: 12px; z-index: 10; border: 1px solid #d4dfeb; border-radius: 14px; padding: 16px 20px; background: #fffffffa; box-shadow: 0 8px 28px #17355712; }
.mk-import-footer .input-run-status { color: #53677d; font-size: 12px; }
.mk-import-footer .input-run-btn { width: auto !important; flex: 0 0 auto; min-width: 160px; margin: 0; }
@media (max-width: 900px) { .mk-import-hero { align-items: flex-start; flex-direction: column; } .mk-import-section { padding: 18px; } }
@media (max-width: 500px) { .input-bg { padding: 16px 10px !important; } .mk-import-setup { flex-direction: column; width: 100%; } .mk-import-footer { flex-direction: column; align-items: stretch; } }
"""


REQUIRED_SELECT_INITIALIZE = """function() {
    const select = this;
    function updateRequired() {
        const group = select.$input.closest('.mk-import-dataset-categories')[0];
        if (!group) return;
        let missingAny = false;
        group.querySelectorAll('.mk-import-category-required select').forEach(function(input) {
            const values = input.selectize ? input.selectize.items : Array.from(input.selectedOptions, option => option.value);
            const missing = !values.some(value => value !== '');
            const marker = document.getElementById(input.id + '_required');
            if (marker) marker.hidden = !missing;
            if (input.selectize) {
                input.selectize.$control_input.attr('aria-required', 'true');
                input.selectize.$control_input.attr('aria-invalid', String(missing));
            }
            missingAny = missingAny || missing;
        });
        const tabMarker = document.getElementById(group.dataset.requiredTabId);
        if (tabMarker) tabMarker.hidden = !missingAny;
        const actionNeeded = document.getElementById('mk_import_action_needed');
        if (actionNeeded) {
            actionNeeded.hidden = !document.querySelector('#map_roles_panel .mk-import-required-marker[id^="map_required_tab_"]:not([hidden])');
        }
    }
    select.on('change', updateRequired);
    updateRequired();
}"""


MULTI_SELECT_INITIALIZE = """function() {
    const select = this;
    // Selectize repeatedly focuses this input while adding items. Keep those
    // programmatic focus calls from scrolling the page between mouse clicks.
    const searchInput = select.$control_input[0];
    const nativeFocus = searchInput.focus;
    searchInput.focus = function(options) {
        nativeFocus.call(searchInput, Object.assign({}, options, {preventScroll: true}));
    };
    const originalSelectOption = select.onOptionSelect;
    select.onOptionSelect = function(event) {
        const scrollTop = select.$dropdown_content.scrollTop();
        const content = select.$dropdown_content[0];
        const scrollHeight = content.scrollHeight;
        const paddingBottom = parseFloat(getComputedStyle(content).paddingBottom) || 0;
        const query = select.$control_input.val();
        const option = event.currentTarget;
        const nextValue = option && option.nextElementSibling && option.nextElementSibling.getAttribute('data-value');
        originalSelectOption.apply(select, arguments);
        // Remove the chosen option without scrolling the options above it.
        select.setTextboxValue(query);
        select.lastQuery = null;
        select.refreshOptions(false);
        if (nextValue != null) select.setActiveOption(select.getOption(nextValue), false);
        // Keep enough trailing space to prevent scroll clamping near the bottom.
        // Release it when the dropdown closes or a new search begins.
        const lostHeight = Math.max(0, scrollHeight - content.scrollHeight);
        if (lostHeight) content.style.paddingBottom = (paddingBottom + lostHeight) + 'px';
        select.$dropdown_content.stop(true).scrollTop(scrollTop);
    };
    select.on('dropdown_close', function() { select.$dropdown_content[0].style.paddingBottom = ''; });
    select.on('type', function() { select.$dropdown_content[0].style.paddingBottom = ''; });
    const list = document.createElement('ul');
    list.className = 'mk-import-selected-columns';
    list.setAttribute('aria-label', 'Selected columns');
    select.$wrapper[0].insertAdjacentElement('afterend', list);
    function renderSelected() {
        const scrollTop = list.scrollTop;
        list.replaceChildren();
        select.items.forEach(function(value) {
            const option = select.options[value];
            const label = String(option[select.settings.labelField]);
            const row = document.createElement('li');
            row.className = 'mk-import-selected-column';
            const text = document.createElement('span');
            text.textContent = label;
            text.title = label;
            const remove = document.createElement('button');
            remove.type = 'button';
            remove.textContent = '\u00d7';
            remove.setAttribute('aria-label', 'Remove ' + label);
            remove.addEventListener('click', function(event) {
                event.preventDefault();
                event.stopPropagation();
                const index = select.items.indexOf(value);
                select.removeItem(value);
                const buttons = list.querySelectorAll('button');
                if (buttons.length) buttons[Math.min(index, buttons.length - 1)].focus({preventScroll: true});
            });
            row.append(text, remove);
            list.append(row);
        });
        list.scrollTop = scrollTop;
        select.$control_input.attr('placeholder', select.settings.placeholder);
    }
    select.on('change', renderSelected);
    renderSelected();
    (""" + REQUIRED_SELECT_INITIALIZE + """).call(select);
}"""


def required_marker(marker_id, missing):
    return ui.span("*", id=marker_id, class_="mk-import-required-marker", hidden=not missing,
                   role="img", **{"aria-label": "Column selection required", "title": "Column selection required"})


def section(number, title, description, *children):
    return ui.div(
        {"class": "mk-import-section", "id": f"mk-import-step-{number}"},
        ui.div({"class": "mk-import-section-heading"},
               ui.tags.button(str(number), type="button", class_="mk-import-number", **{
                   "aria-expanded": "true", "aria-label": f"Collapse {title}", "data-mk-collapse": "true"
               }), ui.h2(title)),
        ui.p(description), ui.div(*children, class_="mk-import-section-body"),
    )


def table(headers, rows, extra_class=""):
    return ui.div({"class": "mk-import-table-wrap"}, ui.tags.table(
        {"class": f"mk-import-table {extra_class}"},
        ui.tags.thead(ui.tags.tr(*[ui.tags.th(header, scope="col") for header in headers])),
        ui.tags.tbody(*[ui.tags.tr(*[ui.tags.td(cell) for cell in row]) for row in rows]),
    ))


def preview(source):
    return ui.tags.details(ui.tags.summary("Preview original data · first 10 rows"),
                           table(source["headers"], source["rows"][:10], "mk-import-preview"))


def category_selectors(source, dataset_role, suggestions, generation, required_roles):
    labels = {
        "uniprot": "UniProt ID", "gene": "Gene Symbol", "site": "Site Position", "hmdb": "HMDB ID",
        "comparison": "Comparison Columns", "outline": "Outline Columns", "tooltip": "Tooltip Columns",
        "pvalue": "p/q Value Columns", "significance": "Significance (+) Columns",
    }
    help_text = {
        "uniprot": "Choose the UniProt accession column, wherever it appears in the file.",
        "gene": "Choose the protein's gene symbol or display label.",
        "site": "Choose the modified residue position, such as 185 or 185;187.",
        "hmdb": "Choose the HMDB accession column for metabolites.",
        "comparison": "Numeric fold-change values; choose one source column per measured comparison.",
        "outline": "A second numeric value for each comparison. Used only in Two-Dimensions.",
        "pvalue": "A p- or q-value from 0 to 1 for each comparison. Values at or below the threshold are significant.",
        "significance": "Use + for significant and leave the cell blank for not significant, for each comparison.",
        "tooltip": "Optional notes shown when an object is hovered. Available with every layout.",
    }
    if dataset_kind(dataset_role) == "ptm":
        labels["gene"] = "Gene Name"
        help_text["gene"] = "Required when no protein table is uploaded. Used to label the protein by UniProt ID."
    cards = []
    choices = {str(index): header or "(empty header)" for index, header in enumerate(source["headers"])}
    for role in roles_for(dataset_role):
        if role == "ignore":
            continue
        multiple = role in {"comparison", "outline", "tooltip", "pvalue", "significance"}
        selected = [str(index) for index, suggestion in enumerate(suggestions) if suggestion == role]
        required = role in required_roles
        input_id = f"map_category_{generation}_{dataset_role}_{role}"
        card = ui.div(
            ui.input_selectize(
                input_id,
                ui.TagList(labels[role] + (" · Required" if required else " · Optional"),
                           required_marker(input_id + "_required", not selected) if required else None),
                choices=choices if multiple else {"": "Choose a column…", **choices},
                selected=selected if multiple else (selected[0] if selected else ""),
                multiple=multiple, width="100%",
                remove_button=False if multiple else None,
                options={"placeholder": "Select columns…", "closeAfterSelect": False, "hideSelected": True,
                         "onInitialize": ui.js_eval(MULTI_SELECT_INITIALIZE)} if multiple else
                        {"onInitialize": ui.js_eval(REQUIRED_SELECT_INITIALIZE)},
            ),
            ui.div("Select one or more columns." if multiple else "Select one column.", class_="mk-import-small"),
            ui.div(help_text[role], class_="mk-import-small"),
            class_="mk-import-category" + (" mk-import-category-multi" if multiple else "") + (" mk-import-category-required" if required else ""),
            title=help_text[role], tabindex="0",
        )
        condition = {
            "outline": "input.input_layout === 'two_dimensions'",
            "pvalue": "['outline_significance','static_significance'].includes(input.input_layout) && input.input_significance_source === 'p_q'",
            "significance": "['outline_significance','static_significance'].includes(input.input_layout) && input.input_significance_source === 'plus'",
        }.get(role)
        cards.append(ui.panel_conditional(condition, card) if condition else card)
    return ui.div(
        ui.div(*cards, class_="mk-import-category-grid"),
        ui.div("Columns you leave unselected are ignored. Assign each selected column to one category.", class_="mk-import-small"),
        class_="mk-import-dataset-categories",
        **{"data-required-tab-id": f"map_required_tab_{generation}_{dataset_role}"},
    )


def alignment_table(sources, staged, generation):
    comparisons = staged["comparisons"]
    targets = {item["id"]: item["source_header"] for item in comparisons}
    imported_alignments = staged.get("alignments", {})
    layout = staged.get("layout", "basic")
    significance_kind = ({"p_q": "pvalue", "plus": "significance"}.get(staged.get("significance_source"))
                         if layout in {"outline_significance", "static_significance"} else None)
    matches = {}
    for dataset_role, source in sources.items():
        roles = staged["roles"][dataset_role]
        for kind in ("comparison", "outline", *([significance_kind] if significance_kind else [])):
            matches[dataset_role, kind] = suggest_matches(targets, {
                str(i): header for i, header in enumerate(source["headers"]) if roles[i] == kind
            })
        if dataset_role == "protein":
            continue
        # A column named for its data layer (phos_log2(d12-d0)) fills the first row of
        # the same comparison (prot_log2(d12-d0)), as the alignment build matched them.
        suggestions = matches[dataset_role, "comparison"]
        taken = {item["selected"] for item in suggestions.values() if item["selected"] is not None}
        open_rows = {}
        for item in comparisons:
            if suggestions[item["id"]]["selected"] is None:
                open_rows.setdefault(comparison_family(item["source_header"]), []).append(item["id"])
        for i, header in enumerate(source["headers"]):
            ids = open_rows.get(comparison_family(header))
            if roles[i] == "comparison" and str(i) not in taken and ids:
                suggestions[ids.pop(0)]["selected"] = str(i)
    rows = []
    for item in comparisons:
        key = item["id"]
        cells = [ui.input_text(f"map_label_{generation}_{key}", "Display name", value=item["label"], width="100%")]
        for dataset_role in ("protein", "ptm", "ptm2", "ptm3", "metabolite"):
            if dataset_role not in sources:
                continue
            source = sources[dataset_role]
            roles = staged["roles"][dataset_role]
            if dataset_role == "protein":
                # Protein columns define the rows, so they are shown in a locked box that lines up with the selects.
                measured = item.get("column") is not None
                shown = (item["source_header"] or "(empty header)") if measured else NOT_MEASURED
                fill = ui.div(
                    ui.tags.label("Comparison value", class_="control-label"),
                    ui.tags.select(ui.tags.option(shown, selected=True), disabled=True,
                                   class_="form-select mk-align-locked" + ("" if measured else " is-missing"),
                                   title=(f"Column {item['column'] + 1} of the protein file. Protein columns define the comparison rows."
                                          if measured else "The protein file has no column for this comparison."),
                                   **{"aria-label": f"Protein comparison value: {shown}"}),
                    class_="form-group shiny-input-container",
                )
            else:
                suggestion = matches[dataset_role, "comparison"][key]
                choices = {"": NOT_MEASURED}
                choices.update({str(i): header or "(empty header)" for i, header in enumerate(source["headers"]) if roles[i] == "comparison"})
                imported_role = imported_alignments.get(dataset_role, {})
                selected_fill = (imported_role.get("fill", {})[key]
                                 if key in imported_role.get("fill", {}) else (suggestion["selected"] or ""))
                if selected_fill not in choices:
                    selected_fill = ""
                fill = ui.TagList(
                    ui.input_select(f"map_fill_{generation}_{dataset_role}_{key}", "Comparison value", choices=choices,
                                    selected=selected_fill, width="100%"),
                )
            if layout == "two_dimensions" and "outline" in roles:
                outline_choices = {"": "No outline"}
                outline_choices.update({str(i): header or "(empty header)" for i, header in enumerate(source["headers"]) if roles[i] == "outline"})
                imported_role = imported_alignments.get(dataset_role, {})
                imported_outline = imported_role.get("outline", {}).get(key)
                has_imported_outline = key in imported_role.get("outline", {})
                outline = ui.input_select(f"map_outline_{generation}_{dataset_role}_{key}", "Outline value (optional)",
                                          choices=outline_choices,
                                          selected=imported_outline if has_imported_outline else (matches[dataset_role, "outline"][key]["selected"] or ""),
                                          width="100%")
                fill = ui.TagList(fill, outline)
            if significance_kind and significance_kind in roles:
                choices = {"": "No p/q value" if significance_kind == "pvalue" else "No significance column"}
                choices.update({str(i): header or "(empty header)" for i, header in enumerate(source["headers"])
                                if roles[i] == significance_kind})
                imported_role = imported_alignments.get(dataset_role, {})
                selected = imported_role.get("significance", {}).get(key)
                if selected is None:
                    selected = matches[dataset_role, significance_kind][key]["selected"] or ""
                fill = ui.TagList(fill, ui.input_select(
                    f"map_significance_{generation}_{dataset_role}_{key}",
                    "p/q value" if significance_kind == "pvalue" else "Significance (+ or blank)",
                    choices=choices, selected=selected, width="100%"))
            cells.append(ui.div(fill, class_="mk-align-cell"))
        rows.append(cells)
    return table(["Display comparison", *[dataset_label(role) for role in ('protein', 'ptm', 'ptm2', 'ptm3', 'metabolite') if role in sources]], rows,
                 "mk-align-table")


# Keeps the alignment table consistent while the user edits it:
# - a source column can fill only one row of its dataset, so it is disabled in the other rows;
# - a comparison that is not measured has no outline or p/q value, so those selects are disabled and cleared,
#   and get their earlier value back when a column is chosen again.
ALIGNMENT_SCRIPT = """
(function() {
    if (window.mkAlignmentScript) return;
    window.mkAlignmentScript = true;
    const PATTERN = /^map_(fill|outline|significance)_\\d+_([a-z0-9]+)_.+$/;
    let busy = false;
    function group(select) {
        const match = PATTERN.exec(select.id || '');
        return match ? match[1] + ':' + match[2] : null;
    }
    function members(table, select) {
        const key = group(select);
        return Array.from(table.querySelectorAll('select[id^="map_"]')).filter(other => group(other) === key);
    }
    function setValue(select, value) {
        if (select.value === value) return;
        select.value = value;
        select.dispatchEvent(new Event('change', {bubbles: true}));
    }
    function refresh(table) {
        if (busy) return;
        busy = true;
        try {
            table.querySelectorAll('.mk-align-cell').forEach(function(cell) {
                const fill = cell.querySelector('select[id^="map_fill_"]');
                const locked = cell.querySelector('.mk-align-locked');
                const measured = fill ? fill.value !== '' : !(locked && locked.classList.contains('is-missing'));
                cell.querySelectorAll('select[id^="map_outline_"], select[id^="map_significance_"]').forEach(function(dependent) {
                    if (!measured && !dependent.disabled) {
                        dependent.dataset.mkPrevious = dependent.value;
                        dependent.disabled = true;
                        setValue(dependent, '');
                    } else if (measured && dependent.disabled) {
                        dependent.disabled = false;
                        const previous = dependent.dataset.mkPrevious || '';
                        delete dependent.dataset.mkPrevious;
                        if (previous && !members(table, dependent).some(other => other !== dependent && other.value === previous)) {
                            setValue(dependent, previous);
                        }
                    }
                    dependent.title = measured ? '' : 'Not used: this comparison is not measured in this dataset.';
                });
            });
            const seen = new Set();
            table.querySelectorAll('select[id^="map_"]').forEach(function(select) {
                const key = group(select);
                if (!key || seen.has(key)) return;
                seen.add(key);
                const selects = members(table, select);
                selects.forEach(function(current) {
                    const taken = new Set(selects.filter(other => other !== current && other.value !== '').map(other => other.value));
                    Array.from(current.options).forEach(function(option) {
                        if (option.value === '') return;
                        if (option.dataset.mkLabel === undefined) option.dataset.mkLabel = option.textContent;
                        const used = taken.has(option.value) && option.value !== current.value;
                        option.disabled = used;
                        option.textContent = option.dataset.mkLabel + (used ? ' (used in another row)' : '');
                    });
                });
            });
        } finally {
            busy = false;
        }
    }
    document.addEventListener('change', function(event) {
        const table = event.target.closest && event.target.closest('.mk-align-table');
        if (!table) return;
        // An edit settles the flags of its whole group: a dataset's column choices are checked together.
        if (event.isTrusted && event.target.closest('.mk-align-invalid')) {
            const related = group(event.target) ? members(table, event.target) : [event.target];
            related.forEach(function(input) {
                const container = input.closest('.mk-align-invalid');
                if (container) container.classList.remove('mk-align-invalid');
            });
        }
        if (event.target.tagName === 'SELECT') refresh(table);
    });
    document.addEventListener('input', function(event) {
        const flagged = event.target.closest && event.target.closest('.mk-align-table .mk-align-invalid');
        if (flagged) flagged.classList.remove('mk-align-invalid');
    });
    // Validation names the inputs behind its errors; outline them until the user edits them.
    Shiny.addCustomMessageHandler('mk_mapping_flag_cells', function(message) {
        document.querySelectorAll('.mk-align-table .mk-align-invalid').forEach(element => element.classList.remove('mk-align-invalid'));
        const ids = (message && message.ids) || [];
        let first = null;
        ids.forEach(function(id) {
            const input = document.getElementById(id);
            const container = input && input.closest('.shiny-input-container');
            if (!container) return;
            container.classList.add('mk-align-invalid');
            first = first || container;
        });
        if (first) first.scrollIntoView({behavior: 'smooth', block: 'center', inline: 'nearest'});
    });
    let pending = false;
    $(document).on('shiny:bound', function(event) {
        if (pending || !event.target.closest || !event.target.closest('.mk-align-table')) return;
        pending = true;
        setTimeout(function() {
            pending = false;
            document.querySelectorAll('.mk-align-table').forEach(refresh);
        }, 0);
    });
})();
"""
