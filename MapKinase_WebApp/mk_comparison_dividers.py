from pathlib import Path

from shiny import ui


COMPARISON_DIVIDERS_JS = Path(__file__).with_name("comparison_dividers.js").read_text(encoding="utf-8")


def comparison_divider_settings(preview_document: str):
    preview = ui.tags.iframe(
        class_="mk-appearance-preview-frame", data_divider_preview="",
        title="Live comparison divider preview", loading="lazy",
        sandbox="allow-scripts allow-same-origin", srcdoc=preview_document,
    )
    return ui.TagList(
        ui.div(
            ui.div(preview, class_="mk-appearance-preview-card", style="margin-right:0;"),
            ui.tags.label(ui.tags.input(type="checkbox", checked=True, data_divider_field="enabled", class_="form-check-input me-2"),
                          "Show dividers in Multi-Comparison Mode", class_="mb-2"),
            ui.tags.label("Width", ui.tags.output("1 px", data_divider_value="width", class_="mk-appearance-value"),
                          ui.tags.input(type="range", min="0.5", max="4", step="0.5", value="1", data_divider_field="width"),
                          class_="mk-appearance-control"),
            ui.tags.label("Color", ui.tags.input(type="color", value="#c2c2c2", data_divider_field="color"),
                          class_="mk-appearance-control"),
            ui.tags.label("Opacity", ui.tags.output("100%", data_divider_value="opacity", class_="mk-appearance-value"),
                          ui.tags.input(type="range", min="0", max="100", step="1", value="100", data_divider_field="opacity"),
                          class_="mk-appearance-control"),
            ui.div(
                ui.tags.button("Apply to viewers", type="button", class_="btn btn-primary", data_divider_apply=""),
                ui.tags.button("Restore settings", type="button", class_="btn btn-outline-primary", data_divider_restore=""),
                ui.tags.input(type="file", accept=".json,application/json", hidden=True, data_divider_upload=""),
                class_="d-flex flex-wrap gap-2 mt-2",
            ),
            ui.div(role="status", class_="mk-appearance-status mt-2"),
            id="mk-comparison-divider-settings",
        ),
        ui.tags.script(COMPARISON_DIVIDERS_JS + "\nwindow.mkComparisonDividers.bindSettings(document.getElementById('mk-comparison-divider-settings'));"),
    )
