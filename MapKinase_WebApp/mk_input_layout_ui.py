"""Selectable input layouts with bundled pathway preview images."""
from shiny import ui


LAYOUTS = {
    "basic": ("Basic", "Fold-change fill; black outline."),
    "two_dimensions": ("Two-Dimensions, No Significance", "Fold-change fill and quantitative outline."),
    "outline_significance": ("Outline Significance", "Fold-change fill; red outline when significant."),
    "static_significance": ("Static Significance", "Endpoint fill for significant changes; neutral otherwise."),
}

_IMAGE_NAMES = {
    "basic": "basic",
    "two_dimensions": "2D",
    "outline_significance": "outline",
    "static_significance": "static",
}


def layout_selector_card():
    def examples(multi):
        mode = "multi" if multi else "single"
        comparison_description = "four comparisons" if multi else "single comparison"
        return ui.div(*[
            ui.tags.button(
                ui.strong(title),
                ui.div(description, class_="mk-layout-description"),
                ui.tags.img(
                    src=f"/layout-images/{mode}_{_IMAGE_NAMES[key]}.png",
                    alt=f"{title} pathway example ({comparison_description})",
                    loading="lazy",
                ),
                type="button",
                class_="mk-layout-example is-selected" if key == "basic" else "mk-layout-example",
                title=f"Select {title}",
                **{"data-layout": key, "aria-pressed": "true" if key == "basic" else "false"},
                onclick=f"window.mkSelectInputLayout('{key}');",
            ) for key, (title, description) in LAYOUTS.items()
        ], class_="mk-layout-grid")

    return ui.div(
        ui.tags.style("""
            .mk-layout-state {display:none !important}
            .mk-layout-grid {display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin-top:12px}
            .mk-layout-example {display:flex;flex-direction:column;align-items:stretch;text-align:left;gap:7px;
                background:white;border:1px solid #cbd5e1;border-radius:10px;padding:12px;color:#17233b;cursor:pointer}
            .mk-layout-example:hover,.mk-layout-example:focus-visible {border-color:#1d6bac;outline:2px solid #b6d7f0}
            .mk-layout-example.is-selected
                {border:3px solid #1d6bac;padding:10px;box-shadow:0 0 0 2px #d4e8fa}
            .mk-layout-example img {display:block;width:100%;height:165px;object-fit:contain;background:#fff}
            .mk-layout-description {font-size:12px;min-height:32px}
            .mk-multi-mode-control {display:flex;align-items:center;gap:8px}
            .mk-multi-mode-control .shiny-input-container {width:auto !important;flex:0 0 auto;margin-bottom:0}
            .mk-layout-info {display:inline-flex;align-items:center;justify-content:center;width:18px;height:18px;
                border:1px solid #68809a;border-radius:50%;color:#315779;font-size:12px;font-weight:700;
                cursor:help;line-height:1}
            .mk-layout-info:focus-visible {outline:2px solid #1d6bac;outline-offset:2px}
            .mk-significance-choice {display:inline-flex;align-items:center;gap:6px}
            .mk-threshold-row {display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin-top:8px}
            .mk-threshold-row .shiny-input-container {width:110px !important;margin:0}
            .mk-significance-fold-toggle {display:flex;align-items:center;gap:6px;margin-top:10px}
            .mk-significance-fold-toggle .shiny-input-container {width:auto !important;margin:0}
            @media(max-width:1100px){.mk-layout-grid{grid-template-columns:repeat(2,minmax(0,1fr))}}
            @media(max-width:600px){.mk-layout-grid{grid-template-columns:1fr}}
        """),
        ui.tags.script("""
            window.mkSelectInputLayout = function(layout) {
                const state = document.getElementById('input_layout');
                if (state) {
                    state.value = layout;
                    state.dispatchEvent(new Event('input', {bubbles: true}));
                }
                Shiny.setInputValue('input_layout', layout, {priority: 'event'});
                document.querySelectorAll('.mk-layout-example').forEach(card => {
                    const selected = card.dataset.layout === layout;
                    card.classList.toggle('is-selected', selected);
                    card.setAttribute('aria-pressed', String(selected));
                });
            };
        """),
        ui.div(
            ui.input_checkbox("input_multi_comparison", "Multi-comparison mode", value=False),
            ui.span("i", class_="mk-layout-info", title="Plots all comparison columns as left-to-right segments on protein boxes and PTMs.",
                    role="img", tabindex="0", **{"aria-label": "Multi-comparison mode information"}),
            class_="mk-multi-mode-control",
        ),
        ui.div(ui.input_text("input_layout", None, value="basic"), class_="mk-layout-state"),
        ui.panel_conditional("input.input_multi_comparison", examples(True)),
        ui.panel_conditional("!input.input_multi_comparison", examples(False)),
        ui.panel_conditional("['outline_significance','static_significance'].includes(input.input_layout)",
            ui.input_radio_buttons("input_significance_source", "How is significance supplied?",
                choices={
                    "p_q": ui.span(
                        "p/q values",
                        ui.span("i", class_="mk-layout-info", title="Choose one p-value or q-value column per measured comparison. Values must be numeric from 0 to 1; values at or below the threshold are significant. Fold-change is considered only when the optional minimum fold-change cutoff below is enabled. Blank cells have unknown significance.", role="img", tabindex="0", **{"aria-label": "p/q value requirements"}),
                        class_="mk-significance-choice",
                    ),
                    "plus": ui.span(
                        "+ flags",
                        ui.span("i", class_="mk-layout-info", title="Choose one column per measured comparison. Use + for significant results and leave nonsignificant results blank. No other values are accepted.", role="img", tabindex="0", **{"aria-label": "+ flag requirements"}),
                        class_="mk-significance-choice",
                    ),
                }, selected="p_q", inline=True),
            ui.panel_conditional("input.input_significance_source === 'p_q'",
                ui.div(
                    ui.span("Significant when p or q is at or below"),
                    ui.input_numeric("input_significance_threshold", None, value=0.05,
                                     min=0, max=1, step=0.01, width="110px"),
                    class_="mk-threshold-row",
                ),
                ui.div(
                    ui.input_checkbox("input_significance_fold_cutoff_enabled", "Also require a minimum fold‑change magnitude", value=False),
                    ui.span("i", class_="mk-layout-info",
                            title="When enabled, a node needs both a p/q value at or below the threshold and a large enough fold-change. This helps focus the significance display on changes that are statistically significant and large enough to matter for your analysis. A small fold-change stays nonsignificant in the pathway even if its p/q value passes.",
                            role="img", tabindex="0", **{"aria-label": "Minimum fold-change cutoff information"}),
                    class_="mk-significance-fold-toggle",
                ),
                ui.panel_conditional("input.input_significance_fold_cutoff_enabled",
                    ui.div(
                        ui.span("Minimum absolute fold‑change ±"),
                        ui.input_numeric("input_significance_fold_cutoff", None, value=1, min=0, step=0.1, width="110px"),
                        class_="mk-threshold-row",
                    ),
                )),
        ),
        class_="mk-layout-selector",
    )
