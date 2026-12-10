"""Run the CST pathway mapping editor on localhost."""

from __future__ import annotations

import argparse
import asyncio
import hashlib
import socket
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

if __name__ == "__main__" and not __package__:
    # Running app.py by filename puts the editor folder, rather than the repo, on sys.path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cst_diagram_editor.reviews import displayed_values, json_bytes, load_reviews, member_groups, node_excluded, save_reviews, update_flag
from cst_diagram_editor.sources import lookup_human_uniprot_sources

from shiny import App, reactive, render, run_app, ui

from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer, load_cst_pathway_payload
from MapKinase_WebApp.mk_cst_curation import CURATED_LABEL
from cst_diagram_editor.catalog import (
    CST_ROOT, PROTEOME_FILE, REVIEW_FILE, ROOT, SCORE_FILE, Catalog, Pathway, load_proteome_sources, review_values,
)


STATIC = Path(__file__).with_name("static")
LOCAL_PDFJS = ROOT / "validation_artifacts" / "test_dependencies" / "vendor" / "pdfjs-3.11.174"
CDN_PDFJS = "https://cdnjs.cloudflare.com/ajax/libs/pdf.js/3.11.174"
HOST = "127.0.0.1"
DEFAULT_PORT = 8765


def _button(id: str, text: str, **attributes):
    return ui.tags.button(text, id=id, type="button", **attributes)


def _field(id: str, label: str, **attributes):
    return ui.tags.label(label, ui.tags.input(id=id, **attributes), class_="review-field")


def _pathway_picker():
    t = ui.tags
    return t.dialog(
        t.div(
            t.h2("Switch pathway", id="review-pathway-picker-title"),
            _button("review-pathway-close", "Close"),
            class_="review-picker-header",
        ),
        t.div(
            _field("review-pathway-search", "Search pathways", type="search", placeholder="Find pathways", autocomplete="off"),
            t.label(t.input(id="review-pathway-flagged-only", type="checkbox"), "Done only", class_="review-picker-filter"),
            class_="review-picker-tools",
        ),
        t.div(
            t.table(
                t.thead(t.tr(*(t.th(title, scope="col") for title in (
                    "Pathway", "Nodes reviewed", "Done",
                )))),
                t.tbody(id="review-pathway-rows"),
            ),
            t.p("No pathways match the current filters.", id="review-pathway-empty", hidden=True),
            class_="review-picker-table",
        ),
        t.div(
            t.span(id="review-pathway-message", role="status"),
            _button("review-pathway-reload", "Reload reviews", hidden=True),
            class_="review-picker-footer",
        ),
        id="review-pathway-picker",
        aria_labelledby="review-pathway-picker-title",
    )


def _page():
    t = ui.tags
    return ui.page_fluid(
        ui.head_content(
            t.link(rel="stylesheet", href="/review-static/review.css"),
            t.script(src="/review-static/review.js?v=2", defer=True),
        ),
        t.header(
            t.div(t.h1("CST pathway mapping editor"), t.p(id="review-score-summary"), class_="review-title"),
            t.div(
                t.span("Switch pathway", id="review-pathway-caption"),
                t.button(
                    t.span("Loading pathways…", id="review-pathway-name"),
                    t.span("▾", aria_hidden="true"),
                    id="review-pathway-open", type="button", disabled=True,
                    aria_haspopup="dialog", aria_controls="review-pathway-picker",
                    aria_labelledby="review-pathway-caption review-pathway-name",
                ),
                class_="review-field review-pathway-picker",
            ),
            t.div(
                t.span(id="review-total"),
                _button("review-reload", "Reload reviews"),
                ui.download_button("export_human_reviews", "Export Human reviews"),
                class_="review-progress",
            ),
            class_="review-header",
        ),
        t.main(
            t.section(
                t.div(ui.output_ui("review_viewer"), id="review-viewer"),
                t.p("Loading pathway…", id="review-viewer-status", role="status"),
                id="review-diagram",
                aria_label="CST pathway diagram",
            ),
            t.div(
                id="review-divider", role="separator", tabindex="0", aria_orientation="vertical",
                aria_label="Resize node panel", aria_valuemin="16", aria_valuemax="58", aria_valuenow="20",
            ),
            t.aside(
                t.div(
                    t.div(
                        t.h2("Nodes", t.span(id="review-pathway-count")),
                        _button("review-node-tools-toggle", "▾", aria_expanded="true", aria_controls="review-node-tools-controls",
                                aria_label="Collapse node tools", title="Collapse node tools"),
                        class_="review-node-tools-heading",
                    ),
                    t.div(
                        t.div(
                            t.input(id="review-search", type="search", placeholder="Find nodes", aria_label="Find nodes by label, gene or accession"),
                            t.select(
                                t.option("All nodes", value="all"), t.option("Unreviewed", value="unreviewed"),
                                t.option("Unmapped", value="unmapped"), t.option("Edited", value="edited"),
                                t.option("Unscored", value="unscored"),
                                t.option("Excluded", value="excluded"),
                                id="review-filter", aria_label="Filter nodes",
                            ),
                            class_="review-filters",
                        ),
                        t.div(
                            _button("review-next", "Next unreviewed"),
                            _button("review-save-pathway", "Save all pathway edits", class_="review-primary", disabled=True),
                            class_="review-actions",
                        ),
                        t.p(id="review-pathway-draft-summary"),
                        t.p(id="review-pathway-save-message", role="status"),
                            _button("review-check-uniprot-sources", "Check Human UniProt sources", disabled=True),
                        t.p(id="review-uniprot-source-message", role="status"),
                        id="review-node-tools-controls",
                    ),
                    class_="review-node-tools",
                ),
                t.section(
                    t.p("Select a node to edit its mapping.", id="review-empty"),
                    t.form(
                        t.div(
                            t.h3(id="review-node-title"),
                            _button("review-details-toggle", "▾", aria_expanded="true", aria_controls="review-form-fields",
                                    aria_label="Collapse node details", title="Collapse node details"),
                            class_="review-inspector-heading",
                        ),
                        t.fieldset(
                            t.dl(
                                t.dt("Source label"), t.dd(id="review-original-label"),
                                t.dt("Original UniProt"), t.dd(id="review-original-ids", class_="review-accessions"),
                            ),
                            _field("review-display-label", "Display label", maxlength=250),
                            t.div(id="review-edit-accessions"),
                            t.details(
                                t.summary("Score, evidence and other occurrences"),
                                t.p(id="review-score-reasons"),
                                t.div(id="review-occurrences"),
                                _field("review-evidence", "Evidence URL", type="url"),
                                t.label("Note", t.textarea(id="review-note", rows="2"), class_="review-field"),
                            ),
                            t.div(
                                _button("review-save", "Save", class_="review-primary"),
                                _button("review-mark", "Mark reviewed"),
                                _button("review-exclude", "Exclude from pathway mapping"),
                                _button("review-convert-complex", "Convert to complex", aria_pressed="false"),
                                _button("review-revert", "Revert"),
                                _button("review-copy", "Copy accessions"),
                                _button("review-paste", "Paste copied", hidden=True),
                                class_="review-actions",
                            ),
                            id="review-form-fields",
                        ),
                        id="review-form",
                        hidden=True,
                    ),
                    t.p(id="review-message", role="status", aria_live="polite"),
                    class_="review-inspector",
                ),
                t.div(
                    t.table(
                        t.caption("Mapping nodes in the current pathway", class_="review-visually-hidden"),
                        t.thead(t.tr(*(t.th(label, scope="col") for label in ("Label", "Gene", "UniProt", "Score")),
                                     id="review-table-head")),
                        t.tbody(id="review-rows"),
                    ),
                    t.p(id="review-no-rows", hidden=True),
                    id="review-node-table", class_="review-table", aria_label="Mapping nodes",
                ),
                id="review-sidebar",
                aria_label="Pathway node review",
            ),
            id="review-workspace",
        ),
        _pathway_picker(),
        title="CST pathway mapping editor",
    )


def _viewer_key(pathway: Pathway) -> str:
    digest = hashlib.sha256(pathway.key.encode("utf-8")).hexdigest()[:16]
    return f"cst_review_{digest}"


def create_app(
    cst_root: Path = CST_ROOT, score_file: Path = SCORE_FILE, review_file: Path = REVIEW_FILE,
) -> App:
    base_catalog = Catalog(cst_root)
    base_scores = base_catalog.import_scores(score_file)
    occurrences = defaultdict(list)
    for path in base_catalog.pathways.values():
        for node in path.nodes.values():
            if node.label:
                occurrences[node.label.casefold()].append({
                    "pathway": path.key, "name": path.name, "id": node.id, "index": node.index + 1,
                })

    static_assets = {"/review-static": STATIC}
    pdfjs_base = CDN_PDFJS
    if all((LOCAL_PDFJS / name).is_file() for name in ("pdf.min.js", "pdf.worker.min.js")):
        pdfjs_base = "/review-pdf"
        static_assets[pdfjs_base] = LOCAL_PDFJS

    @lru_cache(maxsize=4)
    def viewer_payload(key: str):
        pathway = base_catalog.pathways[key]
        simple_mode = not bool(pathway.state.get("disable_pdf_reader"))
        return load_cst_pathway_payload(
            _viewer_key(pathway), review_path=pathway.file, simple_kegg_mode=simple_mode,
        )

    def server(input, output, session):
        catalog, score_stats = base_catalog, base_scores
        first_pathway = next(
            (path.key for path in catalog.pathways.values() if not path.state.get("disable_pdf_reader")),
            next(iter(catalog.pathways)),
        )
        active = reactive.value(first_pathway)
        document = load_reviews(review_file)
        proteome_sources = {}
        uniprot_lookup_cache = {}
        checked_pathways = set()

        @output
        @render.ui
        def review_viewer():
            key = active.get()
            if key is None:
                return None
            return create_cst_pathway_viewer(viewer_payload(key), review_mode=True, pdfjs_base=pdfjs_base)

        @render.download(filename="cst_human_reviews.json")
        def export_human_reviews():
            yield json_bytes(document)

        async def send_state(key, *, notice="", reload=False, saved_nodes=None, pathway_save_notice="", uniprot_source_error=""):
            path = catalog.pathways[key]
            reviews = {(r["pathway_file"],r["node_id"]):r for r in document["reviews"]}
            counts = defaultdict(int)
            for pathway_key, node_id in reviews:
                if pathway_key in catalog.pathways and node_id in catalog.pathways[pathway_key].nodes:
                    counts[pathway_key] += 1
            rows = []
            for node in path.nodes.values():
                baseline = review_values(node.source)
                review = reviews.get((key, node.id))
                excluded = node_excluded(node, review)
                current = displayed_values(node, review)
                grouped = member_groups(current.get("complex_components", []))
                rows.append({
                    "id": node.id,
                    "complex": (bool(current["complex_components"]) if "complex_components" in current else
                                (node.source.get("mappingType") or node.source.get("mapping_type")) == "complex_forced"),
                    "complex_edited": "complex_components" in (review or {}).get("changes", {}),
                    "excluded": excluded,
                    "original_label": node.label,
                    "original_ids": node.score["accessions"] if node.score else (review or {}).get("before", baseline)["uniprot_ids"],
                    "label": current["display_label"],
                    "label_edited": bool(node.source.get(CURATED_LABEL) or "display_label" in (review or {}).get("changes", {})),
                    "ids": current["uniprot_ids"],
                    "genes": node.score["genes"] if node.score else (node.source.get("suggested_gene_symbols") or []),
                    "score": node.score,
                    "reviewed": review is not None,
                    "edited": bool((review or {}).get("changes")),
                    "groups": [{"label": label, "ids": group.get("candidate_uniprot_ids") or []} for label, group in grouped],
                    "note": (review or {}).get("note", ""),
                    "evidence_url": (review or {}).get("evidence_url", ""),
                    "occurrences": [item for item in occurrences.get(node.label.casefold(), [])
                                    if (item["pathway"], item["id"]) != (key, node.id)],
                })
            rows.sort(key=lambda row: (bool(row["ids"]), row["score"]["value"] if row["score"] else 101, row["label"].casefold()))
            flagged = set(document.get("pathway_flags", []))
            uniprot_sources = None
            if key in checked_pathways:
                accessions = {accession for row in rows for accession in row["ids"]}
                pending = accessions - proteome_sources.keys() - uniprot_lookup_cache.keys()
                if pending:
                    uniprot_lookup_cache.update(await asyncio.to_thread(lookup_human_uniprot_sources, pending))
                uniprot_sources = {
                    accession: proteome_sources[accession] if accession in proteome_sources else uniprot_lookup_cache[accession]
                    for accession in sorted(accessions)
                }
            await session.send_custom_message("cst-review-data", {
                "pathway": key, "viewer": _viewer_key(path), "rows": rows, "revision": document["revision"],
                "notice": notice, "reload": reload, "score_stats": dict(score_stats),
                "saved_nodes": saved_nodes or [], "pathway_save_notice": pathway_save_notice,
                "uniprot_sources": uniprot_sources, "uniprot_source_error": uniprot_source_error,
                "pathways": [{"key": item.key, "name": item.name, "total": len(item.nodes), "reviewed": counts[item.key],
                              "flagged": item.key in flagged, "revision": document["revision"]}
                             for item in catalog.pathways.values()],
            })

        @reactive.effect
        @reactive.event(input.review_ready)
        async def initial_state():
            await send_state(active.get())

        @reactive.effect
        @reactive.event(input.review_check_uniprot_sources)
        async def check_uniprot_sources():
            nonlocal proteome_sources
            key = active.get()
            if key is None or input.review_check_uniprot_sources() != key:
                return
            try:
                proteome_sources = await asyncio.to_thread(load_proteome_sources, PROTEOME_FILE)
            except (OSError, EOFError, ValueError) as error:
                await send_state(key, uniprot_source_error=f"Could not read {PROTEOME_FILE.name}. {error}")
                return
            for accession, source in list(uniprot_lookup_cache.items()):
                if source == "Unresolved":
                    del uniprot_lookup_cache[accession]
            checked_pathways.add(key)
            await send_state(key)
        @reactive.effect
        @reactive.event(input.review_open)
        async def open_pathway():
            key = input.review_open()
            if isinstance(key, str) and key in catalog.pathways:
                active.set(key)
                await send_state(key)

        @reactive.effect
        @reactive.event(input.review_refresh)
        async def refresh_reviews():
            nonlocal document
            if active.get() is not None:
                try:
                    document = load_reviews(review_file)
                    await send_state(active.get(), notice="Reloaded saved reviews.", reload=True)
                except (ValueError, OSError) as error:
                    await session.send_custom_message("cst-review-error", str(error))

        @reactive.effect
        @reactive.event(input.review_flag)
        async def flag_pathway():
            nonlocal document
            payload = input.review_flag()
            if (not isinstance(payload, dict) or type(payload.get("revision")) is not int
                    or not isinstance(payload.get("pathway"), str) or payload["pathway"] not in catalog.pathways
                    or type(payload.get("flagged")) is not bool):
                await session.send_custom_message("cst-review-flag", {"error": "Invalid pathway completion update."})
                return
            key = payload["pathway"]
            flagged = payload["flagged"]
            try:
                document = update_flag(review_file, payload["revision"], key, flagged)
            except (ValueError, OSError) as error:
                await session.send_custom_message("cst-review-flag", {"error": str(error)})
                return
            await session.send_custom_message("cst-review-flag", {
                "pathway": key, "flagged": flagged, "revision": document["revision"],
            })

        @reactive.effect
        @reactive.event(input.review_action)
        async def save_review():
            nonlocal document
            payload = input.review_action()
            if not isinstance(payload, dict) or type(payload.get("revision")) is not int:
                await session.send_custom_message("cst-review-error", "Invalid review action. Reload the saved reviews.")
                return
            key = active.get()
            path = catalog.pathways.get(key)
            node = path.nodes.get(payload.get("node")) if path else None
            if node is None or key != payload.get("pathway"):
                await session.send_custom_message("cst-review-error", "Select a node in the current pathway.")
                return
            actions = {"save": "Saved review.", "mark": "Marked as reviewed.", "revert": "Removed saved review."}
            action = payload.get("action")
            if action not in actions:
                return
            try:
                document = save_reviews(review_file, path, payload["revision"], {node.id: payload.get("fields", {})}, revert=action == "revert")
            except (ValueError, OSError) as error:
                await session.send_custom_message("cst-review-error", str(error))
                return
            await send_state(key, notice=actions[action], saved_nodes=[node.id])

        @reactive.effect
        @reactive.event(input.review_save_pathway)
        async def save_pathway():
            nonlocal document
            request = input.review_save_pathway()
            key = active.get()
            if (key is None or not isinstance(request, dict) or request.get("pathway") != key
                    or type(request.get("revision")) is not int or not isinstance(request.get("drafts"), dict)):
                await session.send_custom_message("cst-review-pathway-error", "Select the pathway whose edits you want to save.")
                return
            try:
                path = catalog.pathways[key]
                saved = list(request["drafts"])
                document = save_reviews(review_file, path, request["revision"], request["drafts"])
            except (OSError, ValueError) as error:
                await session.send_custom_message("cst-review-pathway-error", str(error))
                return
            await send_state(key, saved_nodes=saved, pathway_save_notice=f"Saved edits for {len(saved)} nodes as reviewed.")
    return App(_page(), server, static_assets=static_assets)


def _default_port() -> int:
    with socket.socket() as probe:
        try:
            probe.bind((HOST, DEFAULT_PORT))
        except OSError:
            return 0  # Let Shiny choose an available port.
    return DEFAULT_PORT


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cst-root", type=Path, default=CST_ROOT)
    parser.add_argument("--scores", type=Path, default=SCORE_FILE)
    parser.add_argument("--reviews", type=Path, default=REVIEW_FILE)
    parser.add_argument("--port", type=int, help="Local port (defaults to 8765 when available)")
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args(argv)
    app = create_app(args.cst_root, args.scores, args.reviews)
    run_app(app, host=HOST, port=args.port if args.port is not None else _default_port(), launch_browser=not args.no_browser)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
