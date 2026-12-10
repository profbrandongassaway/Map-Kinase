(() => {
    "use strict";

    const el = (name) => document.getElementById("review-" + name);
    const input = (name, value) => Shiny.setInputValue("review_" + name, value, {priority: "event"});
    const byId = new Map();
    const draftsByPathway = new Map();
    let state = null;
    let selected = null;
    let pendingNode = null;
    let copied = null;
    let busy = false;
    let baseline = {};
    let previewed = new Map();
    function make(tag, text = "", className = "") {
        const element = document.createElement(tag);
        if (text) element.textContent = text;
        if (className) element.className = className;
        return element;
    }

    function setMessage(text = "", error = false) {
        el("message").textContent = text;
        el("message").classList.toggle("is-error", error);
    }

    function setPathwaySaveMessage(text = "", error = false) {
        el("pathway-save-message").textContent = text;
        el("pathway-save-message").classList.toggle("is-error", error);
    }

    function links(container, values) {
        container.replaceChildren();
        if (!values.length) {
            container.textContent = "—";
            return;
        }
        values.forEach((id, index) => {
            if (index) container.append(document.createTextNode(" "));
            const link = make("a", id);
            const entry = encodeURIComponent(id.split("-")[0]);
            link.href = "https://www.uniprot.org/uniprotkb/" + entry + "/entry";
            link.target = "_blank";
            link.rel = "noopener noreferrer";
            container.append(link);
        });
    }

    function fields() {
        const entries = [...el("edit-accessions").querySelectorAll("textarea")].map((entry) => entry.value);
        const result = {
            display_label: el("display-label").value,
            excluded: el("exclude").getAttribute("aria-pressed") === "true",
            is_complex: (el("convert-complex").getAttribute("aria-pressed") === "true") !== selected.complex,
            note: el("note").value,
            evidence_url: el("evidence").value,
        };
        if (selected.groups.length) result.groups = entries;
        else result.uniprot_ids = entries[0] ?? "";
        return result;
    }

    function selectedDraft() {
        return draftsByPathway.get(state?.pathway)?.get(selected?.id);
    }

    function isExcluded(row) {
        return draftsByPathway.get(state?.pathway)?.get(row.id)?.excluded ?? row.excluded;
    }

    function renderExclusion(excluded) {
        const button = el("exclude");
        button.setAttribute("aria-pressed", String(excluded));
        button.textContent = excluded ? "Include in pathway mapping" : "Exclude from pathway mapping";
    }

    function renderComplexConversion(staged) {
        const button = el("convert-complex");
        button.setAttribute("aria-pressed", String(staged));
        button.textContent = staged ? "Cancel conversion" : selected.complex ? "Convert to protein" : "Convert to complex";
    }

    function clearDrafts(pathway, nodeIds) {
        const drafts = draftsByPathway.get(pathway);
        if (!drafts) return;
        for (const node of nodeIds) drafts.delete(node);
        if (!drafts.size) draftsByPathway.delete(pathway);
    }

    function stageDraft() {
        if (!selected || busy) return;
        const previous = Boolean(selectedDraft());
        const draft = Object.fromEntries(Object.entries(fields()).filter(([key, value]) =>
            JSON.stringify(value) !== JSON.stringify(baseline[key])));
        if (Object.keys(draft).length) {
            if (!draftsByPathway.has(state.pathway)) draftsByPathway.set(state.pathway, new Map());
            draftsByPathway.get(state.pathway).set(selected.id, draft);
        } else {
            clearDrafts(state.pathway, [selected.id]);
        }
        setPathwaySaveMessage();
        updateActions();
        if (previous !== Boolean(selectedDraft())) renderRows();
    }

    function updateActions() {
        const dirty = Boolean(selectedDraft());
        const pending = draftsByPathway.get(state?.pathway)?.size || 0;
        el("save-pathway").disabled = busy || !pending;
        el("pathway-draft-summary").textContent = pending ? pending + (pending === 1 ? " pending node edit" : " pending node edits") : "";
        el("form-fields").disabled = busy;
        el("check-uniprot-sources").disabled = busy || !state;
        el("save").disabled = busy || !dirty;
        el("mark").disabled = busy || !selected || dirty || selected.reviewed;
        el("revert").disabled = busy || !selected || (!selected.reviewed && !dirty);
        el("next").disabled = busy || !state?.rows.some((row) => !row.reviewed && row.id !== selected?.id);
        el("copy").disabled = busy;
        el("pathway-open").disabled = busy || !state;
        el("paste").disabled = busy;
        el("paste").hidden = !copied || !selected || selected.groups.length !== (copied.groups ? copied.values.length : 0);
    }

    function visibleRows() {
        const filter = el("filter").value;
        const search = el("search").value.trim().toLowerCase();
        return (state?.rows || []).filter((row) => {
            if (row.id === selected?.id) return true;
            if (filter === "excluded" && !isExcluded(row)) return false;
            if (isExcluded(row) && filter !== "all" && filter !== "excluded") return false;
            if (filter === "unreviewed" && (row.reviewed)) return false;
            if (filter === "unmapped" && (row.ids.length)) return false;
            if (filter === "edited" && !(row.edited)) return false;
            if (filter === "unscored" && row.score) return false;
            return !search || [row.label, row.original_label, ...row.genes, ...row.ids, ...row.original_ids]
                .some((value) => value.toLowerCase().includes(search));
        });
    }

    function renderRows(scroll = false) {
        const rows = visibleRows();
        const body = el("rows");
        const container = body.closest(".review-table");
        const drafts = draftsByPathway.get(state?.pathway);
        const previousScroll = container.scrollTop;
        body.replaceChildren();
        for (const row of rows) {
            const tr = make("tr");
            tr.dataset.node = row.id;
            const isSelected = selected?.id === row.id;
            tr.classList.toggle("is-selected", isSelected);
            const excluded = isExcluded(row);
            const link = make("button", row.label || "Unlabeled node", "review-node-button");
            link.type = "button";
            link.setAttribute("aria-pressed", String(isSelected));
            const label = make("td");
            label.append(link);
            if (excluded) label.append(make("small", "Excluded", "review-excluded-state"));
            else if (row.reviewed) label.append(make("small", row.edited ? "Edited" : "Reviewed", "review-state"));
            if ((drafts?.get(row.id)?.is_complex ?? row.complex)) {
                label.append(make("small", "Complex", "review-state"));
            }
            if (drafts?.has(row.id)) {
                label.append(make("small", "Draft", "review-draft-state"));
            }
            const genes = make("td");
            const accessions = make("td", "", "review-accessions");
            {
                links(accessions, row.ids);
                genes.textContent = row.genes.join(", ") || "—";
                const trembl = row.ids.filter((id) => state.uniprot_sources?.[id] === "TrEMBL");
                const unresolved = row.ids.filter((id) => state.uniprot_sources?.[id] === "Unresolved");
                const sourceDetails = [];
                if (unresolved.length) {
                    accessions.classList.add("is-uniprot-unresolved");
                    accessions.append(make("small", "Unresolved", "review-uncertain-state"));
                    sourceDetails.push("Unresolved · " + unresolved.join(", "));
                }
                if (trembl.length) {
                    accessions.classList.add("is-uniprot-trembl");
                    accessions.append(make("small", "TrEMBL", "review-trembl-state"));
                    sourceDetails.push("TrEMBL · " + trembl.join(", "));
                }
                if (sourceDetails.length) accessions.title = sourceDetails.join("\n");
            }
            const score = make("td", row.score ? String(row.score.value) : "—", "review-score");
            score.title = row.score ? "Original match score · " + row.score.band.replaceAll("_", " ") : "Unscored";
            tr.append(label, genes, accessions, score);
            body.append(tr);
        }
        el("no-rows").hidden = rows.length > 0;
        el("no-rows").textContent = "No nodes match the current filters.";
        container.scrollTop = previousScroll;
        if (scroll && selected) body.querySelector(".is-selected")?.scrollIntoView({block: "nearest", inline: "nearest"});
    }
    function renderEditor() {
        el("empty").hidden = Boolean(selected);
        el("form").hidden = !selected;
        if (!selected) {
            updateActions();
            return;
        }
        el("node-title").textContent = selected.label || "Unlabeled node";
        el("original-label").textContent = selected.original_label || "—";
        links(el("original-ids"), selected.original_ids);
        el("display-label").value = selected.label;
        const areas = selected.groups.length ? selected.groups : [{label: "Assigned UniProt accessions", ids: selected.ids}];
        el("edit-accessions").replaceChildren(...areas.map(({label, ids}) => {
            const field = make("label", label, "review-field");
            const entry = make("textarea");
            entry.rows = 2;
            entry.value = ids.join(", ");
            entry.spellcheck = false;
            entry.placeholder = "Paste one or more accessions";
            field.append(entry);
            return field;
        }));
        el("score-reasons").textContent = selected.score
            ? "Original score " + selected.score.value + " · " + selected.score.reasons.join(" · ")
            : "This node has no matching original score.";
        const occurrences = el("occurrences");
        occurrences.replaceChildren();
        if (selected.occurrences.length) {
            occurrences.append(make("p", selected.occurrences.length + " other occurrence(s) of this source label"));
            const list = make("ul");
            for (const occurrence of selected.occurrences) {
                const item = make("li");
                const button = make("button", occurrence.name + " · node " + occurrence.index);
                button.type = "button";
                button.addEventListener("click", () => openPathway(occurrence.pathway, occurrence.id));
                item.append(button);
                list.append(item);
            }
            occurrences.append(list);
        }
        el("evidence").value = selected.evidence_url;
        el("note").value = selected.note;
        renderExclusion(selected.excluded);
        renderComplexConversion(false);
        baseline = fields();
        const draft = selectedDraft();
        if (draft) {
            renderExclusion(draft.excluded ?? baseline.excluded);
            renderComplexConversion(draft.is_complex !== undefined && draft.is_complex !== selected.complex);
            el("display-label").value = draft.display_label ?? baseline.display_label;
            el("note").value = draft.note ?? baseline.note;
            el("evidence").value = draft.evidence_url ?? baseline.evidence_url;
            const accessions = selected.groups.length ? draft.groups : [draft.uniprot_ids];
            if (accessions) el("edit-accessions").querySelectorAll("textarea").forEach((entry, index) => {
                if (accessions[index] !== undefined) entry.value = accessions[index];
            });
        }
        updateActions();
    }

    function viewerShell() {
        return el("viewer").querySelector(".cst-review-mode");
    }

    function viewerControls() {
        const key = viewerShell()?.dataset.cstViewerKey;
        return key === state?.viewer ? window.__mkCstViewerControls?.[key] : null;
    }

    function syncDiagram(pan = false) {
        const controls = viewerControls();
        if (!controls) return;
        const drafts = draftsByPathway.get(state.pathway);
        const changes = state.rows.flatMap((row) => {
            const complex = drafts?.get(row.id)?.is_complex ?? row.complex;
            const previous = previewed.get(row.id);
            if (!row.label_edited && !row.complex_edited && complex === row.complex && previous === undefined) return [];
            const change = {id: row.id, label: row.label, label_edited: row.label_edited, complex};
            return JSON.stringify(change) === previous ? [] : [change];
        });
        const applied = new Set(changes.length ? controls.previewReviewNodes(changes) : []);
        for (const change of changes) {
            if (applied.has(change.id)) previewed.set(change.id, JSON.stringify(change));
        }
        if (selected) controls.selectReviewNode(selected.id, pan);
    }

    function selectNode(id, {pan = true, scroll = true, focus = false} = {}) {
        const node = byId.get(id);
        if (!node || selected?.id === id || busy) return;
        selected = node;
        setMessage();
        renderEditor();
        renderRows(scroll);
        if (focus) el("rows").querySelector(".is-selected button")?.focus({preventScroll: true});
        syncDiagram(pan);
    }

    function setPathwayMessage(text = "", error = false) {
        el("pathway-message").textContent = text;
        el("pathway-message").classList.toggle("is-error", error);
        el("pathway-reload").hidden = !error;
    }

    function showCompletion(element, pathway) {
        element.classList.toggle("is-done", pathway.flagged);
    }

    function renderPathways() {
        const search = el("pathway-search").value.trim().toLowerCase();
        const flaggedOnly = el("pathway-flagged-only").checked;
        const rows = el("pathway-rows");
        const focus = document.activeElement;
        const focusedKey = focus.closest("tr")?.dataset.pathway;
        const selector = focus.matches("input") ? "input" : "button";
        const matching = state.pathways.filter((pathway) =>
            (!flaggedOnly || pathway.flagged) && pathway.key.toLowerCase().includes(search));
        rows.replaceChildren(...matching.map((pathway) => {
            const row = make("tr");
            row.dataset.pathway = pathway.key;
            showCompletion(row, pathway);
            const name = make("button", pathway.name, "review-picker-pathway");
            name.type = "button";
            if (pathway.key === state.pathway) {
                row.classList.add("is-current");
                name.setAttribute("aria-current", "true");
            }
            const nameCell = make("td");
            nameCell.append(name);
            if (pathway.key === state.pathway) nameCell.append(make("small", "Current", "review-picker-current"));
            const flag = make("input");
            flag.type = "checkbox";
            flag.checked = pathway.flagged;
            flag.setAttribute("aria-label", "Mark " + pathway.name + " as done");
            const flagCell = make("td", "", "review-picker-flag");
            flagCell.append(flag);
            row.append(nameCell, make("td", pathway.reviewed + " / " + pathway.total, "review-picker-count"), flagCell);
            return row;
        }));
        el("pathway-empty").hidden = matching.length > 0;
        if (focusedKey) {
            const focusedRow = [...rows.children].find((row) => row.dataset.pathway === focusedKey);
            (focusedRow?.querySelector(selector) || el("pathway-flagged-only")).focus({preventScroll: true});
        }
    }

    function displayPathway() {
        if (!state) return;
        const active = state.pathways.find((pathway) => pathway.key === state.pathway);
        el("pathway-name").textContent = active.name;
        showCompletion(el("pathway-open"), active);
        el("pathway-count").textContent = " " + active.reviewed + "/" + active.total + " reviewed";
        const reviewed = state.pathways.reduce((sum, pathway) => sum + pathway.reviewed, 0);
        const count = state.pathways.reduce((sum, pathway) => sum + pathway.total, 0);
        el("total").textContent = reviewed.toLocaleString() + " / " + count.toLocaleString() + " reviewed across CST";
        if (el("pathway-picker").open) renderPathways();
    }

    function openPathway(pathway, node = null) {
        if (state?.pathway === pathway && node) {
            selectNode(node);
            return;
        }
        if (state?.pathway === pathway) return true;
        if (busy) return false;
        pendingNode = node;
        busy = true;
        el("viewer-status").hidden = false;
        viewerShell()?.dispatchEvent(new Event("cst-review-close"));
        updateActions();
        input("open", pathway);
        return true;
    }

    function sendReview(action) {
        if (!selected || busy) return;
        if (action === "revert" && selectedDraft()) {
            clearDrafts(state.pathway, [selected.id]);

            renderEditor();
            renderRows();
            syncDiagram();
            setMessage("Discarded unsaved edits.");
            return;
        }
        if (action === "revert" && !window.confirm("Remove this saved review?")) return;
        busy = true;
        updateActions();
        input("action", {action, pathway: state.pathway, node: selected.id, revision: state.revision,
            fields: action === "save" ? selectedDraft() : {}});
    }

    function savePathwayEdits() {
        if (!state || busy || !draftsByPathway.get(state.pathway)?.size) return;
        busy = true;
        updateActions();
        setPathwaySaveMessage("Saving pathway edits…");
        const payload = {
            pathway: state.pathway, revision: state.revision,
            drafts: Object.fromEntries(draftsByPathway.get(state.pathway) || []),
        };
        input("save_pathway", payload);
    }

    function receiveState(message) {
        const switched = message.pathway !== state?.pathway;
        clearDrafts(message.pathway, message.saved_nodes || []);
        state = message;
        busy = false;
        if (switched) {
            previewed = new Map();
            el("filter").value = "all";
            el("search").value = "";
            setPathwaySaveMessage();
        }
        if (message.pathway_save_notice) {
            setPathwaySaveMessage(message.pathway_save_notice);
        }
        const uniprotSourceMessage = el("uniprot-source-message");
        const sources = Object.values(message.uniprot_sources || {});
        uniprotSourceMessage.classList.toggle("is-error", Boolean(message.uniprot_source_error));
        uniprotSourceMessage.textContent = message.uniprot_source_error || (message.uniprot_sources
            ? [
                sources.filter((source) => source === "Swiss-Prot").length + " Swiss-Prot",
                sources.filter((source) => source === "TrEMBL").length + " TrEMBL",
                sources.filter((source) => source === "Unresolved").length + " unresolved",
            ].join(" · ")
            : "");
        const stats = message.score_stats;
        el("score-summary").textContent = stats.matched.toLocaleString() + " original scores · " + stats.unscored.toLocaleString() + " unscored";
        const skipped = (stats.stale || 0) + (stats.unmatched || 0);
        if (skipped) el("score-summary").textContent += " · " + skipped + " skipped score rows";
        byId.clear();
        state.rows.forEach((row) => byId.set(row.id, row));
        selected = byId.get(switched ? pendingNode : selected?.id) || null;
        pendingNode = null;
        displayPathway();
        renderEditor();
        renderRows(switched);
        setMessage(message.notice);
        if (message.reload && el("pathway-picker").open) setPathwayMessage(message.notice);
        syncDiagram(switched);
    }

    function connectPathwayPicker() {
        const dialog = el("pathway-picker");
        el("pathway-open").addEventListener("click", () => {
            setPathwayMessage();
            renderPathways();
            dialog.showModal();
            el("pathway-search").focus();
        });
        el("pathway-close").addEventListener("click", () => dialog.close());
        el("pathway-search").addEventListener("input", renderPathways);
        el("pathway-flagged-only").addEventListener("change", renderPathways);
        el("pathway-rows").addEventListener("click", (event) => {
            if (busy || event.target.closest(".review-picker-flag")) return;
            const key = event.target.closest("tr")?.dataset.pathway;
            if (key && openPathway(key)) dialog.close();
        });
        el("pathway-rows").addEventListener("change", (event) => {
            const checkbox = event.target;
            const key = checkbox.closest("tr")?.dataset.pathway;
            const pathway = state.pathways.find((item) => item.key === key);
            if (!pathway) return;
            if (busy) {
                checkbox.checked = pathway.flagged;
                return;
            }
            busy = true;
            updateActions();
            setPathwayMessage("Saving completion…");
            input("flag", {pathway: key, flagged: checkbox.checked, revision: pathway.revision});
        });
        el("pathway-reload").addEventListener("click", () => {
            if (busy) return;
            busy = true;
            updateActions();
            setPathwayMessage("Reloading reviews…");
            input("refresh", true);
        });
        Shiny.addCustomMessageHandler("cst-review-flag", (message) => {
            busy = false;
            if (message.error) {
                setPathwayMessage(message.error, true);
            } else {
    
                const pathway = state.pathways.find((item) => item.key === message.pathway);
                if (message.revision >= pathway.revision) {
                    pathway.flagged = message.flagged;
                    pathway.revision = message.revision;
                        state.revision = message.revision;
                        state.pathways.forEach((item) => { item.revision = message.revision; });
                }
                setPathwayMessage(message.flagged ? "Marked done." : "Reopened pathway.");
            }

            displayPathway();
            updateActions();
        });
    }
    function connectDivider() {
        const divider = el("divider");
        const workspace = el("workspace");
        let width = 20;
        function resize(percent) {
            width = Math.max(16, Math.min(58, Math.round(percent)));
            workspace.style.setProperty("--review-sidebar-width", width + "%");
            divider.setAttribute("aria-valuenow", String(width));
        }
        divider.addEventListener("pointerdown", (event) => divider.setPointerCapture(event.pointerId));
        divider.addEventListener("pointermove", (event) => {
            if (!divider.hasPointerCapture(event.pointerId)) return;
            const rect = workspace.getBoundingClientRect();
            resize(100 * (rect.right - event.clientX) / rect.width);
        });
        divider.addEventListener("keydown", (event) => {
            if (!["ArrowLeft", "ArrowRight", "Home"].includes(event.key)) return;
            event.preventDefault();
            resize(event.key === "Home" ? 20 : width + (event.key === "ArrowLeft" ? 2 : -2));
        });
    }

    function connectDiagram() {
        const host = el("viewer");
        let drag = null;
        let didPan = false;
        host.addEventListener("cst-review-ready", () => {
            el("viewer-status").hidden = true;
            syncDiagram();
        });
        host.addEventListener("pointerdown", (event) => {
            const viewport = event.target.closest(".cst-viewer-viewport");
            if (!viewport || event.button !== 0) return;
            didPan = false;
            drag = {viewport, id: event.pointerId, x: event.clientX, y: event.clientY,
                left: viewport.scrollLeft, top: viewport.scrollTop};
        });
        host.addEventListener("pointermove", (event) => {
            if (!drag || drag.id !== event.pointerId || !(event.buttons & 1)) return;
            const dx = event.clientX - drag.x;
            const dy = event.clientY - drag.y;
            if (!didPan && Math.hypot(dx, dy) < 5) return;
            didPan = true;
            drag.viewport.setPointerCapture(event.pointerId);
            drag.viewport.scrollTo(drag.left - dx, drag.top - dy);
        });
        host.addEventListener("pointerup", () => { drag = null; });
        host.addEventListener("pointercancel", () => { drag = null; });
        host.addEventListener("click", (event) => {
            if (didPan) return;
            const id = event.target.closest(".cst-edit-node-group")?.dataset.nodeId;
            if (id) selectNode(id, {pan: false});
        });
    }

    function connect() {
        Shiny.addCustomMessageHandler("cst-review-data", receiveState);
        Shiny.addCustomMessageHandler("cst-review-pathway-error", (message) => {
            busy = false;

            updateActions();
            setPathwaySaveMessage(message, true);
        });
        Shiny.addCustomMessageHandler("cst-review-error", (message) => {
            busy = false;

            updateActions();
            if (el("pathway-picker").open) setPathwayMessage(message, true);
            else setMessage(message, true);
        });
        connectPathwayPicker();
        el("check-uniprot-sources").addEventListener("click", () => {
            if (busy || !state) return;
            busy = true;
            updateActions();
            const message = el("uniprot-source-message");
            message.classList.remove("is-error");
            message.textContent = "Checking Human UniProt accessions…";
            input("check_uniprot_sources", state.pathway);
        });
        el("reload").addEventListener("click", () => {
            if (!busy && state) input("refresh", true);
        });
        el("search").addEventListener("input", () => renderRows());
        el("filter").addEventListener("change", () => renderRows());
        el("rows").addEventListener("click", (event) => {
            if (event.target.closest("a")) return;
            const node = event.target.closest("tr")?.dataset.node;
            if (node) selectNode(node, {focus: event.target.tagName === "BUTTON"});
        });
        el("next").addEventListener("click", () => {
            const index = state.rows.findIndex((row) => row.id === selected?.id);
            const previous = index > 0 ? state.rows.slice(0, index) : [];
            const next = [...state.rows.slice(index + 1), ...previous].find((row) => !row.reviewed);
            if (next) selectNode(next.id);
        });
        el("form").addEventListener("submit", (event) => { event.preventDefault(); });
        el("form").addEventListener("input", stageDraft);
        el("exclude").addEventListener("click", () => {
            if (!selected || busy) return;
            renderExclusion(!isExcluded(selected));
            stageDraft();
            renderRows();
        });
        el("convert-complex").addEventListener("click", () => {
            if (!selected || busy) return;
            renderComplexConversion(selectedDraft()?.is_complex === undefined);
            stageDraft();
            renderRows();
            syncDiagram();
        });
        el("save-pathway").addEventListener("click", savePathwayEdits);
        connectPanelToggle("details-toggle", "form-fields", "node details");
        connectPanelToggle("node-tools-toggle", "node-tools-controls", "node tools");
        for (const action of ["save", "mark", "revert"]) {
            el(action).addEventListener("click", () => sendReview(action));
        }
        el("copy").addEventListener("click", () => {
            const values = fields();
            copied = {groups: Boolean(values.groups), values: values.groups || [values.uniprot_ids]};
            navigator.clipboard?.writeText(copied.values.join("\n")).catch(() => {});
            setMessage("Accessions copied for reuse.");
            updateActions();
        });
        el("paste").addEventListener("click", () => {
            el("edit-accessions").querySelectorAll("textarea").forEach((area, index) => { area.value = copied.values[index]; });
            stageDraft();
        });
        window.addEventListener("beforeunload", (event) => {
            if (!draftsByPathway.size && !busy) return;
            event.preventDefault();
            event.returnValue = "";
        });
        connectDivider();
        connectDiagram();
        updateActions();
        const requestData = () => {
            if (!state) input("ready", Date.now());
        };
        $(document).on("shiny:connected", () => setTimeout(requestData, 250));
        if (Shiny.shinyapp?.isConnected()) setTimeout(requestData, 250);
        window.setInterval(() => {
            if (Shiny.shinyapp?.isConnected()) requestData();
        }, 2000);
    }

    function connectPanelToggle(buttonName, panelName, label) {
        const button = el(buttonName);
        const panel = el(panelName);
        button.addEventListener("click", () => {
            const expanded = panel.hidden;
            panel.hidden = !expanded;
            const action = (expanded ? "Collapse " : "Expand ") + label;
            button.textContent = expanded ? "▾" : "▸";
            button.title = action;
            button.setAttribute("aria-label", action);
            button.setAttribute("aria-expanded", String(expanded));
        });
    }

    document.addEventListener("DOMContentLoaded", connect, {once: true});
})();
