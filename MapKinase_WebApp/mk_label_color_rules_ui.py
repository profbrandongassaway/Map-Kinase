"""Settings tab: the "Label colors" block under the node gradient (docs/label_color_thresholds_plan.md).

The block edits a draft; "Apply label colors" commits it to the hidden settings_label_color_rules_json
input and re-renders open pathways. The scale spans the node gradient's first and last values and
follows the gradient table live, before that gradient is applied.
"""
import json

from shiny import ui

from MapKinase_WebApp.mk_label_color_rules import MAX_LABEL_COLOR_RULES, default_label_color_rules

STYLES = """
.mk-label-rules { margin-top: 16px; padding-top: 14px; border-top: 1px dashed #d5dde7; }
.mk-label-rules fieldset { border: 0; margin: 0; padding: 0; min-width: 0; }
.mk-label-rules-head { display: flex; align-items: center; gap: 6px; font-weight: 700; margin-bottom: 2px; }
.mk-label-rules-intro { font-size: 13px; color: #53677d; margin: 0 0 10px; }
.mk-label-rules-scale { position: relative; height: 58px; margin: 0; user-select: none; touch-action: none; }
.mk-label-rules-track { position: absolute; left: 0; right: 0; top: 38px; height: 10px; border-radius: 999px;
    background: #e8edf3; box-shadow: inset 0 0 0 1px #cbd5e1; overflow: hidden; }
.mk-label-rules-region { position: absolute; top: 0; bottom: 0; box-shadow: inset 0 0 0 1px rgba(15, 23, 42, 0.35); }
.mk-label-rules-zero { position: absolute; top: 34px; width: 2px; height: 18px; margin-left: -1px; background: #64748b; border-radius: 1px; }
.mk-label-rules-tag { position: absolute; top: 0; transform: translateX(-50%); display: inline-flex; align-items: center; gap: 5px;
    height: 26px; padding: 0 8px; border: 1.5px solid #1757a0; border-radius: 999px; background: #fff; color: #142d48;
    font-size: 12px; font-weight: 700; white-space: nowrap; cursor: grab; box-shadow: 0 2px 6px rgba(15, 23, 42, 0.14); }
.mk-label-rules-tag::after { content: ""; position: absolute; left: 50%; bottom: -9px; width: 2px; height: 12px; margin-left: -1px; background: #1757a0; }
.mk-label-rules-tag:focus-visible { outline: 3px solid #1757a055; outline-offset: 2px; }
.mk-label-rules-tag.is-dragging { cursor: grabbing; z-index: 2; }
.mk-label-rules-dot { width: 12px; height: 12px; border-radius: 50%; box-shadow: inset 0 0 0 1px rgba(15, 23, 42, 0.45); }
.mk-label-rules-ticks { position: relative; height: 18px; font-size: 12px; color: #53677d; }
.mk-label-rules-ticks span { position: absolute; transform: translateX(-50%); }
.mk-label-rules-ticks span:first-child { transform: none; }
.mk-label-rules-ticks span:last-child { transform: translateX(-100%); }
.mk-label-rules-list { display: grid; gap: 6px; margin: 8px 0; }
.mk-label-rules-row { display: grid; grid-template-columns: auto auto 1fr auto; align-items: center; gap: 10px;
    padding: 6px 8px; border: 1px solid #e0e7ef; border-radius: 10px; background: #f8fbff; }
.mk-label-rules-sample { display: grid; place-items: center; width: 54px; height: 22px; border: 1px solid #1f2937;
    font: 700 11px Arial, sans-serif; letter-spacing: .02em; }
.mk-label-rules-when { display: flex; align-items: center; gap: 6px; font-size: 13px; }
.mk-label-rules-when input { width: 76px; height: 30px; border: 1px solid #cbd5e1; border-radius: 8px; padding: 0 6px; font-size: 13px; }
.mk-label-rules-color { display: flex; align-items: center; gap: 6px; font-size: 13px; color: #334155; }
.mk-label-rules-color input { width: 44px; height: 30px; border: 1px solid #cbd5e1; border-radius: 8px; padding: 0; background: transparent; }
.mk-label-rules-empty { font-size: 13px; color: #667b90; margin: 6px 0; }
.mk-label-rules-applies { display: flex; flex-wrap: wrap; align-items: center; gap: 6px 16px; margin: 8px 0 0; font-size: 13px; }
.mk-label-rules-applies label { display: inline-flex; align-items: center; gap: 6px; margin: 0; font-weight: 400; }
.mk-label-rules-note { font-size: 12px; color: #8a5a00; margin-top: 6px; }
.mk-label-rules-note:empty { display: none; }
.mk-label-rules-pending { font-size: 12px; color: #667b90; }
.mk-label-rules-multi-note { font-size: 13px; color: #53677d; background: #f1f5fa; border-radius: 8px; padding: 6px 10px; margin-bottom: 8px; }
.mk-label-rules-option.is-locked { opacity: 0.45; cursor: help; }
"""

SCRIPT = """
(function () {
    if (window.mkLabelRulesScript) return;
    window.mkLabelRulesScript = true;
    const MAX_RULES = __MAX_RULES__;
    const STEP = 0.1;
    const state = { rules: [], protein: true, metabolite: true, min: -2, max: 2, nextId: 1, saved: '',
        comparisons: { protein: 0, metabolite: 0 } };
    const TYPE_NAMES = { protein: 'Protein', metabolite: 'Metabolite' };
    // In Multi-Comparison Mode, a node type whose dataset has several comparisons is split into one slice per
    // comparison, so its labels can't follow one threshold. A type with a single comparison stays one color.
    const lockedTypes = () => {
        const multi = el('settings_temporal_mode');
        if (!(multi && multi.checked)) return [];
        return ['protein', 'metabolite'].filter((kind) => state.comparisons[kind] > 1);
    };
    const el = (id) => document.getElementById(id);
    const round = (value) => Math.round(value * 10) / 10;
    const signedText = (value) => (value < 0 ? '\\u2212' + Math.abs(value) : String(value));
    const gradientRows = () => Array.from(document.querySelectorAll('#settings_gradient_table_editor tr.mk-gradient-row'))
        .map((row) => {
            const text = String(row.querySelector('input.mk-grad-value')?.value || '').trim();
            return { value: text ? Number(text) : NaN, color: row.querySelector('input.mk-grad-color')?.value };
        })
        .filter((row) => Number.isFinite(row.value) && /^#[0-9a-fA-F]{6}$/.test(row.color || ''))
        .sort((a, b) => a.value - b.value);
    const hexToRgb = (hex) => [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16));
    // The node color at a value, interpolated like the gradient preview.
    const gradientColorAt = (value) => {
        const rows = gradientRows();
        if (rows.length < 2) return '#ffffff';
        if (value <= rows[0].value) return rows[0].color;
        if (value >= rows[rows.length - 1].value) return rows[rows.length - 1].color;
        for (let i = 0; i < rows.length - 1; i += 1) {
            const left = rows[i], right = rows[i + 1];
            if (value < left.value || value > right.value) continue;
            const t = right.value === left.value ? 1 : (value - left.value) / (right.value - left.value);
            const a = hexToRgb(left.color), b = hexToRgb(right.color);
            return 'rgb(' + a.map((c, k) => Math.round((1 - t) * c + t * b[k])).join(',') + ')';
        }
        return rows[rows.length - 1].color;
    };
    const config = () => ({
        rules: state.rules.slice().sort((a, b) => a.value - b.value).map((rule) => ({ value: rule.value, color: rule.color })),
        protein: state.protein, metabolite: state.metabolite,
    });
    // Keep a value inside the scale, off 0, and off the other tags' values.
    const settle = (rule, value, direction) => {
        let next = Math.min(state.max, Math.max(state.min, round(value)));
        if (Math.abs(next) < STEP) next = (direction || Math.sign(rule.value) || -1) < 0 ? -STEP : STEP;
        const taken = new Set(state.rules.filter((other) => other !== rule).map((other) => other.value));
        const outward = next < 0 ? -STEP : STEP;
        while (taken.has(next) && Math.abs(next + outward) <= Math.max(Math.abs(state.min), Math.abs(state.max))) next = round(next + outward);
        if (next < state.min || next > state.max) next = Math.min(state.max, Math.max(state.min, next));
        return next;
    };
    const percent = (value) => ((value - state.min) / ((state.max - state.min) || 1)) * 100;
    const readRange = () => {
        const rows = gradientRows();
        const min = rows.length >= 2 ? rows[0].value : -2;
        const max = rows.length >= 2 ? rows[rows.length - 1].value : 2;
        const changed = min !== state.min || max !== state.max;
        state.min = min; state.max = max;
        let moved = false;
        state.rules.forEach((rule) => {
            const next = Math.min(max, Math.max(min, rule.value));
            if (next !== rule.value) { rule.value = next; moved = true; }
        });
        // A side the gradient no longer has cannot keep its thresholds.
        const before = state.rules.length;
        state.rules = state.rules.filter((rule) => rule.value !== 0);
        const note = el('mk_label_rules_note');
        if (note && (moved || before !== state.rules.length)) note.textContent = 'Thresholds outside the gradient range were moved to its ends.';
        else if (note && changed) note.textContent = '';
    };
    const render = () => {
        const root = el('mk_label_rules');
        if (!root) return;
        readRange();
        const scale = el('mk_label_rules_scale');
        const list = el('mk_label_rules_list');
        const sorted = state.rules.slice().sort((a, b) => a.value - b.value);
        scale.querySelectorAll('.mk-label-rules-tag, .mk-label-rules-region, .mk-label-rules-zero').forEach((node) => node.remove());
        const track = scale.querySelector('.mk-label-rules-track');
        if (state.min < 0 && state.max > 0) {
            const zero = document.createElement('div');
            zero.className = 'mk-label-rules-zero';
            zero.style.left = percent(0) + '%';
            scale.appendChild(zero);
        }
        // Shade from each tag outward; the more extreme tag is drawn last so it shows on top.
        const byReach = sorted.slice().sort((a, b) => Math.abs(a.value) - Math.abs(b.value));
        byReach.forEach((rule) => {
            const region = document.createElement('div');
            region.className = 'mk-label-rules-region';
            const left = rule.value < 0 ? 0 : percent(rule.value);
            const right = rule.value < 0 ? percent(rule.value) : 100;
            region.style.left = left + '%';
            region.style.width = Math.max(0, right - left) + '%';
            region.style.background = rule.color;
            track.appendChild(region);
        });
        sorted.forEach((rule) => {
            const tag = document.createElement('button');
            tag.type = 'button';
            tag.className = 'mk-label-rules-tag';
            tag.dataset.ruleId = rule.id;
            tag.style.left = percent(rule.value) + '%';
            tag.setAttribute('role', 'slider');
            tag.setAttribute('aria-valuemin', String(state.min));
            tag.setAttribute('aria-valuemax', String(state.max));
            tag.setAttribute('aria-valuenow', String(rule.value));
            const words = (rule.value < 0 ? signedText(rule.value) + ' and below' : rule.value + ' and above');
            tag.setAttribute('aria-valuetext', words);
            tag.setAttribute('aria-label', 'Label color threshold');
            tag.title = 'Drag, or use the arrow keys (Shift for steps of 1). Delete removes it.';
            const dot = document.createElement('span');
            dot.className = 'mk-label-rules-dot';
            dot.style.background = rule.color;
            tag.append(dot, document.createTextNode((rule.value < 0 ? '\\u2264 ' : '\\u2265 ') + signedText(rule.value)));
            scale.appendChild(tag);
        });
        const ticks = el('mk_label_rules_ticks');
        ticks.replaceChildren(...[state.min, ...(state.min < 0 && state.max > 0 ? [0] : []), state.max].map((value) => {
            const tick = document.createElement('span');
            tick.style.left = percent(value) + '%';
            tick.textContent = signedText(value);
            return tick;
        }));
        list.replaceChildren(...sorted.map((rule) => {
            const row = document.createElement('div');
            row.className = 'mk-label-rules-row';
            row.dataset.ruleId = rule.id;
            const sample = document.createElement('span');
            sample.className = 'mk-label-rules-sample';
            sample.style.background = gradientColorAt(rule.value);
            sample.style.color = rule.color;
            sample.textContent = 'GENE';
            sample.title = 'A node at ' + signedText(rule.value) + ' with its new label color';
            const when = document.createElement('label');
            when.className = 'mk-label-rules-when';
            const input = document.createElement('input');
            input.type = 'number';
            input.step = String(STEP);
            input.min = String(state.min);
            input.max = String(state.max);
            input.value = String(rule.value);
            input.className = 'mk-label-rules-value';
            input.setAttribute('aria-label', 'Threshold value');
            when.append('Fold change ' + (rule.value < 0 ? '\\u2264' : '\\u2265'), input);
            const color = document.createElement('label');
            color.className = 'mk-label-rules-color';
            const picker = document.createElement('input');
            picker.type = 'color';
            picker.value = rule.color;
            picker.className = 'mk-label-rules-picker';
            picker.setAttribute('aria-label', 'Label color');
            color.append('Label color', picker);
            const remove = document.createElement('button');
            remove.type = 'button';
            remove.className = 'mk-grad-remove mk-label-rules-remove';
            remove.setAttribute('aria-label', 'Remove threshold');
            remove.title = 'Remove threshold';
            remove.textContent = '\\u00d7';
            row.append(sample, when, color, remove);
            return row;
        }));
        el('mk_label_rules_empty').hidden = sorted.length > 0;
        const add = el('mk_label_rules_add');
        add.disabled = sorted.length >= MAX_RULES || !(state.min < 0 || state.max > 0);
        add.title = sorted.length >= MAX_RULES ? 'Up to ' + MAX_RULES + ' thresholds.' : '';
        el('mk_label_rules_protein').checked = state.protein;
        el('mk_label_rules_metabolite').checked = state.metabolite;
        const locked = lockedTypes();
        el('mk_label_rules_none').hidden = ['protein', 'metabolite'].some((kind) => state[kind] && !locked.includes(kind));
        el('mk_label_rules_pending').hidden = JSON.stringify(config()) === state.saved;
    };
    const load = () => {
        let saved = null;
        try { saved = JSON.parse(el('settings_label_color_rules_json')?.value || 'null'); } catch (err) { saved = null; }
        saved = saved && typeof saved === 'object' ? saved : {};
        state.rules = (Array.isArray(saved.rules) ? saved.rules : []).map((rule) => ({ id: state.nextId++, value: Number(rule.value), color: String(rule.color || '#ffffff') }))
            .filter((rule) => Number.isFinite(rule.value) && rule.value !== 0);
        state.protein = saved.protein !== false;
        state.metabolite = saved.metabolite !== false;
        state.saved = JSON.stringify(config());
        render();
    };
    const ruleById = (id) => state.rules.find((rule) => String(rule.id) === String(id));
    const syncDisabled = () => {
        const root = el('mk_label_rules');
        const multi = el('settings_temporal_mode');
        if (!root) return;
        // Lock the type whose data is split by comparison. Its saved choice is kept for when the mode is off.
        const locked = lockedTypes();
        ['protein', 'metabolite'].forEach((kind) => {
            const box = el('mk_label_rules_' + kind);
            const option = box.closest('label');
            const isLocked = locked.includes(kind);
            box.disabled = isLocked;
            option.classList.toggle('is-locked', isLocked);
            // A disabled checkbox gets no hover events, so the explanation goes on its label.
            if (isLocked) option.title = TYPE_NAMES[kind] + " label colors don't work in Multi-Comparison Mode for this data: the "
                + kind + ' data has ' + state.comparisons[kind] + ' comparisons, so its nodes are split into one slice per comparison. '
                + 'Turn the mode off to use them; your choice is kept.';
            else option.removeAttribute('title');
        });
        const note = el('mk_label_rules_multi_note');
        note.hidden = !locked.length;
        note.textContent = locked.length === 2
            ? 'Multi-Comparison Mode is on and both the protein and metabolite data have several comparisons, so labels '
              + 'keep their usual color until the mode is off.'
            : locked.length
                ? 'Multi-Comparison Mode is on: ' + TYPE_NAMES[locked[0]].toLowerCase() + ' labels keep their usual color because their data '
                  + 'has several comparisons. ' + TYPE_NAMES[locked[0] === 'protein' ? 'metabolite' : 'protein']
                  + ' labels still change, because that data has a single comparison and is drawn in one color.'
                : '';
        render();
    };
    const addRule = () => {
        if (state.rules.length >= MAX_RULES) return;
        const hasNegative = state.rules.some((rule) => rule.value < 0);
        const hasPositive = state.rules.some((rule) => rule.value > 0);
        let value;
        if (!hasNegative && state.min < 0) value = state.min * 0.8;
        else if (!hasPositive && state.max > 0) value = state.max * 0.8;
        else value = state.min < 0 ? state.min * 0.5 : state.max * 0.5;
        const rule = { id: state.nextId++, value: 0, color: '#ffffff' };
        state.rules.push(rule);
        rule.value = settle(rule, value, Math.sign(value));
        render();
        document.querySelector('.mk-label-rules-tag[data-rule-id="' + rule.id + '"]')?.focus();
    };
    const setValue = (rule, value, direction) => {
        rule.value = settle(rule, value, direction);
        render();
        document.querySelector('.mk-label-rules-tag[data-rule-id="' + rule.id + '"]')?.focus();
    };
    let drag = null;
    document.addEventListener('pointerdown', (event) => {
        const tag = event.target.closest && event.target.closest('#mk_label_rules .mk-label-rules-tag');
        if (!tag || event.button !== 0) return;
        const rule = ruleById(tag.dataset.ruleId);
        if (!rule) return;
        drag = { rule, scale: el('mk_label_rules_scale') };
        tag.classList.add('is-dragging');
        tag.setPointerCapture(event.pointerId);
        event.preventDefault();
        tag.focus();
    });
    document.addEventListener('pointermove', (event) => {
        if (!drag) return;
        const box = drag.scale.getBoundingClientRect();
        const ratio = Math.min(1, Math.max(0, (event.clientX - box.left) / (box.width || 1)));
        const raw = state.min + ratio * (state.max - state.min);
        const next = settle(drag.rule, raw, Math.sign(raw) || Math.sign(drag.rule.value));
        if (next === drag.rule.value) return;
        drag.rule.value = next;
        render();
        const tag = document.querySelector('.mk-label-rules-tag[data-rule-id="' + drag.rule.id + '"]');
        if (tag) { tag.classList.add('is-dragging'); tag.setPointerCapture(event.pointerId); tag.focus(); }
    });
    const endDrag = () => {
        if (!drag) return;
        document.querySelectorAll('.mk-label-rules-tag.is-dragging').forEach((tag) => tag.classList.remove('is-dragging'));
        drag = null;
    };
    document.addEventListener('pointerup', endDrag);
    document.addEventListener('pointercancel', endDrag);
    document.addEventListener('keydown', (event) => {
        const tag = event.target.closest && event.target.closest('#mk_label_rules .mk-label-rules-tag');
        if (!tag) return;
        const rule = ruleById(tag.dataset.ruleId);
        if (!rule) return;
        const step = event.shiftKey ? 1 : STEP;
        if (event.key === 'ArrowLeft' || event.key === 'ArrowDown') setValue(rule, rule.value - step, -1);
        else if (event.key === 'ArrowRight' || event.key === 'ArrowUp') setValue(rule, rule.value + step, 1);
        else if (event.key === 'Home') setValue(rule, state.min, -1);
        else if (event.key === 'End') setValue(rule, state.max, 1);
        else if (event.key === 'Delete' || event.key === 'Backspace') {
            state.rules = state.rules.filter((other) => other !== rule);
            render();
            el('mk_label_rules_add')?.focus();
        } else return;
        event.preventDefault();
    });
    document.addEventListener('click', (event) => {
        const target = event.target;
        if (!target.closest) return;
        if (target.closest('#mk_label_rules_add')) { addRule(); return; }
        const remove = target.closest('#mk_label_rules .mk-label-rules-remove');
        if (remove) {
            const row = remove.closest('.mk-label-rules-row');
            state.rules = state.rules.filter((rule) => String(rule.id) !== String(row && row.dataset.ruleId));
            render();
            return;
        }
        if (target.closest('#settings_apply_label_colors')) {
            const payload = config();
            const saved = el('settings_label_color_rules_json');
            if (saved) { saved.value = JSON.stringify(payload); saved.dispatchEvent(new Event('change', { bubbles: true })); }
            state.saved = JSON.stringify(payload);
            render();
            if (window.Shiny && typeof window.Shiny.setInputValue === 'function') {
                window.Shiny.setInputValue('settings_apply_label_colors', { config: payload, ts: Date.now() }, { priority: 'event' });
            }
        }
    });
    document.addEventListener('change', (event) => {
        const target = event.target;
        if (!target || !target.closest) return;
        if (target.id === 'settings_temporal_mode') { syncDisabled(); return; }
        if (target.id === 'mk_label_rules_protein') { state.protein = target.checked; render(); return; }
        if (target.id === 'mk_label_rules_metabolite') { state.metabolite = target.checked; render(); return; }
        const row = target.closest('#mk_label_rules .mk-label-rules-row');
        const rule = row && ruleById(row.dataset.ruleId);
        if (!rule) return;
        if (target.classList.contains('mk-label-rules-value')) {
            const value = Number(target.value);
            if (Number.isFinite(value)) rule.value = settle(rule, value, Math.sign(value) || Math.sign(rule.value));
            render();
        } else if (target.classList.contains('mk-label-rules-picker') && /^#[0-9a-fA-F]{6}$/.test(target.value)) {
            rule.color = target.value.toLowerCase();
            render();
        }
    });
    // Live color preview while a picker is open.
    document.addEventListener('input', (event) => {
        const target = event.target;
        if (!target || !target.classList || !target.classList.contains('mk-label-rules-picker')) return;
        const row = target.closest('.mk-label-rules-row');
        const rule = row && ruleById(row.dataset.ruleId);
        if (!rule || !/^#[0-9a-fA-F]{6}$/.test(target.value)) return;
        rule.color = target.value.toLowerCase();
        row.querySelector('.mk-label-rules-sample').style.color = rule.color;
    });
    // The gradient preview re-draws whenever the gradient table changes; follow it.
    const watchGradient = () => {
        const preview = el('settings_gradient_preview');
        if (!preview || preview.dataset.mkLabelRulesWatch) return !!preview;
        preview.dataset.mkLabelRulesWatch = '1';
        new MutationObserver(() => render()).observe(preview, { childList: true, subtree: true, attributes: true, attributeFilter: ['style'] });
        return true;
    };
    const start = () => {
        if (!el('mk_label_rules') || !el('settings_label_color_rules_json')) return false;
        load();
        syncDisabled();
        watchGradient();
        return true;
    };
    const retry = (attempt) => { if (!start() && attempt < 40) setTimeout(() => retry(attempt + 1), 250); };
    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', () => retry(0));
    else retry(0);
    const listen = () => {
        if (!window.Shiny || !window.Shiny.addCustomMessageHandler || window.mkLabelRulesCountsListening) return;
        window.mkLabelRulesCountsListening = true;
        window.Shiny.addCustomMessageHandler('mk_label_rules_comparisons', (message) => {
            state.comparisons = { protein: Number(message && message.protein) || 0, metabolite: Number(message && message.metabolite) || 0 };
            syncDisabled();
        });
    };
    listen();
    if (window.jQuery) window.jQuery(document).on('shiny:connected', () => { listen(); syncDisabled(); watchGradient(); render(); });
})();
""".replace("__MAX_RULES__", str(MAX_LABEL_COLOR_RULES))


def label_color_rules_section():
    """The block itself, placed right under the node gradient preview."""
    return ui.div(
        {"id": "mk_label_rules", "class": "mk-label-rules"},
        ui.tags.style(STYLES),
        ui.div(
            {"class": "mk-label-rules-head"},
            "Label colors",
            ui.tags.span(
                {"class": "mk-inline-help-wrap"},
                ui.tags.span(
                    {
                        "class": "mk-inline-help",
                        "aria-label": "Label colors help",
                        "tabindex": "0",
                        "data-help-tooltip-html": (
                            "Changes a node label's color when its fold change passes a threshold, so labels stay readable on dark fills. "
                            "A threshold below 0 applies at that value and below; above 0, at that value and above. "
                            "When several match, the most extreme one wins.<br/><br/>"
                            "Applies to protein labels and to WikiPathways metabolite labels inside their node. "
                            "In Multi-Comparison Mode, only a node type whose data has a single comparison changes, because the other is split into slices. "
                            "In Static Significance, only significant nodes change. Turning on Fixed color for a label "
                            "in a pathway's More options overrides these colors for that node type."
                        ),
                    },
                    "i",
                ),
            ),
        ),
        ui.p({"class": "mk-label-rules-intro"}, "Change a label's color when its fold change passes a value. Drag a tag along the scale, which matches the gradient above."),
        ui.div({"id": "mk_label_rules_multi_note", "class": "mk-label-rules-multi-note", "role": "status", "hidden": ""}),
        ui.tags.fieldset(
            ui.tags.legend({"class": "visually-hidden"}, "Label color thresholds"),
            ui.div(
                {"id": "mk_label_rules_scale", "class": "mk-label-rules-scale"},
                ui.div({"class": "mk-label-rules-track"}),
            ),
            ui.div({"id": "mk_label_rules_ticks", "class": "mk-label-rules-ticks", "aria-hidden": "true"}),
            ui.p({"id": "mk_label_rules_empty", "class": "mk-label-rules-empty"}, "No thresholds yet. Labels keep their normal color."),
            ui.div({"id": "mk_label_rules_list", "class": "mk-label-rules-list"}),
            ui.tags.button({"id": "mk_label_rules_add", "type": "button", "class": "btn btn-outline-primary"}, "+ Add threshold"),
            ui.div(
                {"class": "mk-label-rules-applies"},
                ui.tags.strong("Applies to:"),
                ui.tags.label({"class": "mk-label-rules-option"},
                             ui.tags.input({"type": "checkbox", "id": "mk_label_rules_protein", "checked": ""}), "Protein labels"),
                ui.tags.label({"class": "mk-label-rules-option"},
                             ui.tags.input({"type": "checkbox", "id": "mk_label_rules_metabolite", "checked": ""}), "Metabolite labels (WikiPathways)"),
            ),
            ui.div({"id": "mk_label_rules_none", "class": "mk-label-rules-note", "hidden": ""},
                   "No label types are selected, so the thresholds have no effect."),
            ui.div({"id": "mk_label_rules_note", "class": "mk-label-rules-note", "role": "status"}),
            ui.div(
                ui.span({"id": "mk_label_rules_pending", "class": "mk-label-rules-pending", "hidden": ""}, "Not applied yet"),
                ui.span("✓", id="settings_apply_label_colors_success", class_="gradient-apply-success",
                        **{"aria-label": "Label colors applied", "aria-hidden": "true"}),
                ui.tags.button({"id": "settings_apply_label_colors", "type": "button", "class": "btn btn-success"}, "Apply label colors"),
                class_="gradient-apply-actions",
            ),
        ),
        ui.div(
            {"style": "display:none;"},
            ui.input_text("settings_label_color_rules_json", None, value=json.dumps(default_label_color_rules(), separators=(",", ":"))),
        ),
        ui.tags.script(SCRIPT),
    )
