window.mkComparisonDividers ??= (() => {
    const defaults = {enabled: true, width: 1, color: '#c2c2c2', opacity: 100};
    const format = 'map-kinase-comparison-dividers';
    const marker = 'data-comparison-segments';
    const selector = `[${marker}]`;
    const geometry = ['x', 'y', 'width', 'height', 'cx', 'cy', 'r', 'rx', 'ry', 'points', 'd', 'transform'];
    const ns = 'http://www.w3.org/2000/svg';
    let applied = {...defaults};
    let sequence = 0;

    const svg = name => document.createElementNS(ns, name);

    function watch(root) {
        if (!root) return;
        const overlays = new Map();
        let settings = {...defaults};

        function sync(body) {
            const count = Number(body.getAttribute(marker));
            let divider = overlays.get(body);
            if (!root.contains(body) || count < 2) {
                divider?.group.remove();
                overlays.delete(body);
                return;
            }
            if (!divider) {
                const id = `mk-comparison-divider-${++sequence}`;
                const group = svg('g');
                group.setAttribute('data-role', 'comparison-dividers');
                group.setAttribute('pointer-events', 'none');
                const defs = svg('defs');
                const clip = svg('clipPath');
                clip.setAttribute('id', id);
                const silhouette = svg(body.localName);
                clip.append(silhouette);
                defs.append(clip);
                const path = svg('path');
                path.setAttribute('fill', 'none');
                path.setAttribute('clip-path', `url(#${id})`);
                group.append(defs, path);
                divider = {group, silhouette, path};
                overlays.set(body, divider);
            }
            const {group, silhouette, path} = divider;
            if (group.nextSibling !== body) body.before(group);
            group.style.display = body.style.display || body.getAttribute('display') || '';
            for (const name of geometry) {
                const value = body.getAttribute(name);
                if (value !== null) silhouette.setAttribute(name, value);
                else if (silhouette.hasAttribute(name)) silhouette.removeAttribute(name);
            }
            const {x, y, width, height} = body.getBBox();
            const lines = [];
            for (let i = 1; i < count; i++) {
                const boundary = x + width * i / count;
                lines.push(`M${boundary} ${y}V${y + height}`);
            }
            path.setAttribute('d', lines.join(' '));
            path.setAttribute('stroke', settings.color);
            path.setAttribute('stroke-width', settings.width);
            path.setAttribute('stroke-opacity', settings.opacity / 100);
        }

        function collect(node, bodies) {
            if (node.nodeType !== Node.ELEMENT_NODE || node.matches('[data-role="comparison-dividers"]')) return;
            if (node.matches(selector)) bodies.add(node);
            node.querySelectorAll(selector).forEach(body => bodies.add(body));
        }

        const observer = new MutationObserver(records => {
            const bodies = new Set();
            for (const record of records) {
                if (record.type === 'attributes') {
                    const target = record.target;
                    if (target.matches(selector) || overlays.has(target)) bodies.add(target);
                } else {
                    record.addedNodes.forEach(node => collect(node, bodies));
                    record.removedNodes.forEach(node => collect(node, bodies));
                }
            }
            bodies.forEach(sync);
        });
        // An inactive viewer tab has no SVG layout until it is shown again.
        const resizeObserver = new ResizeObserver(() => {
            if (root.getClientRects().length) root.querySelectorAll(selector).forEach(sync);
        });

        root.mkSetComparisonDividers = next => {
            settings = next;
            observer.disconnect();
            resizeObserver.disconnect();
            if (settings.enabled) {
                root.querySelectorAll(selector).forEach(sync);
                observer.observe(root, {subtree: true, childList: true, attributes: true,
                    attributeFilter: [...geometry, marker, 'style', 'display']});
                resizeObserver.observe(root);
            } else {
                for (const {group} of overlays.values()) group.remove();
                overlays.clear();
            }
        };
        root.setAttribute('data-comparison-viewer', '');
        root.mkSetComparisonDividers(applied);
    }

    function bindSettings(card) {
        const fields = Object.fromEntries([...card.querySelectorAll('[data-divider-field]')]
            .map(input => [input.dataset.dividerField, input]));
        const preview = card.querySelector('[data-divider-preview]');
        const status = card.querySelector('[role="status"]');

        const draft = () => ({enabled: fields.enabled.checked, width: fields.width.valueAsNumber,
            color: fields.color.value, opacity: fields.opacity.valueAsNumber});
        const applyPreview = settings => preview.contentDocument?.querySelector('[data-comparison-viewer]')?.mkSetComparisonDividers(settings);
        preview.addEventListener('mk-preview-ready', () => applyPreview(draft()));
        function refreshPreview() {
            const settings = draft();
            card.querySelector('[data-divider-value="width"]').textContent = `${settings.width} px`;
            card.querySelector('[data-divider-value="opacity"]').textContent = `${settings.opacity}%`;
            applyPreview(settings);
            status.textContent = '';
        }
        function loadDraft(settings) {
            fields.enabled.checked = settings.enabled;
            fields.width.value = settings.width;
            fields.color.value = settings.color;
            fields.opacity.value = settings.opacity;
            refreshPreview();
        }

        Object.values(fields).forEach(input => input.addEventListener('input', refreshPreview));
        card.querySelector('[data-divider-apply]').addEventListener('click', () => {
            applied = draft();
            document.querySelectorAll('[data-comparison-viewer]').forEach(root => root.mkSetComparisonDividers(applied));
            status.textContent = 'Applied to viewers.';
        });
        const upload = card.querySelector('[data-divider-upload]');
        card.querySelector('[data-divider-restore]').addEventListener('click', () => upload.click());
        upload.addEventListener('change', async () => {
            const file = upload.files[0];
            upload.value = '';
            if (!file) return;
            try {
                if (file.size > 4096) throw new Error('Settings file is larger than 4 KiB.');
                const saved = JSON.parse(await file.text());
                const values = saved?.settings;
                if (saved?.format !== format || saved.version !== 1 || !values || Array.isArray(values) || typeof values !== 'object') {
                    throw new Error('Choose a comparison divider settings file.');
                }
                const settings = {...defaults, ...values};
                if (typeof settings.enabled !== 'boolean' || !Number.isFinite(settings.width) || settings.width < 0.5 || settings.width > 4 ||
                    typeof settings.color !== 'string' || !/^#[0-9a-f]{6}$/i.test(settings.color) ||
                    !Number.isFinite(settings.opacity) || settings.opacity < 0 || settings.opacity > 100) {
                    throw new Error('The file contains invalid divider settings.');
                }
                loadDraft(settings);
                status.textContent = 'Settings restored to preview. Apply to update viewers.';
            } catch (error) {
                status.textContent = error instanceof SyntaxError ? 'The settings file is invalid JSON.' : error.message;
            }
        });
        loadDraft(applied);
    }

    return {watch, bindSettings};
})();
