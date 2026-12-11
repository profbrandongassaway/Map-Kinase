// Download Diagram window: citations, a cropped preview of the whole diagram, and the download buttons.
// Viewers register export sources in window.__mkExportSourceMap (m3_svg_viewer.py, m7_cst_viewer.py):
//   {svg, isLive(), prepare(), getBounds() -> {page, content, view}, buildSvg({crop, includeTooltips}) -> {text, width, height}}
// Files are written by window.mkExportPipeline.exportSerializedSvg (m5_main_ui.py SVG_DOWNLOAD_SCRIPT).
(function () {
  if (window.mkExportStudio) return;

  const MIN_SIZE = 50;          // smallest crop, diagram units
  const SNAP_PX = 8;            // edges snap to the page and objects within this many screen pixels
  const DEFAULT_PADDING = 20;   // space kept around objects that sit outside the page
  const MAX_RASTER = {pdf: 24000000, other: 48000000};  // same pixel caps as the file writer
  const ASPECTS = [
    ['free', 'Free', 0], ['1:1', '1 : 1', 1], ['4:3', '4 : 3', 4 / 3], ['3:2', '3 : 2', 3 / 2],
    ['16:9', '16 : 9', 16 / 9], ['letter', 'US Letter', 11 / 8.5], ['a4', 'A4', 297 / 210],
  ];
  const PRESETS = [
    ['diagram', 'Diagram + objects'], ['page', 'Diagram page only'], ['objects', 'Objects only'],
    ['view', 'Current view'], ['custom', 'Custom'],
  ];
  const FORMATS = [
    ['svg', 'SVG', 'Editable vector. Opens in PowerPoint, Word, Illustrator and Inkscape.'],
    ['svgprint', 'SVG Print', 'Vector with text turned into outlines, for printing and journals.'],
    ['pdf', 'PDF', 'One-page PDF at the chosen resolution.'],
    ['png', 'PNG', 'Image at the chosen resolution. Can have a transparent background.'],
    ['jpeg', 'JPEG', 'Compressed image at the chosen resolution.'],
  ];
  const HANDLES = ['nw', 'n', 'ne', 'e', 'se', 's', 'sw', 'w'];
  const CUSTOM_EXPORT_HELP = '<strong>Export as Custom Pathway</strong><br/>'
    + 'Saves the diagram as an editable layout file (.json): its boxes, compounds, text, arrows and where they sit.<br/><br/>'
    + '<strong>Where to use it:</strong> open the file with <strong>Import Custom Pathway</strong> in the Figure Creation tab '
    + 'to keep editing it, or share it with someone who uses Map-Kinase.<br/><br/>'
    + 'It saves the whole diagram, not the crop or resolution chosen here, and it does not include your uploaded data.';
  // Version & settings stamp: small grey text in the lower-left corner of the export area.
  const STAMP_FONT = "Consolas, 'Courier New', monospace";
  const STAMP_COLOR = '#8C939D';
  const STAMP_CHAR = 0.6;    // monospace glyph width / font size, for wrapping
  const STAMP_LINE = 1.3;    // line height / font size
  const STAMP_HELP = 'Adds small grey text to the lower-left corner of the export area: the Map-Kinase version '
    + 'and the settings code of the current appearance (paste it into More > Settings code to reuse the look).';
  // The settings card's hidden Shiny button that starts the custom pathway export.
  const customExportButton = prefix => document.getElementById(prefix + '_export_custom_pathway');

  // Per viewer: the last crop and settings, kept until a different pathway is loaded there.
  const memory = {};
  let studio = null;

  const el = (tag, attrs, ...children) => {
    const node = document.createElement(tag);
    Object.entries(attrs || {}).forEach(([key, value]) => {
      if (value === undefined || value === null || value === false) return;
      if (key === 'class') node.className = value;
      else if (key === 'text') node.textContent = value;
      else node.setAttribute(key, value === true ? '' : String(value));
    });
    children.flat().forEach(child => { if (child !== null && child !== undefined) node.append(child); });
    return node;
  };
  const round = value => Math.round(value);
  const copyRect = rect => ({x: rect.x, y: rect.y, width: rect.width, height: rect.height});
  const validRect = rect => !!rect && [rect.x, rect.y, rect.width, rect.height].every(Number.isFinite) && rect.width > 0 && rect.height > 0;
  const union = (...rects) => {
    const list = rects.filter(validRect);
    if (!list.length) return null;
    const x0 = Math.min(...list.map(r => r.x)), y0 = Math.min(...list.map(r => r.y));
    const x1 = Math.max(...list.map(r => r.x + r.width)), y1 = Math.max(...list.map(r => r.y + r.height));
    return {x: x0, y: y0, width: x1 - x0, height: y1 - y0};
  };
  const grow = (rect, pad) => ({x: rect.x - pad, y: rect.y - pad, width: rect.width + 2 * pad, height: rect.height + 2 * pad});
  const safeName = value => String(value || '').trim().replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 120);

  // ---------- finding the diagram ----------
  const visible = node => !!node && node.getClientRects().length > 0;
  const viewerCardFor = trigger => trigger.closest('.pathway-viewer-card')
    || (trigger.closest('.tab-pane') || document).querySelector('.pathway-viewer-card');
  const sourceFor = (card, prefix) => {
    const map = window.__mkExportSourceMap || {};
    const shell = card && Array.from(card.querySelectorAll('.cst-viewer-shell[data-cst-viewer-key]')).find(visible);
    if (shell) {
      const cst = map['cst:' + shell.dataset.cstViewerKey];
      return cst && cst.isLive() ? cst : null;
    }
    const source = map[prefix];
    return source && source.isLive() && (!card || card.contains(source.svg)) ? source : null;
  };

  // ---------- crop maths ----------
  // Preset crops leave a thin band at the bottom for the version & settings stamp, so it does not
  // sit on the diagram (KEGG maps keep their own credit line in that corner).
  function presetRect(name) {
    const rect = basePresetRect(name);
    if (!studio.stamp) return rect;
    let grown = rect;
    for (let pass = 0; pass < 2; pass++) {  // the stamp's size depends on the crop: settle it twice
      const stamp = stampLayout(grown);
      if (!stamp) return rect;
      grown = {...rect, height: rect.height + stamp.lines.length * stamp.lineHeight + stamp.margin * 1.2};
    }
    return grown;
  }
  function basePresetRect(name) {
    const {bounds, padding} = studio;
    const page = bounds.page;
    const content = bounds.content || page;
    if (name === 'page') return copyRect(page);
    if (name === 'view' && validRect(bounds.view)) return copyRect(bounds.view);
    if (name === 'objects') return grow(content, padding);
    // Diagram + objects: the page, grown on each side something sticks out, plus padding there.
    // Anything within a unit of the page edge (stroke widths, rounding) counts as on the page.
    const slack = 1;
    let x0 = page.x, y0 = page.y, x1 = page.x + page.width, y1 = page.y + page.height;
    if (content.x < x0 - slack) x0 = content.x - padding;
    if (content.y < y0 - slack) y0 = content.y - padding;
    if (content.x + content.width > x1 + slack) x1 = content.x + content.width + padding;
    if (content.y + content.height > y1 + slack) y1 = content.y + content.height + padding;
    return {x: x0, y: y0, width: x1 - x0, height: y1 - y0};
  }
  // Grow the short side, around the centre, so the crop has this width:height ratio and loses nothing.
  function fitRatio(rect, ratio) {
    if (!ratio) return rect;
    const cx = rect.x + rect.width / 2, cy = rect.y + rect.height / 2;
    let width = rect.width, height = rect.height;
    if (width / height < ratio) width = height * ratio; else height = width / ratio;
    return {x: cx - width / 2, y: cy - height / 2, width, height};
  }
  // Aspect presets are landscape; follow the crop's current orientation.
  function orientedRatio(base, rect) {
    if (!base) return 0;
    return rect.height > rect.width && base !== 1 ? 1 / base : base;
  }
  function snapLines() {
    const {page, content} = studio.bounds;
    const xs = [page.x, page.x + page.width], ys = [page.y, page.y + page.height];
    if (validRect(content)) { xs.push(content.x, content.x + content.width); ys.push(content.y, content.y + content.height); }
    return {xs, ys};
  }
  const snapTo = (value, lines, tolerance) => {
    let best = value, distance = tolerance;
    lines.forEach(line => { const d = Math.abs(line - value); if (d <= distance) { distance = d; best = line; } });
    return best;
  };
  function resizeCrop(start, dir, ux, uy, keepRatio, noSnap) {
    const tolerance = noSnap ? 0 : SNAP_PX / studio.k;
    const {xs, ys} = snapLines();
    let x0 = start.x, y0 = start.y, x1 = start.x + start.width, y1 = start.y + start.height;
    if (dir.includes('w')) x0 = Math.min(snapTo(x0 + ux, xs, tolerance), x1 - MIN_SIZE);
    if (dir.includes('e')) x1 = Math.max(snapTo(x1 + ux, xs, tolerance), x0 + MIN_SIZE);
    if (dir.includes('n')) y0 = Math.min(snapTo(y0 + uy, ys, tolerance), y1 - MIN_SIZE);
    if (dir.includes('s')) y1 = Math.max(snapTo(y1 + uy, ys, tolerance), y0 + MIN_SIZE);
    const ratio = studio.lock ? studio.lockRatio : (keepRatio ? start.width / start.height : 0);
    if (ratio) {
      let width = x1 - x0, height = y1 - y0;
      if (dir.length === 2) {
        // Corner: follow whichever side moved more, anchored at the opposite corner.
        if (Math.abs(width / start.width - 1) >= Math.abs(height / start.height - 1)) height = width / ratio;
        else width = height * ratio;
        if (dir.includes('w')) x0 = x1 - width; else x1 = x0 + width;
        if (dir.includes('n')) y0 = y1 - height; else y1 = y0 + height;
      } else if (dir === 'e' || dir === 'w') {
        height = width / ratio;
        const cy = start.y + start.height / 2; y0 = cy - height / 2; y1 = cy + height / 2;
      } else {
        width = height * ratio;
        const cx = start.x + start.width / 2; x0 = cx - width / 2; x1 = cx + width / 2;
      }
    }
    return {x: x0, y: y0, width: x1 - x0, height: y1 - y0};
  }
  function moveCrop(start, ux, uy, noSnap) {
    const rect = {...start, x: start.x + ux, y: start.y + uy};
    if (noSnap) return rect;
    const tolerance = SNAP_PX / studio.k;
    const {xs, ys} = snapLines();
    const nudge = (edges, lines) => {
      let best = 0, distance = tolerance;
      edges.forEach(edge => lines.forEach(line => { const d = Math.abs(line - edge); if (d <= distance) { distance = d; best = line - edge; } }));
      return best;
    };
    rect.x += nudge([rect.x, rect.x + rect.width], xs);
    rect.y += nudge([rect.y, rect.y + rect.height], ys);
    return rect;
  }

  // ---------- version & settings stamp ----------
  // Font size, margin and lines for a crop `rect` (diagram units); null when the stamp is off.
  // Long codes wrap onto extra lines (pasting a code ignores line breaks).
  function stampLayout(rect) {
    if (!studio || !studio.stamp || !validRect(rect)) return null;
    const version = window.MAPKINASE_VERSION ? 'v' + window.MAPKINASE_VERSION : '';
    const head = ['Map-Kinase', version].filter(Boolean).join(' ');
    const code = studio.stampCode || '';
    const size = Math.max(3, Math.min(10, Math.min(rect.width, rect.height * 1.5) * 0.006));
    const margin = size * 0.9;
    const maxChars = Math.max(18, Math.floor((rect.width * 0.55) / (size * STAMP_CHAR)));
    const full = code ? `${head} · Settings ${code}` : head;
    let lines = [full];
    if (full.length > maxChars) {
      lines = [`${head} · Settings`];
      for (let index = 0; index < code.length; index += maxChars) lines.push(code.slice(index, index + maxChars));
    }
    return {size, margin, lines, lineHeight: size * STAMP_LINE};
  }
  // Append the stamp to an exported SVG document (text), at the bottom-left of its viewBox.
  function addStamp(text) {
    if (!studio || !studio.stamp || !text) return text;
    const doc = new DOMParser().parseFromString(text, 'image/svg+xml');
    const root = doc.documentElement;
    if (!root || root.nodeName.toLowerCase() !== 'svg' || doc.getElementsByTagName('parsererror').length) return text;
    const box = String(root.getAttribute('viewBox') || '').trim().split(/[\s,]+/).map(Number);
    const rect = box.length === 4 && box.every(Number.isFinite) && box[2] > 0 && box[3] > 0
      ? {x: box[0], y: box[1], width: box[2], height: box[3]} : studio.crop;
    const stamp = stampLayout(rect);
    if (!stamp) return text;
    const ns = 'http://www.w3.org/2000/svg';
    const group = doc.createElementNS(ns, 'g');
    group.setAttribute('data-mk-version-stamp', '1');
    group.setAttribute('pointer-events', 'none');
    const lastBaseline = rect.y + rect.height - stamp.margin - stamp.size * 0.22;
    stamp.lines.forEach((line, index) => {
      const node = doc.createElementNS(ns, 'text');
      node.setAttribute('x', String(rect.x + stamp.margin));
      node.setAttribute('y', String(lastBaseline - (stamp.lines.length - 1 - index) * stamp.lineHeight));
      node.setAttribute('font-family', STAMP_FONT);
      node.setAttribute('font-size', String(stamp.size));
      node.setAttribute('fill', STAMP_COLOR);
      node.textContent = line;
      group.appendChild(node);
    });
    root.appendChild(group);
    return new XMLSerializer().serializeToString(doc);
  }
  // Ask the server for the settings code of the appearance the viewer is drawing now.
  function requestStampCode(current) {
    if (!window.Shiny || !Shiny.setInputValue) return Promise.resolve('');
    if (!window.__mkAppearanceCodeHandler && Shiny.addCustomMessageHandler) {
      window.__mkAppearanceCodeHandler = true;  // shared with the More popup (m5_main_ui.py)
      Shiny.addCustomMessageHandler('mk_appearance_code', message => {
        document.dispatchEvent(new CustomEvent('mk-appearance-code', {detail: message}));
      });
    }
    let settings = {};
    try { settings = (current.source.getAppearance && current.source.getAppearance()) || {}; } catch (_) {}
    if (!Object.keys(settings).length) settings = (window.__mkAppearanceCommitted || {})[current.prefix] || {};
    const requestId = `es-${Date.now()}-${Math.random()}`;
    return new Promise(resolve => {
      const done = code => { clearTimeout(timer); document.removeEventListener('mk-appearance-code', onCode); resolve(code); };
      const onCode = evt => { const message = evt.detail || {}; if (message.requestId === requestId) done(message.error ? '' : String(message.code || '')); };
      const timer = setTimeout(() => done(''), 8000);
      document.addEventListener('mk-appearance-code', onCode);
      Shiny.setInputValue('viewer_appearance_encode',
        {prefix: current.prefix, settings, requestId, viewer: current.source.viewer || 'svg'}, {priority: 'event'});
    });
  }

  // ---------- drawing the preview ----------
  function fitPreview() {
    const stage = studio.refs.stage;
    const width = stage.clientWidth, height = stage.clientHeight;
    const area = studio.area;
    if (!width || !height || !area) return;
    studio.fitK = Math.min((width - 48) / area.width, (height - 64) / area.height);
    studio.k = studio.fitK;
    studio.tx = (width - area.width * studio.k) / 2;
    studio.ty = (height - area.height * studio.k) / 2;
    layout();
  }
  function zoomAt(factor, clientX, clientY) {
    const stage = studio.refs.stage.getBoundingClientRect();
    const px = clientX === undefined ? stage.width / 2 : clientX - stage.left;
    const py = clientY === undefined ? stage.height / 2 : clientY - stage.top;
    const next = Math.max(studio.fitK * 0.2, Math.min(studio.fitK * 12, studio.k * factor));
    studio.tx = px - (px - studio.tx) * (next / studio.k);
    studio.ty = py - (py - studio.ty) * (next / studio.k);
    studio.k = next;
    layout();
  }
  // Diagram units -> stage pixels.
  const toStage = rect => ({
    left: studio.tx + (rect.x - studio.area.x) * studio.k,
    top: studio.ty + (rect.y - studio.area.y) * studio.k,
    width: rect.width * studio.k,
    height: rect.height * studio.k,
  });
  const place = (node, rect) => {
    const box = toStage(rect);
    Object.assign(node.style, {left: box.left + 'px', top: box.top + 'px', width: box.width + 'px', height: box.height + 'px'});
  };
  function layout() {
    if (!studio || !studio.area) return;
    const {refs} = studio;
    place(refs.world, studio.area);
    place(refs.page, studio.bounds.page);
    place(refs.crop, studio.crop);
    // The stamp sits inside the crop box, so it moves and scales with it.
    const stamp = stampLayout(studio.crop);
    refs.stamp.hidden = !stamp;
    if (stamp) {
      refs.stamp.textContent = stamp.lines.join('\n');
      Object.assign(refs.stamp.style, {
        fontSize: stamp.size * studio.k + 'px',
        left: Math.max(0, stamp.margin * studio.k - 2) + 'px',
        bottom: Math.max(0, stamp.margin * studio.k - 2) + 'px',
      });
    }
    refs.size.textContent = `${round(studio.crop.width)} × ${round(studio.crop.height)}`;
    refs.zoom.textContent = Math.round((studio.k / studio.fitK) * 100) + '%';
  }

  // ---------- settings ----------
  function setPreset(name) {
    studio.preset = name;
    studio.refs.preset.value = name;
    studio.refs.padding.disabled = !(name === 'diagram' || name === 'objects');
  }
  function applyPreset(name) {
    let rect = presetRect(name);
    if (studio.lock) rect = fitRatio(rect, studio.lockRatio);
    studio.crop = rect;
    setPreset(name);
    syncInputs();
    layout();
    remember();
  }
  function syncInputs() {
    const {refs, crop} = studio;
    if (document.activeElement !== refs.width) refs.width.value = round(crop.width);
    if (document.activeElement !== refs.height) refs.height.value = round(crop.height);
    updateOutputInfo();
  }
  function setSize(width, height) {
    const crop = studio.crop;
    const cx = crop.x + crop.width / 2, cy = crop.y + crop.height / 2;
    width = Math.max(MIN_SIZE, width); height = Math.max(MIN_SIZE, height);
    studio.crop = {x: cx - width / 2, y: cy - height / 2, width, height};
    setPreset('custom');
    syncInputs();
    layout();
    remember();
  }
  function setLock(locked, ratio) {
    studio.lock = !!locked;
    studio.lockRatio = locked ? (ratio || studio.crop.width / studio.crop.height) : 0;
    studio.refs.lock.checked = studio.lock;
    if (!locked) { studio.aspect = 'free'; studio.refs.aspect.value = 'free'; }
  }
  function applyAspect(key) {
    studio.aspect = key;
    const base = (ASPECTS.find(([id]) => id === key) || [])[2] || 0;
    if (!base) { setLock(false); remember(); return; }
    const ratio = orientedRatio(base, studio.crop);
    setLock(true, ratio);
    studio.refs.aspect.value = key;
    studio.crop = fitRatio(studio.crop, ratio);
    setPreset('custom');
    syncInputs();
    layout();
    remember();
  }
  function outputPixels(format) {
    const scale = format === 'svg' || format === 'svgprint' ? 1 : studio.scale;
    let width = studio.crop.width * studio.unitPx * scale, height = studio.crop.height * studio.unitPx * scale;
    const cap = format === 'pdf' ? MAX_RASTER.pdf : MAX_RASTER.other;
    const capped = width * height > cap;
    if (capped) { const fit = Math.sqrt(cap / (width * height)); width *= fit; height *= fit; }
    return {width: Math.max(1, round(width)), height: Math.max(1, round(height)), capped};
  }
  function updateOutputInfo() {
    if (!studio) return;
    const png = outputPixels('png');
    studio.refs.pixels.textContent = `${png.width.toLocaleString()} × ${png.height.toLocaleString()} px`
      + (png.capped ? ' (lowered to stay under the size limit)' : '');
    studio.refs.pixels.classList.toggle('is-capped', png.capped);
  }
  function remember() {
    if (!studio) return;
    memory[studio.prefix] = {
      pathwayKey: studio.pathwayKey,
      crop: copyRect(studio.crop),
      preset: studio.preset,
      padding: studio.padding,
      lock: studio.lock,
      lockRatio: studio.lockRatio,
      aspect: studio.aspect,
      scale: studio.scale,
      transparent: studio.transparent,
      tooltips: studio.tooltips,
      stamp: studio.stamp,
      fileName: studio.refs.fileName.value,
    };
  }

  // ---------- pointer handling on the preview ----------
  function startDrag(evt, mode) {
    if (evt.button !== 0) return;
    evt.preventDefault();
    evt.stopPropagation();
    const start = {x: evt.clientX, y: evt.clientY, crop: copyRect(studio.crop), tx: studio.tx, ty: studio.ty};
    studio.refs.stage.classList.add(mode === 'pan' ? 'is-panning' : 'is-cropping');
    const move = moveEvt => {
      const dx = moveEvt.clientX - start.x, dy = moveEvt.clientY - start.y;
      if (mode === 'pan') { studio.tx = start.tx + dx; studio.ty = start.ty + dy; layout(); return; }
      const ux = dx / studio.k, uy = dy / studio.k;
      studio.crop = mode === 'move'
        ? moveCrop(start.crop, ux, uy, moveEvt.altKey)
        : resizeCrop(start.crop, mode, ux, uy, moveEvt.shiftKey, moveEvt.altKey);
      setPreset('custom');
      syncInputs();
      layout();
    };
    const end = () => {
      window.removeEventListener('pointermove', move);
      window.removeEventListener('pointerup', end);
      window.removeEventListener('pointercancel', end);
      studio?.refs.stage.classList.remove('is-panning', 'is-cropping');
      remember();
    };
    window.addEventListener('pointermove', move);
    window.addEventListener('pointerup', end);
    window.addEventListener('pointercancel', end);
  }

  // ---------- downloading ----------
  function download(format, button) {
    const pipeline = window.mkExportPipeline;
    if (!pipeline || studio.busy) return;
    const current = studio;
    const crop = copyRect(current.crop);
    const name = safeName(current.refs.fileName.value) || current.defaultName;
    current.busy = true;
    const locked = [...current.refs.formats, current.refs.custom].filter(Boolean);
    locked.forEach(btn => { btn.disabled = true; });
    button.classList.add('is-busy');
    setStatus('Preparing ' + button.dataset.label + '…');
    const finish = (error, message) => {
      if (studio !== current) return;
      current.busy = false;
      locked.forEach(btn => { btn.disabled = false; });
      button.classList.remove('is-busy');
      setStatus(message || (error ? 'The download failed. Check the browser console for details.' : button.dataset.label + ' downloaded as ' + name + '.'), !!error);
    };
    // The stamp needs the settings code: wait for it (it usually arrived while the window opened).
    Promise.resolve(current.stamp ? current.codeReady : null)
      .then(() => {
        if (studio !== current) return;
        const payload = current.source.buildSvg({crop, includeTooltips: current.tooltips});
        if (!payload || !payload.text) { finish(true, 'This diagram could not be exported. Try reloading the pathway.'); return; }
        payload.text = addStamp(payload.text);
        // payload.width is already crop width × units-to-pixels, so the resolution multiplies it directly.
        payload.rasterScale = current.scale;
        payload.transparent = current.transparent;
        return Promise.resolve(pipeline.exportSerializedSvg(payload, format, name)).then(() => finish());
      })
      .catch(err => { console.error('Download Diagram failed', err); finish(err || true); });
    remember();
  }
  function exportCustom() {
    const hidden = customExportButton(studio.prefix);
    if (!hidden || studio.busy) return;
    if (hidden.disabled) { setStatus('A custom pathway export is already being prepared.'); return; }
    const current = studio;
    const button = current.refs.custom;
    current.busy = true;
    [...current.refs.formats, button].forEach(btn => { btn.disabled = true; });
    button.classList.add('is-busy');
    setStatus('Preparing the custom pathway file…');
    let timer = 0;
    const observer = new MutationObserver(() => { if (!hidden.disabled) finish(); });
    function finish(timedOut) {
      observer.disconnect();
      clearTimeout(timer);
      if (studio !== current) return;
      current.busy = false;
      [...current.refs.formats, button].forEach(btn => { btn.disabled = false; });
      button.classList.remove('is-busy');
      setStatus(timedOut ? 'The custom pathway export is taking longer than usual; it will download when ready.'
        : 'Custom pathway file downloaded.', false);
    }
    hidden.click();  // the settings card's own script disables it until the server replies
    if (!hidden.disabled) { finish(); return; }
    observer.observe(hidden, {attributes: true, attributeFilter: ['disabled']});
    timer = setTimeout(() => finish(true), 60000);
  }
  function setStatus(text, isError) {
    studio.refs.status.textContent = text || '';
    studio.refs.status.classList.toggle('is-error', !!isError);
  }

  // ---------- building the window ----------
  function field(label, control, hint) {
    return el('label', {class: 'mk-es-field'}, el('span', {class: 'mk-es-field-label', text: label}), control,
      hint ? el('span', {class: 'mk-es-field-hint', text: hint}) : null);
  }
  function section(title, ...children) {
    return el('section', {class: 'mk-es-section'}, el('h3', {class: 'mk-es-section-title', text: title}), ...children);
  }
  function build(info, prefix) {
    const refs = {};
    refs.close = el('button', {type: 'button', class: 'mk-es-close', 'aria-label': 'Close Download Diagram', text: '×'});
    const subtitle = [info.title, info.id && info.id !== info.title ? info.id : '', ({cst: 'CST', kegg: 'KEGG', wikipathways: 'WikiPathways', phosphositeplus: 'PhosphoSitePlus'})[info.source]]
      .filter(Boolean).join(' · ');

    // Citations
    refs.citations = el('div', {class: 'mk-es-citations'});
    refs.copy = el('button', {type: 'button', class: 'btn btn-outline-primary btn-sm', text: 'Copy citations'});

    // Canvas
    refs.preset = el('select', {class: 'form-select form-select-sm', 'aria-label': 'Canvas preset'},
      PRESETS.map(([id, label]) => el('option', {value: id, text: label})));
    refs.width = el('input', {type: 'number', class: 'form-control form-control-sm', min: MIN_SIZE, step: 1, 'aria-label': 'Canvas width'});
    refs.height = el('input', {type: 'number', class: 'form-control form-control-sm', min: MIN_SIZE, step: 1, 'aria-label': 'Canvas height'});
    refs.lock = el('input', {type: 'checkbox', class: 'form-check-input'});
    refs.aspect = el('select', {class: 'form-select form-select-sm', 'aria-label': 'Aspect ratio'},
      ASPECTS.map(([id, label]) => el('option', {value: id, text: label})));
    refs.padding = el('input', {type: 'number', class: 'form-control form-control-sm', min: 0, step: 5, 'aria-label': 'Padding'});
    refs.reset = el('button', {type: 'button', class: 'btn btn-outline-secondary btn-sm', text: 'Reset'});

    // Output
    refs.fileName = el('input', {type: 'text', class: 'form-control form-control-sm', spellcheck: 'false', 'aria-label': 'File name'});
    refs.scale = el('select', {class: 'form-select form-select-sm', 'aria-label': 'Resolution'},
      [[1, '1× (screen)'], [2, '2×'], [4, '4× (default)'], [8, '8× (poster)']].map(([value, label]) => el('option', {value, text: label})));
    refs.pixels = el('span', {class: 'mk-es-pixels'});
    refs.white = el('input', {type: 'radio', class: 'form-check-input', name: 'mk-es-background', value: 'white'});
    refs.clear = el('input', {type: 'radio', class: 'form-check-input', name: 'mk-es-background', value: 'transparent'});
    refs.tooltips = el('input', {type: 'checkbox', class: 'form-check-input'});

    // Download buttons
    refs.formats = FORMATS.map(([format, label, tip]) => el('button', {
      type: 'button', class: 'btn btn-primary btn-sm mk-es-format', 'data-format': format, 'data-label': label, title: tip,
    }, el('span', {class: 'mk-es-format-label', text: label})));
    refs.status = el('div', {class: 'mk-es-status', role: 'status', 'aria-live': 'polite'});
    // Only the bookmarks that can export a custom pathway get the row.
    refs.custom = customExportButton(prefix) ? el('button', {
      type: 'button', class: 'btn btn-primary btn-sm mk-es-format mk-es-custom', 'data-label': 'Custom pathway',
    }, el('span', {class: 'mk-es-format-label', text: 'Export as Custom Pathway'})) : null;
    const customRow = refs.custom ? el('div', {class: 'mk-es-custom-row'}, refs.custom,
      el('span', {class: 'mk-inline-help', tabindex: '0', role: 'img', 'aria-label': 'What Export as Custom Pathway does',
        'data-help-tooltip-html': CUSTOM_EXPORT_HELP, text: 'i'})) : null;

    const side = el('aside', {class: 'mk-es-side'},
      section('Citations & permissions',
        el('p', {class: 'mk-es-note', text: 'Please cite the pathway source and Map-Kinase when you use this diagram in a manuscript or presentation.'}),
        refs.citations,
        el('div', {class: 'mk-es-row'}, refs.copy)),
      section('Canvas',
        field('Preset', refs.preset),
        el('div', {class: 'mk-es-grid'}, field('Width', refs.width), field('Height', refs.height)),
        el('div', {class: 'mk-es-grid'}, field('Aspect ratio', refs.aspect), field('Padding', refs.padding)),
        el('div', {class: 'mk-es-row mk-es-row-split'},
          el('label', {class: 'form-check mk-es-check'}, refs.lock, el('span', {class: 'form-check-label', text: 'Lock aspect ratio'})),
          refs.reset),
        el('p', {class: 'mk-es-field-hint', text: 'Sizes are in diagram units. Drag the blue handles on the preview: sides change one edge, corners change both. Hold Shift to keep the shape, Alt to turn off snapping.'})),
      section('Output',
        field('File name', refs.fileName),
        field('Resolution (PNG, JPEG, PDF)', refs.scale),
        refs.pixels,
        el('div', {class: 'mk-es-field'},
          el('span', {class: 'mk-es-field-label', text: 'PNG background'}),
          el('div', {class: 'mk-es-row'},
            el('label', {class: 'form-check form-check-inline mk-es-check'}, refs.white, el('span', {class: 'form-check-label', text: 'White'})),
            el('label', {class: 'form-check form-check-inline mk-es-check'}, refs.clear, el('span', {class: 'form-check-label', text: 'Transparent'})))),
        el('label', {class: 'form-check mk-es-check'}, refs.tooltips, el('span', {class: 'form-check-label', text: 'Include pinned tooltips'}))),
      section('Download',
        el('div', {class: 'mk-es-formats'}, refs.formats),
        customRow,
        refs.status));

    // Preview
    refs.image = el('img', {class: 'mk-es-image', alt: 'Diagram preview', draggable: 'false'});
    refs.world = el('div', {class: 'mk-es-world'}, refs.image);
    refs.page = el('div', {class: 'mk-es-page', title: 'Original diagram page'});
    refs.size = el('div', {class: 'mk-es-size'});
    refs.crop = el('div', {class: 'mk-es-crop', 'aria-label': 'Export area'},
      HANDLES.map(dir => el('span', {class: `mk-es-handle mk-es-handle-${dir}${dir.length === 2 ? ' is-corner' : ''}`, 'data-dir': dir})),
      refs.size);
    refs.stamp = el('div', {class: 'mk-es-stamp', 'aria-hidden': 'true'});
    refs.crop.append(refs.stamp);
    refs.loading = el('div', {class: 'mk-es-loading', text: 'Preparing preview…'});
    refs.stage = el('div', {class: 'mk-es-stage'}, refs.world, refs.page, refs.crop, refs.loading);
    refs.zoom = el('span', {class: 'mk-es-zoom-value'});
    const tool = (label, title) => el('button', {type: 'button', class: 'mk-es-tool', title, 'aria-label': title, text: label});
    refs.zoomOut = tool('−', 'Zoom out');
    refs.zoomIn = tool('+', 'Zoom in');
    refs.fit = tool('Fit', 'Fit the diagram in the preview');
    refs.stampToggle = el('input', {type: 'checkbox', class: 'form-check-input'});
    const toolbar = el('div', {class: 'mk-es-toolbar'},
      el('span', {class: 'mk-es-toolbar-label', text: 'Preview'}),
      el('div', {class: 'mk-es-tools'}, refs.zoomOut, refs.zoom, refs.zoomIn, refs.fit),
      el('label', {class: 'form-check mk-es-check mk-es-stamp-toggle', title: STAMP_HELP},
        refs.stampToggle, el('span', {class: 'form-check-label', text: 'Show version & settings code'})),
      el('span', {class: 'mk-es-legend'},
        el('span', {class: 'mk-es-swatch mk-es-swatch-crop'}), 'Export area',
        el('span', {class: 'mk-es-swatch mk-es-swatch-page'}), 'Diagram page'));

    refs.overlay = el('div', {class: 'mk-es-overlay', role: 'dialog', 'aria-modal': 'true', 'aria-labelledby': 'mk-es-title'},
      el('div', {class: 'mk-es-window'},
        el('header', {class: 'mk-es-header'},
          el('div', {class: 'mk-es-heading'},
            el('h2', {id: 'mk-es-title', class: 'mk-es-title', text: 'Download Diagram'}),
            subtitle ? el('div', {class: 'mk-es-subtitle', text: subtitle}) : null),
          refs.close),
        el('div', {class: 'mk-es-body'}, side, el('main', {class: 'mk-es-main'}, toolbar, refs.stage))));
    return refs;
  }

  function bind(refs) {
    refs.close.addEventListener('click', close);
    refs.overlay.addEventListener('keydown', evt => { if (evt.key === 'Escape') { evt.stopPropagation(); close(); } });
    refs.copy.addEventListener('click', () => {
      const text = refs.citations.innerText.trim();
      const done = () => { refs.copy.textContent = 'Copied'; setTimeout(() => { refs.copy.textContent = 'Copy citations'; }, 1500); };
      if (navigator.clipboard?.writeText) navigator.clipboard.writeText(text).then(done, () => setStatus('Copying was blocked by the browser.', true));
    });
    refs.preset.addEventListener('change', () => applyPreset(refs.preset.value === 'custom' ? 'diagram' : refs.preset.value));
    const sizeInput = changed => () => {
      const width = Number(refs.width.value), height = Number(refs.height.value);
      if (!(width > 0) || !(height > 0)) return;
      if (studio.lock && studio.lockRatio) {
        if (changed === 'width') setSize(width, width / studio.lockRatio); else setSize(height * studio.lockRatio, height);
      } else setSize(width, height);
    };
    refs.width.addEventListener('change', sizeInput('width'));
    refs.height.addEventListener('change', sizeInput('height'));
    refs.lock.addEventListener('change', () => { setLock(refs.lock.checked); remember(); });
    refs.aspect.addEventListener('change', () => applyAspect(refs.aspect.value));
    refs.padding.addEventListener('change', () => {
      studio.padding = Math.max(0, Number(refs.padding.value) || 0);
      refs.padding.value = studio.padding;
      if (studio.preset === 'diagram' || studio.preset === 'objects') applyPreset(studio.preset); else remember();
    });
    refs.reset.addEventListener('click', () => {
      studio.padding = DEFAULT_PADDING;
      refs.padding.value = DEFAULT_PADDING;
      setLock(false);
      applyPreset('diagram');
    });
    refs.fileName.addEventListener('change', remember);
    refs.scale.addEventListener('change', () => { studio.scale = Number(refs.scale.value) || 4; updateOutputInfo(); remember(); });
    [refs.white, refs.clear].forEach(radio => radio.addEventListener('change', () => { studio.transparent = refs.clear.checked; studio.refs.stage.classList.toggle('is-transparent', studio.transparent); remember(); }));
    refs.tooltips.addEventListener('change', () => { studio.tooltips = refs.tooltips.checked; remember(); });
    refs.stampToggle.addEventListener('change', () => {
      studio.stamp = refs.stampToggle.checked;
      if (studio.preset !== 'custom') applyPreset(studio.preset); else { layout(); remember(); }
    });
    refs.formats.forEach(btn => btn.addEventListener('click', () => download(btn.dataset.format, btn)));
    if (refs.custom) refs.custom.addEventListener('click', exportCustom);

    refs.zoomIn.addEventListener('click', () => zoomAt(1.25));
    refs.zoomOut.addEventListener('click', () => zoomAt(0.8));
    refs.fit.addEventListener('click', fitPreview);
    refs.crop.addEventListener('pointerdown', evt => {
      const handle = evt.target.closest('[data-dir]');
      startDrag(evt, handle ? handle.dataset.dir : 'move');
    });
    refs.stage.addEventListener('pointerdown', evt => { if (!evt.target.closest('.mk-es-crop')) startDrag(evt, 'pan'); });
    refs.stage.addEventListener('wheel', evt => {
      evt.preventDefault();
      if (evt.ctrlKey || evt.metaKey) { zoomAt(Math.exp(-evt.deltaY * 0.0025), evt.clientX, evt.clientY); return; }
      const unit = evt.deltaMode === 1 ? 16 : (evt.deltaMode === 2 ? refs.stage.clientHeight : 1);
      const dx = (evt.shiftKey && !evt.deltaX ? evt.deltaY : evt.deltaX) * unit;
      const dy = (evt.shiftKey && !evt.deltaX ? 0 : evt.deltaY) * unit;
      studio.tx -= dx; studio.ty -= dy;
      layout();
    }, {passive: false});
  }

  const onResize = () => { if (studio) fitPreview(); };
  const onFullscreen = () => {
    if (!studio) return;
    (document.fullscreenElement || document.body).appendChild(studio.refs.overlay);
    requestAnimationFrame(fitPreview);
  };

  function open(trigger, prefix) {
    const card = viewerCardFor(trigger);
    const source = sourceFor(card, prefix);
    const pipeline = window.mkExportPipeline;
    if (!source || !pipeline) return false;
    close();
    try { source.prepare?.(); } catch (_) {}
    const info = pipeline.citationInfoFor(card || trigger) || {};
    const bounds = source.getBounds();
    if (!bounds || !validRect(bounds.page)) return false;
    if (!validRect(bounds.content)) bounds.content = copyRect(bounds.page);
    const pathwayKey = JSON.stringify([info.source, info.id, info.title, bounds.page]);
    const saved = memory[prefix] && memory[prefix].pathwayKey === pathwayKey ? memory[prefix] : null;
    if (memory[prefix] && !saved) delete memory[prefix];  // a different pathway: forget the old crop
    const defaultName = safeName(info.title || info.id) || safeName(trigger.getAttribute('data-mk-name')) || `${prefix}_pathway`;

    const refs = build(info, prefix);
    studio = {
      prefix, card, source, bounds, refs, pathwayKey, defaultName,
      padding: saved ? saved.padding : DEFAULT_PADDING,
      preset: 'diagram', lock: false, lockRatio: 0, aspect: 'free',
      scale: saved ? saved.scale : 4,
      transparent: saved ? saved.transparent : false,
      tooltips: saved ? saved.tooltips : true,
      stamp: saved ? saved.stamp !== false : true,
      stampCode: '',
      unitPx: 1, k: 1, fitK: 1, tx: 0, ty: 0, busy: false,
    };
    bind(refs);
    pipeline.renderCitations(refs.citations, info);
    refs.padding.value = studio.padding;
    refs.scale.value = String(studio.scale);
    refs.white.checked = !studio.transparent;
    refs.clear.checked = studio.transparent;
    refs.stage.classList.toggle('is-transparent', studio.transparent);
    refs.tooltips.checked = studio.tooltips;
    refs.stampToggle.checked = studio.stamp;
    const opened = studio;
    opened.codeReady = requestStampCode(opened).then(code => {
      opened.stampCode = code;
      if (studio !== opened) return;
      // A longer code can wrap onto more lines: let a preset crop make room for them.
      if (opened.preset !== 'custom' && opened.stamp) applyPreset(opened.preset); else layout();
    });
    refs.fileName.value = saved ? saved.fileName : defaultName;
    refs.fileName.placeholder = defaultName;

    if (saved) {
      studio.crop = copyRect(saved.crop);
      setPreset(saved.preset);
      studio.aspect = saved.aspect;
      refs.aspect.value = saved.aspect;
      setLock(saved.lock, saved.lockRatio);
      if (saved.lock) refs.aspect.value = saved.aspect;
    } else {
      studio.crop = presetRect('diagram');
      setPreset('diagram');
      refs.aspect.value = 'free';
    }

    // The preview shows everything: the page, every object and the crop, with some room around it.
    const everything = union(bounds.page, bounds.content, studio.crop);
    studio.area = grow(everything, Math.max(everything.width, everything.height) * 0.04);

    (document.fullscreenElement || document.body).appendChild(refs.overlay);
    document.documentElement.classList.add('mk-es-open');
    window.addEventListener('resize', onResize);
    document.addEventListener('fullscreenchange', onFullscreen);
    syncInputs();
    requestAnimationFrame(fitPreview);
    refs.close.focus();
    renderPreview();
    return true;
  }

  function renderPreview() {
    const current = studio;
    const payload = current.source.buildSvg({crop: copyRect(current.area), includeTooltips: true});
    if (!payload || !payload.text) { current.refs.loading.textContent = 'The preview could not be drawn.'; return; }
    current.unitPx = payload.width / current.area.width || 1;
    updateOutputInfo();
    const inline = window.mkExportPipeline.inlineImages || (text => Promise.resolve(text));
    inline(payload.text).then(text => {
      if (studio !== current) return;
      current.previewUrl = URL.createObjectURL(new Blob([text], {type: 'image/svg+xml'}));
      current.refs.image.onload = () => { current.refs.loading.remove(); };
      current.refs.image.onerror = () => { current.refs.loading.textContent = 'The preview could not be drawn.'; };
      current.refs.image.src = current.previewUrl;
    });
  }

  function close() {
    if (!studio) return;
    remember();
    const current = studio;
    studio = null;
    current.refs.overlay.remove();
    if (current.previewUrl) URL.revokeObjectURL(current.previewUrl);
    document.documentElement.classList.remove('mk-es-open');
    window.removeEventListener('resize', onResize);
    document.removeEventListener('fullscreenchange', onFullscreen);
  }

  // Any [data-mk-download-diagram="<prefix>"] button opens the window for that tab's viewer.
  document.addEventListener('click', evt => {
    const button = evt.target.closest && evt.target.closest('[data-mk-download-diagram]');
    if (!button) return;
    evt.preventDefault();
    if (open(button, button.getAttribute('data-mk-download-diagram'))) return;
    const title = button.title;
    button.title = 'Load a pathway first';
    button.classList.add('is-disabled');
    setTimeout(() => { button.classList.remove('is-disabled'); button.title = title; }, 1500);
  });
  document.addEventListener('shown.bs.tab', close);

  window.mkExportStudio = {open, close, get state() { return studio; }, memory};
})();
