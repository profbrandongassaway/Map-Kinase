(function () {
  if (window.mkLegendMenu) return;
  const catalog = __MK_LEGEND_CATALOG__;
  const byId = new Map(catalog.map(item => [item.id, item]));
  let openPanel = null;
  let currentApi = null;
  // While the popup edits a legend card: {context, overrides (flat), apply(flat)}.
  let currentCard = null;
  let gradientSerial = 0;

  const isGradient = id => id.includes('_grad_template');

  // Protein + PTM stickers (mk_legend_templates.py MODULAR_*): one per PTM shape set, with two
  // optional parts (PTM asterisk note, protein number badge) kept only when the pathway shows them.
  // The parts in use are stored with the sticker's labels, so a placed sticker keeps its look.
  const PARTS_FIELD = '__parts';
  const isModular = item => Array.isArray(item?.ptmShapes) && !!item.parts;
  const partsFor = context => [context?.ptmOverflowMarkers === true ? 'asterisk' : '',
    context?.multiProteinBadges === true ? 'badge' : ''].filter(Boolean).join(',');
  const dataPtmShapes = context => (Array.isArray(context?.ptmShapes) ? context.ptmShapes : [])
    .filter(shape => ['circle', 'diamond', 'square'].includes(shape));

  // Pathway edge-type sticker: one row per (keyword, edge type) in the loaded pathway.
  // Its fields are made per pathway; each field key carries the row's edge type
  // ("dashed_arrow#2"), so a placed sticker can be redrawn from its labels alone.
  const EDGE_STICKER = 'mk_edge_types_sticker';
  const EDGE_ROW_HEIGHT = 28;
  const EDGE_ROW_KEY = /^((?:dashed_)?(?:arrow|inhibition|circle|binding|cleavage|line))#\d+$/;
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const edgeEntries = context => {
    const byLine = new Map();
    (Array.isArray(context?.edgeLegendEntries) ? context.edgeLegendEntries : []).forEach(entry => {
      if (!entry || !EDGE_ROW_KEY.test(`${entry.line}#1`)) return;
      const label = String(entry.label || '').trim();
      if (!byLine.has(entry.line)) byLine.set(entry.line, []);
      const labels = byLine.get(entry.line);
      if (label && !labels.some(existing => existing.toLowerCase() === label.toLowerCase())) labels.push(label);
    });
    return Array.from(byLine, ([line, labels]) => ({line, label: labels.join(', ')})).slice(0, 30);
  };
  // "Conversion, Interaction" is drawn one keyword per line, each line but the last ending in a comma.
  const edgeLabelLines = text => {
    const parts = String(text ?? '').split(',').map(part => part.trim()).filter(Boolean);
    return parts.length ? parts.map((part, index) => part + (index < parts.length - 1 ? ',' : '')) : [''];
  };
  const EDGE_LINE_HEIGHT = 23.33;
  const resolveItem = (item, labels, context) => {
    if (item?.id !== EDGE_STICKER) return item;
    let keys = Object.keys(labels || {}).filter(key => EDGE_ROW_KEY.test(key));
    if (!keys.length) keys = edgeEntries(context).map((entry, index) => `${entry.line}#${index + 1}`);
    const fields = {};
    keys.forEach((key, index) => { fields[key] = `mk-edge-label-${index + 1}`; });
    return {...item, fields};
  };
  // Edge drawing on a row's centre line, x 0-52, matching the viewer's edge ends.
  const edgeMarkup = line => {
    const dashed = String(line).startsWith('dashed_');
    const base = String(line).replace(/^dashed_/, '');
    const stroke = 'fill:none;stroke:#000000;stroke-width:1.895;stroke-opacity:1';
    const end = {arrow: 41, inhibition: 51, circle: 40, binding: 45, cleavage: 42, line: 52}[base] ?? 52;
    const heads = {
      arrow: '<polygon points="52,0 40,-6 40,6" style="fill:#000000;stroke:none"/>',
      inhibition: '<line x1="51" y1="-8" x2="51" y2="8" style="fill:none;stroke:#000000;stroke-width:3"/>',
      circle: '<circle cx="46" cy="0" r="6" style="fill:#ffffff;fill-opacity:1;stroke:#000000;stroke-width:1.895"/>',
      binding: '<polygon points="52,0 40,-6 45,0 40,6" style="fill:#000000;stroke:none"/>',
      cleavage: `<polyline points="42,0 42,-9 52,9" style="${stroke};stroke-linejoin:miter"/>`,
      line: '',
    };
    return `<line x1="0" y1="0" x2="${end}" y2="0" style="${stroke}${dashed ? ';stroke-dasharray:6,4' : ''}"/>${heads[base] ?? ''}`;
  };
  const edgeIcon = line => `<svg xmlns="${SVG_NS}" width="54" height="20" viewBox="-1 -10 55 20" aria-hidden="true" style="vertical-align:middle">${edgeMarkup(line)}</svg>`;
  const buildEdgeRows = (doc, item, labels) => {
    const rows = doc.getElementById('mk-edge-rows');
    const sample = doc.getElementById('mk-edge-sample');
    const sampleText = doc.getElementById('mk-edge-label');
    const keys = Object.keys(item.fields);
    if (!rows || !sample || !sampleText || !keys.length) return;  // no pathway edges: keep the authored sample row
    sample.remove();
    const sampleSpan = sampleText.querySelector('tspan');
    let top = 0;
    keys.forEach(key => {
      const lines = edgeLabelLines(labels?.[key]);
      const rowHeight = EDGE_ROW_HEIGHT + EDGE_LINE_HEIGHT * (lines.length - 1);
      const group = doc.createElementNS(SVG_NS, 'g');
      group.setAttribute('transform', `translate(0,${top + EDGE_ROW_HEIGHT / 2})`);
      // The edge sits beside the first keyword of its list.
      const edge = doc.createElementNS(SVG_NS, 'g');
      const parsed = new DOMParser().parseFromString(`<svg xmlns="${SVG_NS}">${edgeMarkup(key.split('#')[0])}</svg>`, 'image/svg+xml');
      Array.from(parsed.documentElement.childNodes).forEach(node => edge.appendChild(doc.importNode(node, true)));
      group.appendChild(edge);
      const text = sampleText.cloneNode(false);
      text.setAttribute('id', item.fields[key]);
      lines.forEach((line, index) => {
        const span = sampleSpan ? sampleSpan.cloneNode(false) : doc.createElementNS(SVG_NS, 'tspan');
        span.removeAttribute('id');
        span.setAttribute('x', sampleText.getAttribute('x') || '62');
        span.setAttribute('y', String(Number(sampleText.getAttribute('y') || 6.5) + EDGE_LINE_HEIGHT * index));
        span.textContent = line.slice(0, 160);
        text.appendChild(span);
      });
      group.appendChild(text);
      rows.appendChild(group);
      top += rowHeight;
    });
    // Height follows the rows; the text fit in templateSvg widens the canvas to the longest label.
    const svg = doc.documentElement;
    const height = top;
    svg.setAttribute('viewBox', `-2 0 64 ${height}`);
    svg.setAttribute('width', '64');
    svg.setAttribute('height', String(height));
  };
  const comparisonChoices = context => {
    const choices = new Map();
    if (!context.multiComparison) return choices;
    const add = (headers, source) => {
      if (!Array.isArray(headers) || ![2, 3, 4].includes(headers.length) || choices.has(headers.length)) return;
      choices.set(headers.length, {headers, source});
    };
    add(context.comparisons, 'Protein');
    (context.ptmComparisons || []).forEach(entry => add(entry.headers, entry.source || 'PTM'));
    return choices;
  };
  const visibleTemplate = (id, context, choices) => {
    const ptmShapes = dataPtmShapes(context);
    const modularItem = byId.get(id);
    if (isModular(modularItem)) {
      // Exactly the PTM shapes in the user's data, in the pathway's protein style.
      if (modularItem.ptmShapes.length !== new Set(ptmShapes).size || !modularItem.ptmShapes.every(shape => ptmShapes.includes(shape))) return false;
      const pathway = String(context.pathwaySource || '').toLowerCase();
      return id.includes('CST_') ? pathway !== 'kegg' && pathway !== 'wikipathways' : pathway !== 'cst';
    }
    // With PTM data the Protein + PTM sticker carries the badge; without it the badge has its own sticker.
    if (id === 'Protein_Number_Badge_Sticker') return context.multiProteinBadges === true && !ptmShapes.length;
    if (id === EDGE_STICKER) return edgeEntries(context).length > 0;
    // The significance outline is only drawn in the Outline Significance layout.
    if (id.includes('statisticallysig')) return context.inputLayout === 'outline_significance';
    // Separate PTM shape stickers are replaced by the Protein + PTM sticker.
    if (/mk_(circle|diamond|sqaure)PTM/.test(id)) return false;
    if (id.includes('protbox') && ptmShapes.length) return false;
    const comparison = id.match(/mk_([234])comparison/);
    if (comparison) return choices.has(Number(comparison[1]));
    const source = String(context.pathwaySource || '').toLowerCase();
    // Two-Dimensions data (fill and outline both quantitative): the sticker matching the pathway's node shape.
    if (id.includes('_2Dimensions_')) {
      if (context.inputLayout !== 'two_dimensions') return false;
      return id.includes('CST_') ? source !== 'kegg' && source !== 'wikipathways' : source !== 'cst';
    }
    // The asterisk version replaces the plain one while any protein shows the PTM asterisk.
    if (id.includes('protbox') && id.endsWith('_withasteriks') !== (context.ptmOverflowMarkers === true)) return false;
    if (id.includes('CST_protbox')) return source !== 'kegg' && source !== 'wikipathways';
    if (id.includes('KEGG&wiki_protbox')) return source !== 'cst';
    if (id.includes('KEGG_metabolite')) return source === 'kegg';
    // WikiPathways reports the metabolite shapes drawn; offer a sticker for each one used.
    const wikiShapes = source === 'wikipathways' && Array.isArray(context.wikiMetaboliteShapes) ? context.wikiMetaboliteShapes : null;
    if (id.includes('wikipathway_metabolite_rectangle')) return !!wikiShapes && wikiShapes.includes('rectangle');
    if (id.includes('wikipathway_metabolite_pill')) return !!wikiShapes && wikiShapes.includes('roundedrectangle');
    if (id.includes('wikipathway_metabolite_hexagon')) return !!wikiShapes && wikiShapes.includes('hexagon');
    if (id.includes('wikipathway_metabolite_pentagon')) return !!wikiShapes && wikiShapes.includes('pentagon');
    if (id.includes('wikipathway_metabolite')) return source !== 'kegg' && (!wikiShapes || !wikiShapes.length || wikiShapes.includes('oval'));
    return true;
  };
  const refreshGallery = (panel, context, selected) => {
    const choices = comparisonChoices(context);
    panel.querySelectorAll('[data-template-id]').forEach(btn => {
      const id = btn.dataset.templateId;
      btn.style.display = visibleTemplate(id, context, choices) || selected?.templateId === id ? '' : 'none';
      const item = byId.get(id);
      const count = Number(id.match(/mk_([234])comparison/)?.[1]);
      btn.lastElementChild.textContent = count && choices.has(count)
        ? `${item.title} · ${choices.get(count).source}` : item.title;
      btn.querySelector('.mk-legend-choice-art').innerHTML = templateSvg(item, defaults(item, context), context);
    });
    return choices;
  };
  // Labels authored right-aligned in Inkscape (text-align:end inside a text box, which browsers
  // ignore): anchor their end at the box's right edge so longer text grows to the left.
  const RIGHT_ALIGNED = {mk_horizontal_grad_template: ['text9-0-9']};
  const alignRight = (doc, id) => (RIGHT_ALIGNED[id] || []).forEach(textId => {
    const text = doc.getElementById(textId);
    const boxId = /shape-inside:url\(#([^)]+)\)/.exec(text?.getAttribute('style') || '')?.[1];
    const box = boxId && doc.getElementById(boxId);
    if (!box) return;
    const edge = Number(box.getAttribute('x')) + Number(box.getAttribute('width'));
    if (!Number.isFinite(edge)) return;
    [text, ...text.querySelectorAll('tspan')].forEach(node => {
      node.style.setProperty('text-anchor', 'end');
      if (node.hasAttribute('x') && node !== text) node.setAttribute('x', String(edge));
    });
  });
  const templateSvg = (item, labels, context = {}, source = 'fill') => {
    item = resolveItem(item, labels, context);
    const doc = new DOMParser().parseFromString(item.svg, 'image/svg+xml');
    if (doc.querySelector('parsererror')) return item.svg;
    alignRight(doc, item.id);
    if (isModular(item)) {
      const keep = String(labels?.[PARTS_FIELD] ?? partsFor(context)).split(',');
      Object.entries(item.parts).forEach(([part, groupId]) => { if (!keep.includes(part)) doc.getElementById(groupId)?.remove(); });
    }
    if (item.id === EDGE_STICKER) buildEdgeRows(doc, item, labels);
    if (isGradient(item.id)) {
      const stops = (source === 'outline' ? context.outlineStops : context.gradientStops) || [];
      const valid = stops.map(stop => ({value: Number(stop.value), color: stop.color}))
        .filter(stop => Number.isFinite(stop.value) && Array.isArray(stop.color) && stop.color.length >= 3)
        .sort((a, b) => a.value - b.value);
      if (valid.length >= 2) {
        const svg = doc.documentElement;
        const defs = svg.querySelector('defs') || svg.insertBefore(doc.createElementNS('http://www.w3.org/2000/svg', 'defs'), svg.firstChild);
        const id = `mk-legend-gradient-${++gradientSerial}`;
        const gradient = doc.createElementNS('http://www.w3.org/2000/svg', 'linearGradient');
        gradient.setAttribute('id', id);
        gradient.setAttribute('gradientUnits', 'objectBoundingBox');
        // The authored vertical bar is rotated 90 degrees, so its local X axis
        // runs from the bottom of the visible sticker to the top.
        [['x1','0%'],['y1','0%'],['x2','100%'],['y2','0%']]
          .forEach(([key, value]) => gradient.setAttribute(key, value));
        const low = valid[0].value, span = valid[valid.length - 1].value - low || 1;
        valid.forEach(stop => {
          const node = doc.createElementNS('http://www.w3.org/2000/svg', 'stop');
          const position = (stop.value - low) / span;
          node.setAttribute('offset', `${100 * position}%`);
          node.setAttribute('stop-color', `rgb(${stop.color.slice(0, 3).map(Number).join(',')})`);
          gradient.appendChild(node);
        });
        defs.appendChild(gradient);
        const bar = doc.getElementById('rect6-2');
        if (bar) { bar.setAttribute('fill', `url(#${id})`); bar.style.fill = `url(#${id})`; }
        const originals = ['text6-3', 'text7-2', 'text8-6-8'].map(id => doc.getElementById(id));
        if (originals.every(Boolean)) {
          const first = originals[0], last = originals[2];
          const x0 = Number(first.getAttribute('x')), x1 = Number(last.getAttribute('x'));
          const y0 = Number(first.getAttribute('y')), y1 = Number(last.getAttribute('y'));
          const parent = originals[1].parentNode;
          originals.forEach(node => node.remove());
          valid.forEach((stop, index) => {
            const position = (stop.value - low) / span;
            const label = originals[1].cloneNode(true);
            label.removeAttribute('id');
            const topVerticalNumber = item.id.includes('vertical') && index === valid.length - 1;
            label.setAttribute('x', String(x0 + (x1 - x0) * position - (topVerticalNumber ? 9 : 0)));
            label.setAttribute('y', String(y0 + (y1 - y0) * position));
            label.textContent = String(stop.value);
            parent.appendChild(label);
          });
        }
      }
    }
    if (item.id !== EDGE_STICKER) Object.entries(item.fields).forEach(([field, id]) => {
      const node = doc.getElementById(id);
      if (!node) return;
      const replacement = String(labels[field] ?? node.textContent ?? '').slice(0, 160);
      if (replacement === node.textContent) return;
      const leaves = Array.from(node.querySelectorAll('tspan')).filter(span => !span.querySelector('tspan'));
      if (!leaves.length) { node.textContent = replacement; return; }
      const occupied = leaves.filter(span => (span.textContent || '').trim());
      const slots = occupied.length ? occupied : leaves.slice(0, 1);
      const weights = slots.map(span => Math.max(1, (span.textContent || '').trim().length));
      const words = replacement.trim() ? replacement.trim().split(/\s+/) : [];
      const lines = [];
      for (let index = 0; index < slots.length - 1; index++) {
        if (words.length <= slots.length - index - 1) { lines.push(words.shift() || ''); continue; }
        const remainingWeight = weights.slice(index).reduce((sum, weight) => sum + weight, 0);
        const desired = words.join(' ').length * weights[index] / remainingWeight;
        let bestCount = 1, bestDistance = Infinity;
        for (let count = 1; count <= words.length - (slots.length - index - 1); count++) {
          const distance = Math.abs(words.slice(0, count).join(' ').length - desired);
          if (distance < bestDistance) { bestCount = count; bestDistance = distance; }
        }
        lines.push(words.splice(0, bestCount).join(' '));
      }
      lines.push(words.join(' '));
      leaves.forEach(span => { span.textContent = ''; });
      slots.forEach((span, index) => {
        const line = lines[index] || '';
        span.textContent = line + (line && index < slots.length - 1 ? ' ' : '');
      });
    });
    const svg = doc.documentElement;
    const viewBox = svg.viewBox?.baseVal;
    if (viewBox && document.body) {
      const referenceDoc = isGradient(item.id) ? new DOMParser().parseFromString(item.svg, 'image/svg+xml') : null;
      if (referenceDoc) alignRight(referenceDoc, item.id);
      const holder = document.createElement('div');
      holder.style.cssText = 'position:absolute;left:-10000px;top:0;visibility:hidden;pointer-events:none';
      holder.appendChild(svg);
      document.body.appendChild(holder);
      try {
        const inverse = svg.getScreenCTM()?.inverse();
        let left = viewBox.x, top = viewBox.y;
        let right = left + viewBox.width, bottom = top + viewBox.height;
        const ids = new Set(Object.values(item.fields));
        if (inverse && isModular(item)) {
          left = top = Infinity; right = bottom = -Infinity;
          svg.querySelectorAll('path, rect, circle, ellipse, polygon, polyline, line, text').forEach(element => {
            if (element.closest('defs') || element.id === 'text665') return;  // '!' is a hidden authoring mark
            if (element.tagName === 'text' && !element.textContent.trim()) return;
            if (element.parentNode?.closest?.('text')) return;
            try {
              const bounds = element.getBBox();
              if (!bounds.width && !bounds.height) return;
              const matrix = inverse.multiply(element.getScreenCTM());
              for (const x of [bounds.x, bounds.x + bounds.width]) for (const y of [bounds.y, bounds.y + bounds.height]) {
                const point = new DOMPoint(x, y).matrixTransform(matrix);
                left = Math.min(left, point.x - 3); right = Math.max(right, point.x + 3);
                top = Math.min(top, point.y - 3); bottom = Math.max(bottom, point.y + 3);
              }
            } catch (_) {}
          });
          if (Number.isFinite(left) && Number.isFinite(top) && right > left && bottom > top) {
            svg.setAttribute('viewBox', `${left} ${top} ${right - left} ${bottom - top}`);
            svg.setAttribute('width', String(right - left));
            svg.setAttribute('height', String(bottom - top));
          }
        } else if (inverse) svg.querySelectorAll('text').forEach(element => {
          if (!ids.has(element.id)) return;
          const isBlankCaption = isGradient(item.id) &&
            [item.fields.caption_1, item.fields.caption_2].includes(element.id) &&
            !element.textContent.trim();
          const placeholder = isBlankCaption ? referenceDoc?.getElementById(element.id)?.cloneNode(true) : null;
          if (placeholder) element.replaceWith(placeholder);
          const measured = placeholder || element;
          try {
            const bounds = measured.getBBox();
            const matrix = inverse.multiply(measured.getScreenCTM());
            for (const x of [bounds.x, bounds.x + bounds.width]) {
              for (const y of [bounds.y, bounds.y + bounds.height]) {
                const point = new DOMPoint(x, y).matrixTransform(matrix);
                left = Math.min(left, point.x - 2); right = Math.max(right, point.x + 2);
                top = Math.min(top, point.y - 2); bottom = Math.max(bottom, point.y + 2);
              }
            }
          } finally {
            if (placeholder) placeholder.replaceWith(element);
          }
        });
        if (left < viewBox.x - 0.5 || top < viewBox.y - 0.5 || right > viewBox.x + viewBox.width + 0.5 || bottom > viewBox.y + viewBox.height + 0.5) {
          svg.setAttribute('viewBox', `${left} ${top} ${right - left} ${bottom - top}`);
          svg.setAttribute('width', String(right - left));
          svg.setAttribute('height', String(bottom - top));
        }
      } catch (_) {
        // Keep the original canvas if a browser cannot measure an SVG text node.
      } finally {
        holder.remove();
      }
    }
    return new XMLSerializer().serializeToString(svg);
  };
  const defaults = (item, context) => {
    if (item.id === EDGE_STICKER) {
      const labels = {};
      edgeEntries(context).forEach((entry, index) => { labels[`${entry.line}#${index + 1}`] = String(entry.label || ''); });
      return labels;
    }
    const labels = {};
    const doc = new DOMParser().parseFromString(item.svg, 'image/svg+xml');
    Object.entries(item.fields).forEach(([field, id]) => {
      labels[field] = doc.getElementById(id)?.textContent?.trim() || '';
    });
    if (isGradient(item.id)) {
      labels.caption_1 = '';
      labels.caption_2 = '';
      labels.caption_3 = 'log2(fold-change)';
    }
    const count = Number(item.id.match(/mk_([234])comparison/)?.[1]);
    const comparisons = count ? (comparisonChoices(context).get(count)?.headers || []) : [];
    for (let i = 1; i <= 4; i++) {
      if (labels[`comparison_${i}`] !== undefined && comparisons[i - 1])
        labels[`comparison_${i}`] = String(comparisons[i - 1]).replace(/^C:\s*/i, '');
    }
    const shape = item.id.match(/mk_(circle|diamond|sqaure)PTM/);
    const shapeName = shape?.[1] === 'sqaure' ? 'square' : shape?.[1];
    if (shapeName && context.ptmNames?.[shapeName]) labels.label = String(context.ptmNames[shapeName]);
    if (isModular(item)) {
      item.ptmShapes.forEach(ptmShape => { if (context.ptmNames?.[ptmShape]) labels[`${ptmShape}_PTM`] = String(context.ptmNames[ptmShape]); });
      labels[PARTS_FIELD] = partsFor(context);
    }
    if (item.id.includes('statisticallysig') && context.significance) labels.criteria = String(context.significance);
    return labels;
  };
  // ---- Legend card -------------------------------------------------------
  // One card holding every sticker the Legend menu offers for the open pathway
  // (the gradient once, horizontal), read top to bottom in balanced columns.
  // Stickers share one scale, so their 18.67px label text matches across the card;
  // only the card's shape changes, by changing the number of columns.
  const CARD_PAD = 12, CARD_GAP_X = 22, CARD_GAP_Y = 12, CARD_SCALE = 0.8;
  const cardOrder = id => {
    const order = [/_grad_template/, /comparison/, /protbox/, /metabolite/, /PTMshapesticker/, /statisticallysig/,
      /NAvalue/, /Protein_Number_Badge/, new RegExp(EDGE_STICKER)];
    const index = order.findIndex(pattern => pattern.test(id));
    return index < 0 ? order.length : index;
  };
  // Prefix every id inside one sticker so stickers sharing ids cannot capture each other's url(#…) references.
  const namespaceIds = (root, prefix) => {
    const ids = new Map();
    root.removeAttribute('id');
    root.querySelectorAll('[id]').forEach(element => {
      const renamed = prefix + element.getAttribute('id');
      ids.set(element.getAttribute('id'), renamed);
      element.setAttribute('id', renamed);
    });
    if (!ids.size) return;
    const fix = value => value
      // Browsers write style fills as url("#id"), so the quotes are optional.
      .replace(/url\((['"]?)#([^)'"]+)\1\)/g, (match, quote, id) => ids.has(id) ? `url(${quote}#${ids.get(id)}${quote})` : match)
      .replace(/^#(.+)$/, (match, id) => ids.has(id) ? `#${ids.get(id)}` : match);
    root.querySelectorAll('*').forEach(element => Array.from(element.attributes).forEach(attribute => {
      if (attribute.name === 'id') return;
      const value = fix(attribute.value);
      if (value !== attribute.value) element.setAttribute(attribute.name, value);
    }));
  };
  const CARD_SOURCE_FIELD = '__source';
  // Card-wide setting kept with the sticker overrides: '1' draws the card with no background or outline.
  const CARD_TRANSPARENT = 'card:transparent';
  // Per-sticker card settings, stored like its text: size in percent (100 = as added) and,
  // for the horizontal gradient, 'vertical' to draw the vertical gradient in its place.
  const CARD_SIZE_FIELD = '__size';
  const CARD_ORIENTATION_FIELD = '__orientation';
  const HORIZONTAL_GRADIENT = 'mk_horizontal_grad_template';
  const VERTICAL_GRADIENT = 'mk_vertical_grad_template';
  const cardSize = value => {
    const number = Number(value);
    return Number.isFinite(number) && number > 0 ? Math.min(3000, Math.max(1, Math.round(number))) : 100;
  };
  const cardKey = id => {
    let hash = 0;
    for (const char of String(id)) hash = (hash * 31 + char.charCodeAt(0)) >>> 0;
    return 'o' + hash.toString(36);
  };
  const cardKeyToId = new Map(catalog.map(item => [cardKey(item.id), item.id]));
  // flat {"oabc12:label": "Text", columns: "2", ...} -> {templateId: {label: "Text"}}; other keys are ignored.
  const decodeCardOverrides = flat => {
    const result = {};
    Object.entries(flat || {}).forEach(([key, value]) => {
      const split = key.indexOf(':');
      const id = split > 0 ? cardKeyToId.get(key.slice(0, split)) : null;
      if (!id) return;
      (result[id] = result[id] || {})[key.slice(split + 1)] = String(value);
    });
    return result;
  };
  const cardOverrideEntries = flat => Object.fromEntries(Object.entries(flat || {})
    .filter(([key, value]) => key === CARD_TRANSPARENT ? String(value) === '1'
      : (() => { const split = key.indexOf(':'); return split > 0 && cardKeyToId.has(key.slice(0, split)); })()));
  // The labels and source one sticker in the card is drawn with: its defaults, then the card's changes.
  const cardStickerSettings = (id, context, flat) => {
    const item = byId.get(id);
    const changes = {...(decodeCardOverrides(flat)[id] || {})};
    const source = changes[CARD_SOURCE_FIELD] === 'outline' && context?.outlineSeparate ? 'outline' : 'fill';
    const size = cardSize(changes[CARD_SIZE_FIELD]);
    const vertical = id === HORIZONTAL_GRADIENT && changes[CARD_ORIENTATION_FIELD] === 'vertical';
    [CARD_SOURCE_FIELD, CARD_SIZE_FIELD, CARD_ORIENTATION_FIELD].forEach(field => { delete changes[field]; });
    return {labels: {...defaults(item, context), ...changes}, source, size, vertical, drawItem: vertical ? byId.get(VERTICAL_GRADIENT) || item : item};
  };
  const cardItemCache = new Map();
  const cardItems = (context, flat = {}) => {
    const overrides = cardOverrideEntries(flat);
    const key = JSON.stringify([context || {}, overrides]);
    if (cardItemCache.has(key)) return cardItemCache.get(key);
    const choices = comparisonChoices(context);
    const items = catalog
      .filter(item => item.id !== 'mk_vertical_grad_template' && visibleTemplate(item.id, context, choices))
      .sort((a, b) => cardOrder(a.id) - cardOrder(b.id))
      .map(item => {
        const settings = cardStickerSettings(item.id, context, overrides);
        const markup = templateSvg(settings.drawItem, settings.labels, context, settings.source);
        const root = new DOMParser().parseFromString(markup, 'image/svg+xml').documentElement;
        const box = String(root.getAttribute('viewBox') || '').split(/[\s,]+/).map(Number);
        const naturalWidth = box[2] > 0 ? box[2] : 160, naturalHeight = box[3] > 0 ? box[3] : 50;
        const scale = CARD_SCALE * settings.size / 100;
        return {id: item.id, markup, width: naturalWidth * scale, height: naturalHeight * scale};
      });
    if (cardItemCache.size > 24) cardItemCache.delete(cardItemCache.keys().next().value);
    cardItemCache.set(key, items);
    return items;
  };
  // Split the stickers, in order, into `count` columns with the shortest tallest column.
  const packCard = (items, count) => {
    const n = items.length, k = Math.max(1, Math.min(n, Math.round(count) || 1));
    const span = (i, j) => items.slice(i, j).reduce((sum, item) => sum + item.height, 0) + CARD_GAP_Y * Math.max(0, j - i - 1);
    // best[c][j]: tallest column when the first j stickers fill c columns; cut[c][j]: where the last column starts.
    const best = Array.from({length: k + 1}, () => Array(n + 1).fill(Infinity));
    const cut = Array.from({length: k + 1}, () => Array(n + 1).fill(0));
    best[0][0] = 0;
    for (let c = 1; c <= k; c++) {
      for (let j = c; j <= n; j++) {
        for (let i = c - 1; i < j; i++) {
          const tallest = Math.max(best[c - 1][i], span(i, j));
          if (tallest < best[c][j] - 1e-6) { best[c][j] = tallest; cut[c][j] = i; }
        }
      }
    }
    const columns = [];
    for (let c = k, j = n; c >= 1; c--) { const i = cut[c][j]; columns.unshift(items.slice(i, j)); j = i; }
    const widths = columns.map(column => Math.max(...column.map(item => item.width)));
    const contentWidth = widths.reduce((sum, width) => sum + width, 0) + CARD_GAP_X * (columns.length - 1);
    return {columns, widths, count: k, width: contentWidth + 2 * CARD_PAD, height: best[k][n] + 2 * CARD_PAD};
  };
  const cardLayouts = items => items.map((_, index) => packCard(items, index + 1));
  const chooseCardLayout = (layouts, options) => {
    const width = Number(options.width), height = Number(options.height);
    const score = layout => {
      // A side handle changes one dimension; the other follows from the packing.
      if (options.prefer === 'width') return Math.abs(layout.width - width);
      if (options.prefer === 'height') return Math.abs(layout.height - height);
      if (width > 0 && height > 0) return ((layout.width - width) / width) ** 2 + ((layout.height - height) / height) ** 2;
      return Math.abs(Math.log(layout.width / layout.height) - Math.log(1.8));  // a new card starts wide
    };
    return layouts.reduce((best, layout) => (score(layout) < score(best) ? layout : best), layouts[0]);
  };
  const cardMarkupCache = new Map();
  const legendCard = (context = {}, options = {}) => {
    const items = cardItems(context, options.overrides);
    if (!items.length) return null;
    const columns = Number(options.columns);
    const layout = Number.isFinite(columns) && columns > 0 && options.width === undefined && options.height === undefined
      ? packCard(items, columns)
      : chooseCardLayout(cardLayouts(items), options);
    const key = JSON.stringify([context || {}, cardOverrideEntries(options.overrides), layout.count]);
    if (!cardMarkupCache.has(key)) {
      const doc = new DOMParser().parseFromString(
        `<svg xmlns="${SVG_NS}" version="1.1" width="${layout.width}" height="${layout.height}" viewBox="0 0 ${layout.width} ${layout.height}">` +
        `<rect x="0.5" y="0.5" width="${layout.width - 1}" height="${layout.height - 1}" rx="4" ry="4" ` +
        `style="${String(options.overrides?.[CARD_TRANSPARENT]) === '1' ? 'fill:none;stroke:none'
          : 'fill:#ffffff;fill-opacity:1;stroke:#000000;stroke-width:1;stroke-opacity:1'}"/></svg>`, 'image/svg+xml');
      let left = CARD_PAD, serial = 0;
      layout.columns.forEach((column, index) => {
        let top = CARD_PAD;
        column.forEach(item => {
          const sticker = doc.importNode(new DOMParser().parseFromString(item.markup, 'image/svg+xml').documentElement, true);
          namespaceIds(sticker, `mk-card-${++serial}-`);
          sticker.setAttribute('x', String(left));
          sticker.setAttribute('y', String(top));
          sticker.setAttribute('width', String(item.width));
          sticker.setAttribute('height', String(item.height));
          sticker.setAttribute('preserveAspectRatio', 'xMinYMid meet');
          doc.documentElement.appendChild(sticker);
          top += item.height + CARD_GAP_Y;
        });
        left += layout.widths[index] + CARD_GAP_X;
      });
      if (cardMarkupCache.size > 24) cardMarkupCache.delete(cardMarkupCache.keys().next().value);
      cardMarkupCache.set(key, new XMLSerializer().serializeToString(doc.documentElement));
    }
    return {markup: cardMarkupCache.get(key), width: layout.width, height: layout.height, columns: layout.count, count: items.length};
  };
  const updatePreview = panel => {
    const item = byId.get(panel.dataset.templateId);
    if (!item) return;
    const labels = {};
    panel.querySelectorAll('[data-legend-field]').forEach(input => { labels[input.dataset.legendField] = input.value; });
    const selectedArt = Array.from(panel.querySelectorAll('[data-template-id]'))
      .find(button => button.dataset.templateId === item.id)?.querySelector('.mk-legend-choice-art');
    const context = currentApi?.getLegendContext?.() || {};
    const source = panel.querySelector('[data-legend-source]').value;
    const drawn = panel.dataset.cardMode === '1' && item.id === HORIZONTAL_GRADIENT
      && panel.querySelector('[data-legend-card-orientation]')?.value === 'vertical' ? byId.get(VERTICAL_GRADIENT) || item : item;
    if (selectedArt) selectedArt.innerHTML = templateSvg(drawn, labels, context, source);
    const heading = panel.querySelector('[data-legend-heading]');
    if (heading) heading.textContent = drawn.title;
    const preview = panel.querySelector('[data-legend-preview]');
    preview.innerHTML = templateSvg(drawn, labels, context, source);
    preview.querySelector('svg')?.setAttribute('preserveAspectRatio', 'xMidYMid meet');
  };
  const select = (panel, id, savedLabels = null) => {
    const cardSettings = panel.dataset.cardMode === '1' && currentCard
      ? cardStickerSettings(id, currentCard.context, currentCard.overrides) : null;
    if (cardSettings && !savedLabels) savedLabels = cardSettings.labels;
    const item = resolveItem(byId.get(id), savedLabels, currentApi?.getLegendContext?.() || {});
    if (!item) return;
    panel.querySelector('[data-legend-source]').style.display = isGradient(id) ? '' : 'none';
    panel.querySelector('[data-legend-source] option[value="outline"]').disabled = !(currentApi?.getLegendContext?.()?.outlineSeparate);
    if (cardSettings) panel.querySelector('[data-legend-source]').value = cardSettings.source;
    if (panel.querySelector('[data-legend-source] option[value="outline"]').disabled) panel.querySelector('[data-legend-source]').value = 'fill';
    panel.dataset.templateId = id;
    panel.querySelectorAll('[data-template-id]').forEach(btn => {
      btn.classList.toggle('is-selected', btn.dataset.templateId === id);
      btn.disabled = panel.dataset.editing === '1' && btn.dataset.templateId !== id;
    });
    const fields = panel.querySelector('[data-legend-fields]');
    fields.replaceChildren();
    fields.classList.toggle('is-multi', Object.keys(item.fields).length > 2);
    const suggested = defaults(item, currentApi?.getLegendContext?.() || {});
    Object.keys(item.fields).forEach(field => {
      const row = document.createElement('label');
      row.className = 'mk-legend-field';
      const name = document.createElement('span');
      if (item.id === EDGE_STICKER) name.innerHTML = edgeIcon(field.split('#')[0]);
      else name.textContent = isGradient(item.id) ? field.replace('caption_', 'Text ') : field.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase());
      const input = document.createElement('input');
      input.type = 'text'; input.maxLength = 160; input.value = savedLabels?.[field] ?? suggested[field] ?? '';
      input.dataset.legendField = field;
      input.addEventListener('input', () => updatePreview(panel));
      row.append(name, input); fields.append(row);
    });
    panel.querySelector('[data-legend-heading]').textContent = item.title;
    const cardControls = panel.querySelector('[data-legend-card-controls]');
    if (cardControls) {
      cardControls.style.display = cardSettings ? '' : 'none';
      const size = panel.querySelector('[data-legend-card-size]');
      if (size) size.value = String(cardSettings ? cardSettings.size : 100);
      const orientationRow = panel.querySelector('[data-legend-orientation-row]');
      if (orientationRow) orientationRow.style.display = cardSettings && id === HORIZONTAL_GRADIENT ? '' : 'none';
      const orientation = panel.querySelector('[data-legend-card-orientation]');
      if (orientation) orientation.value = cardSettings?.vertical ? 'vertical' : 'horizontal';
    }
    updatePreview(panel);
  };
  const init = panel => {
    if (panel.dataset.legendBound === '1') return;
    panel.dataset.legendBound = '1';
    const gallery = panel.querySelector('[data-legend-gallery]');
    catalog.forEach(item => {
      const btn = document.createElement('button');
      btn.type = 'button'; btn.className = 'mk-legend-choice'; btn.dataset.templateId = item.id;
      const art = document.createElement('span');
      art.className = 'mk-legend-choice-art'; art.innerHTML = item.svg;
      const name = document.createElement('span'); name.textContent = item.title;
      btn.append(art, name); btn.addEventListener('click', () => select(panel, item.id));
      gallery.append(btn);
    });
    panel.querySelector('[data-legend-close]').addEventListener('click', () => window.mkLegendMenu.close());
    panel.querySelector('[data-legend-source]').addEventListener('change', () => {
      updatePreview(panel);
    });
    panel.querySelector('[data-legend-card-orientation]')?.addEventListener('change', () => updatePreview(panel));
    // Applies straight away: it changes the whole card, not the selected sticker.
    panel.querySelector('[data-legend-card-transparent]')?.addEventListener('change', event => {
      if (panel.dataset.cardMode !== '1' || !currentCard) return;
      const next = {...(currentCard.overrides || {})};
      if (event.target.checked) next[CARD_TRANSPARENT] = '1'; else delete next[CARD_TRANSPARENT];
      currentCard.overrides = next;
      currentCard.apply(next);
    });
    panel.querySelector('[data-legend-add]').addEventListener('click', () => {
      const item = byId.get(panel.dataset.templateId);
      if (panel.dataset.cardMode === '1' && currentCard && item) {
        // Keep only what differs from the sticker's defaults, so the rest follows the pathway.
        const context = currentCard.context;
        const base = defaults(item, context);
        const prefix = cardKey(item.id) + ':';
        const next = Object.fromEntries(Object.entries(currentCard.overrides || {}).filter(([key]) => !key.startsWith(prefix)));
        panel.querySelectorAll('[data-legend-field]').forEach(input => {
          if (input.value !== (base[input.dataset.legendField] ?? '')) next[prefix + input.dataset.legendField] = input.value;
        });
        if (isGradient(item.id) && panel.querySelector('[data-legend-source]').value === 'outline') next[prefix + CARD_SOURCE_FIELD] = 'outline';
        const size = cardSize(panel.querySelector('[data-legend-card-size]')?.value);
        if (panel.querySelector('[data-legend-card-size]')) panel.querySelector('[data-legend-card-size]').value = String(size);
        if (size !== 100) next[prefix + CARD_SIZE_FIELD] = String(size);
        if (item.id === HORIZONTAL_GRADIENT && panel.querySelector('[data-legend-card-orientation]')?.value === 'vertical') next[prefix + CARD_ORIENTATION_FIELD] = 'vertical';
        currentCard.overrides = next;
        currentCard.apply(next);
        return;
      }
      if (!item || !currentApi?.addLegend) return;
      const labels = {};
      panel.querySelectorAll('[data-legend-field]').forEach(input => { labels[input.dataset.legendField] = input.value; });
      if (isModular(item)) labels[PARTS_FIELD] = partsFor(currentApi.getLegendContext?.() || {});
      const spec = {templateId: item.id, labels, orientation: item.id.includes('horizontal') ? 'horizontal' : 'vertical', source: panel.querySelector('[data-legend-source]').value};
      if (panel.dataset.editing === '1') currentApi.updateSelectedLegend?.(spec);
      else currentApi.addLegend(spec);
    });
    select(panel, catalog[0].id);
  };
  // Where the popup lives in the page, while it is shown inside a full-screen viewer.
  let panelHome = null;
  const restorePanelHome = () => {
    if (!panelHome) return;
    const {panel, parent, next} = panelHome;
    panelHome = null;
    panel.classList.remove('mk-fullscreen-card-settings');
    ['left', 'top', 'bottom', 'width'].forEach(key => { panel.style[key] = ''; });
    if (parent) parent.insertBefore(panel, next && next.parentNode === parent ? next : null);
  };
  // In full screen the popup runs from just below the viewer's toolbar to the bottom of the screen.
  const placeFullscreenPanel = panel => {
    const fullscreen = document.fullscreenElement;
    if (!fullscreen) return;
    const toolbar = Array.from(fullscreen.querySelectorAll('.viewer-create-panel'))
      .find(element => element.getClientRects().length && element.getBoundingClientRect().height > 0);
    const box = toolbar?.getBoundingClientRect();
    Object.assign(panel.style, {
      left: `${Math.round(box ? box.left : 12)}px`,
      top: `${Math.round(box ? box.bottom + 8 : 12)}px`,
      bottom: '12px',
      width: 'min(420px, 40vw)',
    });
  };
  window.addEventListener('resize', () => { if (openPanel?.classList.contains('mk-fullscreen-card-settings')) placeFullscreenPanel(openPanel); });
  const placePanel = panel => {
    const settingsCard = panel.closest('.tab-pane')?.querySelector('.row > div:first-child .card');
    const tabs = document.querySelector('#bookmark_selector .nav-tabs');
    if (settingsCard) { const rect = settingsCard.getBoundingClientRect(); panel.style.left = `${rect.left}px`; panel.style.width = `${rect.width}px`; }
    if (tabs) panel.style.top = `${tabs.getBoundingClientRect().bottom + 8}px`;
  };
  // Switch the popup between adding stickers and editing one legend card.
  const setCardMode = (panel, card) => {
    currentCard = card;
    panel.dataset.cardMode = card ? '1' : '0';
    const intro = panel.querySelector('p');
    if (intro) {
      if (!intro.dataset.addText) intro.dataset.addText = intro.textContent;
      intro.textContent = card ? 'Choose a legend in the card, edit its text or settings, then apply the changes to the card.' : intro.dataset.addText;
    }
    // The transparent-card checkbox only belongs to Legend Card Settings.
    const transparentRow = panel.querySelector('[data-legend-card-only]');
    if (transparentRow) transparentRow.style.display = card ? '' : 'none';
    const transparent = panel.querySelector('[data-legend-card-transparent]');
    if (transparent) transparent.checked = !!card && String(card.overrides?.[CARD_TRANSPARENT]) === '1';
    const heading = panel.querySelector('h3');
    if (heading) {
      if (!heading.dataset.addText) heading.dataset.addText = heading.textContent;
      heading.textContent = card ? 'Legend Card Settings' : heading.dataset.addText;
    }
  };
  window.mkLegendMenu = {
    close() {
      if (openPanel) { openPanel.classList.remove('is-open'); openPanel.setAttribute('aria-hidden', 'true'); openPanel = null; }
      restorePanelHome();
    },
    showContextMenu(event, options) {
      document.querySelector('.mk-legend-context-menu')?.remove();
      const menu = document.createElement('div');
      menu.className = 'mk-legend-context-menu';
      menu.style.cssText = 'position:fixed;z-index:10000;min-width:130px;width:max-content;background:#fff;border:1px solid #b8c4d2;border-radius:6px;box-shadow:0 5px 18px #0002;padding:4px;font:13px Arial,sans-serif;color:#172436';
      menu.style.left = `${Math.min(event.clientX + 5, window.innerWidth - 150)}px`;
      menu.style.top = `${Math.min(event.clientY + 5, window.innerHeight - 80)}px`;
      const size = document.createElement('div');
      size.textContent = 'Size  ›';
      size.style.cssText = 'position:relative;padding:7px 10px;cursor:pointer;border-radius:4px';
      const submenu = document.createElement('div');
      submenu.style.cssText = 'display:none;position:absolute;left:100%;top:-5px;width:190px;background:#fff;border:1px solid #b8c4d2;border-radius:6px;box-shadow:0 5px 18px #0002;padding:10px;box-sizing:border-box';
      const label = document.createElement('label');
      label.textContent = 'Relative size';
      label.style.cssText = 'display:block;font-weight:600;margin-bottom:6px';
      const input = document.createElement('input');
      input.type = 'number'; input.min = '0'; input.max = '3000'; input.step = '1'; input.required = true;
      input.value = String(Math.round(Number(options.getPercent?.()) || 0));
      input.style.cssText = 'width:75px;padding:5px;border:1px solid #b8c4d2;border-radius:4px';
      const percent = document.createElement('span'); percent.textContent = ' %';
      const button = document.createElement('button');
      button.type = 'button'; button.textContent = 'Change Size';
      button.style.cssText = 'display:block;margin-top:9px;padding:6px 9px;background:#2563eb;color:white;border:0;border-radius:4px;cursor:pointer';
      button.addEventListener('click', e => {
        e.stopPropagation();
        const value = Number(input.value);
        if (!input.checkValidity() || !Number.isFinite(value) || value < 0 || value > 3000) {
          input.reportValidity(); return;
        }
        options.setPercent(value);
        menu.remove();
      });
      input.addEventListener('keydown', e => {
        if (e.key !== 'Enter') return;
        e.preventDefault();
        e.stopPropagation();
        button.click();
      });
      input.addEventListener('click', e => e.stopPropagation());
      submenu.append(label, input, percent, button);
      size.appendChild(submenu);
      size.addEventListener('mouseenter', () => { input.value = String(Math.round(Number(options.getPercent()) || 0)); submenu.style.display = 'block'; size.style.background = '#eef4ff'; });
      size.addEventListener('mouseleave', () => { submenu.style.display = 'none'; size.style.background = ''; });
      const remove = document.createElement('div');
      remove.textContent = 'Delete';
      remove.style.cssText = 'padding:7px 10px;cursor:pointer;border-radius:4px';
      remove.addEventListener('mouseenter', () => { remove.style.background = '#eef4ff'; });
      remove.addEventListener('mouseleave', () => { remove.style.background = ''; });
      remove.addEventListener('click', e => { e.stopPropagation(); options.delete(); menu.remove(); });
      if (typeof options.settings === 'function') {
        const settings = document.createElement('div');
        settings.textContent = 'Show Settings';
        settings.style.cssText = 'padding:7px 10px;cursor:pointer;border-radius:4px';
        settings.addEventListener('mouseenter', () => { settings.style.background = '#eef4ff'; });
        settings.addEventListener('mouseleave', () => { settings.style.background = ''; });
        settings.addEventListener('click', e => { e.stopPropagation(); menu.remove(); options.settings(); });
        menu.append(settings);
      }
      if (typeof options.getPercent === 'function') menu.append(size);
      menu.append(remove);
      (document.fullscreenElement || document.body).appendChild(menu);
      if (menu.getBoundingClientRect().right > window.innerWidth - 195) submenu.style.left = 'auto', submenu.style.right = '100%';
      const dismiss = e => { if (!menu.contains(e.target)) { menu.remove(); document.removeEventListener('pointerdown', dismiss, true); } };
      setTimeout(() => document.addEventListener('pointerdown', dismiss, true), 0);
      return menu;
    },
    toggle(id, morePopup, api) {
      const panel = document.getElementById(id);
      if (!panel) return;
      if (openPanel === panel) { this.close(); return; }
      this.close();
      morePopup?.classList.remove('is-open');
      morePopup?.setAttribute('aria-hidden', 'true');
      currentApi = api;
      init(panel);
      setCardMode(panel, null);
      const selected = currentApi?.getSelectedLegend?.();
      const context = currentApi?.getLegendContext?.() || {};
      const choices = refreshGallery(panel, context, selected);
      panel.dataset.editing = selected ? '1' : '0';
      panel.querySelector('[data-legend-add]').textContent = selected ? 'Update selected legend' : 'Add to pathway';
      panel.querySelector('[data-legend-source]').value = selected?.source === 'outline' ? 'outline' : 'fill';
      panel.querySelector('[data-legend-source]').disabled = !!selected && isGradient(selected.templateId);
      placePanel(panel);
      panel.classList.add('is-open'); panel.setAttribute('aria-hidden', 'false'); openPanel = panel;
      const comparisonCount = choices.keys().next().value;
      const comparisonTemplate = comparisonCount ? `mk_${comparisonCount}comparison_sticker_template` : '';
      const previous = panel.dataset.templateId;
      const fallback = catalog.find(item => panel.querySelector(`[data-template-id="${item.id}"]`)?.style.display !== 'none')?.id || catalog[0].id;
      select(panel, selected?.templateId || comparisonTemplate || (previous && visibleTemplate(previous, context, choices) ? previous : fallback), selected?.labels || null);
    },
    // Right-click > Show Settings on a legend card. card: {context, overrides (flat), apply(flat)}.
    openCardSettings(id, api, card) {
      const panel = document.getElementById(id);
      if (!panel || !card) return;
      this.close();
      currentApi = api;
      init(panel);
      setCardMode(panel, {...card, overrides: cardOverrideEntries(card.overrides)});
      const context = currentCard.context || {};
      const inCard = cardItems(context, currentCard.overrides).map(item => item.id);
      panel.querySelectorAll('[data-template-id]').forEach(btn => {
        const id = btn.dataset.templateId;
        btn.style.display = inCard.includes(id) ? '' : 'none';
        btn.disabled = false;
        btn.lastElementChild.textContent = byId.get(id).title;
        if (inCard.includes(id)) {
          const settings = cardStickerSettings(id, context, currentCard.overrides);
          btn.querySelector('.mk-legend-choice-art').innerHTML = templateSvg(settings.drawItem, settings.labels, context, settings.source);
        }
      });
      panel.dataset.editing = '0';
      panel.querySelector('[data-legend-add]').textContent = 'Apply to card';
      panel.querySelector('[data-legend-source]').disabled = false;
      const fullscreen = document.fullscreenElement;
      if (fullscreen) {
        // Unlike the other side popups, card settings stay usable in full screen.
        if (!fullscreen.contains(panel)) {
          panelHome = {panel, parent: panel.parentNode, next: panel.nextSibling};
          fullscreen.appendChild(panel);
        }
        panel.classList.add('mk-fullscreen-card-settings');
        placeFullscreenPanel(panel);
      } else placePanel(panel);
      panel.classList.add('is-open'); panel.setAttribute('aria-hidden', 'false'); openPanel = panel;
      select(panel, inCard.includes(panel.dataset.templateId) ? panel.dataset.templateId : inCard[0]);
    },
    render(id, labels, context, source) { const item = byId.get(id); return item ? templateSvg(item, labels || {}, context || {}, source || 'fill') : ''; },
    // {markup, width, height, columns}. options: {columns} to redraw a placed card, or
    // {width, height, prefer: 'width' | 'height'} for the packing nearest a dragged size.
    legendCard(context, options) { return legendCard(context || {}, options || {}); },
  };
  document.addEventListener('keydown', event => { if (event.key === 'Escape') window.mkLegendMenu.close(); });
  document.addEventListener('shown.bs.tab', () => window.mkLegendMenu.close());
  // Entering or leaving full screen changes where the card settings popup can be drawn.
  document.addEventListener('fullscreenchange', () => { if (openPanel?.dataset.cardMode === '1' || panelHome) window.mkLegendMenu.close(); });
})();
