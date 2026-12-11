"""Placement of Multi-Comparison PTM "tags" (site label + icon drawn outside the PTM).

Shared by the SVG viewer (KEGG, WikiPathways, Kinase-Substrate, Figure Creation) and the
CST viewer. Injected as plain JavaScript, like ``mk_ptm_layout.PTM_SHAPE_JS``.
See docs/multi_comparison_ptm_labels_outside_plan.md.
"""

# A tag may cover at most this share of its own area with other objects.
MC_TAG_MAX_OVERLAP = 0.10

PTM_TAG_LAYOUT_JS = r"""
const mkPtmTagLayout = (() => {
  const MAX_OVERLAP = %(max_overlap)s;
  // Label sides tried for each slot, the slot's usual side first.
  const SLOT_SIDES = {
    N1: ['upLeft', 'above', 'left'], N2: ['above', 'upLeft', 'upRight'], N3: ['upRight', 'above', 'right'],
    S1: ['downLeft', 'below', 'left'], S2: ['below', 'downLeft', 'downRight'], S3: ['downRight', 'below', 'right'],
    W1: ['left', 'upLeft', 'downLeft'], W2: ['left', 'downLeft', 'upLeft'],
    E1: ['right', 'upRight', 'downRight'], E2: ['right', 'downRight', 'upRight'],
  };
  let measureContext = null;
  const textWidth = (text, size, family) => {
    const value = String(text || '');
    const fontSize = Number(size) || 10;
    try {
      measureContext = measureContext || document.createElement('canvas').getContext('2d');
      measureContext.font = `${fontSize}px ${family || 'Arial'}`;
      return measureContext.measureText(value).width;
    } catch (_) {
      return value.length * fontSize * 0.6;
    }
  };
  const area = (r) => Math.max(0, r.w) * Math.max(0, r.h);
  const intersect = (a, b) => {
    const w = Math.min(a.x + a.w, b.x + b.w) - Math.max(a.x, b.x);
    const h = Math.min(a.y + a.h, b.y + b.h) - Math.max(a.y, b.y);
    return w > 0 && h > 0 ? w * h : 0;
  };
  // Size of a tag: label, a gap, then the icon on the right.
  const tagSize = ({ label, labelSize, labelFont, iconSize, hasIcon }) => {
    const fontSize = Number(labelSize) || 10;
    const labelWidth = label ? textWidth(label, fontSize, labelFont) : 0;
    const icon = hasIcon ? (Number(iconSize) || fontSize) : 0;
    const gap = label && icon ? fontSize * 0.25 : 0;
    return { w: labelWidth + gap + icon, h: Math.max(label ? fontSize * 1.1 : 0, icon), labelWidth, gap, icon };
  };
  // Tag rectangle on one side of the PTM shape rectangle.
  const tagRect = (side, shape, size, pad = 1.5) => {
    const cx = shape.x + shape.w / 2;
    const cy = shape.y + shape.h / 2;
    switch (side) {
      case 'left': return { x: shape.x - pad - size.w, y: cy - size.h / 2, w: size.w, h: size.h };
      case 'right': return { x: shape.x + shape.w + pad, y: cy - size.h / 2, w: size.w, h: size.h };
      case 'above': return { x: cx - size.w / 2, y: shape.y - pad - size.h, w: size.w, h: size.h };
      case 'below': return { x: cx - size.w / 2, y: shape.y + shape.h + pad, w: size.w, h: size.h };
      case 'upLeft': return { x: shape.x - size.w, y: shape.y - size.h * 0.85, w: size.w, h: size.h };
      case 'upRight': return { x: shape.x + shape.w, y: shape.y - size.h * 0.85, w: size.w, h: size.h };
      case 'downLeft': return { x: shape.x - size.w, y: shape.y + shape.h - size.h * 0.15, w: size.w, h: size.h };
      case 'downRight': return { x: shape.x + shape.w, y: shape.y + shape.h - size.h * 0.15, w: size.w, h: size.h };
      default: return { x: cx - size.w / 2, y: shape.y - pad - size.h, w: size.w, h: size.h };
    }
  };
  // Tag beside a shape centred at (cx, cy) in the direction (ux, uy): it starts at the far side for
  // rightward directions, ends there for leftward ones, and is centred for up/down (CST labels).
  const tagRectToward = (cx, cy, ux, uy, halfW, halfH, size, gap = 1.5) => {
    const reach = Math.abs(ux) * halfW + Math.abs(uy) * halfH + gap;
    const bx = cx + ux * reach;
    const by = cy + uy * reach;
    const x = Math.abs(ux) < 0.24 ? bx - size.w / 2 : (ux > 0 ? bx : bx - size.w);
    const y = Math.abs(uy) > 0.58 ? (uy > 0 ? by : by - size.h) : by - size.h / 2;
    return { x, y, w: size.w, h: size.h };
  };
  // Obstacles: {rect, kind, owner}. kind is 'box' (protein box / node), 'ptm' (PTM shape),
  // 'tag' (another PTM's label+icon) or 'object' (metabolite, text, badge). A PTM shape may touch
  // its own box (owner === ownerId); its tag may not cover it.
  //
  // candidates: [{key, shape}] in priority order. Returns the first candidate whose shape covers at
  // most MAX_OVERLAP of other boxes/PTMs and whose tag covers at most MAX_OVERLAP of its area and no other tag.
  // If none is clear, returns the least-covered candidate with crowded: true.
  const choose = ({ candidates, size, obstacles, ownerId }) => {
    let best = null;
    for (const candidate of candidates) {
      const shape = candidate.shape;
      let shapeHit = 0;
      for (const o of obstacles) {
        if ((o.kind === 'box' && o.owner !== ownerId) || o.kind === 'ptm') shapeHit += intersect(shape, o.rect);
      }
      for (const side of SLOT_SIDES[candidate.key] || ['above']) {
        const tag = tagRect(side, shape, size);
        let covered = 0;
        let tagHit = 0;
        for (const o of obstacles) {
          const a = intersect(tag, o.rect);
          if (!a) continue;
          covered += a;
          if (o.kind === 'tag') tagHit += a;
        }
        const ratio = covered / Math.max(1e-6, area(tag));
        const shapeRatio = shapeHit / Math.max(1e-6, area(shape));
        const heavy = shapeRatio > MAX_OVERLAP || tagHit > 0.5 || ratio > MAX_OVERLAP;
        const result = { key: candidate.key, shape, side, tag, ratio, crowded: heavy };
        if (!heavy) return result;
        const score = ratio + (shapeRatio > MAX_OVERLAP ? 10 : 0) + (tagHit > 0.5 ? 5 : 0);
        if (!best || score < best.score) best = Object.assign(result, { score });
      }
    }
    return best;
  };
  // Inside a wide Multi-Comparison PTM: site label on the left, icon on the right, the pair
  // centred on (cx, cy) as one object. Works on live SVG elements (text or image); either may be null.
  const isShown = (el) => !!el && el.isConnected !== false && el.style?.display !== 'none'
    && el.getAttribute('display') !== 'none' && el.getAttribute('visibility') !== 'hidden';
  const isImage = (el) => String(el?.localName || '').toLowerCase() === 'image';
  // Width of the drawn box, and how far that box starts left of the element's x (text side bearing).
  const elementExtent = (el, fallbackSize) => {
    if (isImage(el)) return { w: Number(el.getAttribute('width')) || fallbackSize, lead: 0 };
    try {
      const box = el.getBBox();
      const lead = box.x - (Number(el.getAttribute('x')) || 0);
      if (box.width > 0) return { w: box.width, lead: Number.isFinite(lead) ? lead : 0 };
    } catch (_) {}
    return { w: textWidth(el.textContent, Number(el.getAttribute('font-size')) || fallbackSize, el.getAttribute('font-family')), lead: 0 };
  };
  const centerTextY = (el, cy) => {
    el.removeAttribute('dominant-baseline');
    const fontSize = Number(el.getAttribute('font-size')) || 10;
    el.setAttribute('y', (cy + fontSize * 0.35).toFixed(3));
    try {
      const box = el.getBBox();
      if (box && box.height > 0) el.setAttribute('y', (cy + fontSize * 0.35 + cy - (box.y + box.height / 2)).toFixed(3));
    } catch (_) {}
  };
  // Text drawn by svg.js keeps its own x on each <tspan>: move those with the <text>.
  const setTextX = (el, x) => {
    el.setAttribute('x', x.toFixed(3));
    if (el.querySelectorAll) el.querySelectorAll('tspan[x]').forEach((span) => span.setAttribute('x', x.toFixed(3)));
  };
  const centerPair = (label, icon, cx, cy) => {
    if (!Number.isFinite(cx) || !Number.isFinite(cy)) return;
    const hasLabel = isShown(label);
    const hasIcon = isShown(icon);
    const fontSize = Number(label?.getAttribute('font-size')) || Number(icon?.getAttribute('font-size')) || 10;
    [label, icon].forEach((el) => {
      if (!el) return;
      el.setAttribute('data-mk-pair-cx', cx.toFixed(3));
      el.setAttribute('data-mk-pair-cy', cy.toFixed(3));
      if (!isImage(el)) el.setAttribute('text-anchor', 'start');
    });
    // Anchor at start first so the measured side bearing matches the final placement.
    const labelBox = hasLabel ? elementExtent(label, fontSize) : { w: 0, lead: 0 };
    const iconBox = hasIcon ? elementExtent(icon, fontSize) : { w: 0, lead: 0 };
    const gap = hasLabel && hasIcon ? fontSize * 0.25 : 0;
    const left = cx - (labelBox.w + gap + iconBox.w) / 2;
    if (label) {
      setTextX(label, left - labelBox.lead);
      centerTextY(label, cy);
    }
    if (icon) {
      const iconLeft = hasLabel ? left + labelBox.w + gap : cx - iconBox.w / 2;
      if (isImage(icon)) {
        icon.setAttribute('x', iconLeft.toFixed(3));
        const height = Number(icon.getAttribute('height')) || iconBox.w;
        icon.setAttribute('y', (cy - height / 2).toFixed(3));
      } else {
        setTextX(icon, iconLeft - iconBox.lead);
        centerTextY(icon, cy);
      }
    }
  };
  return { MAX_OVERLAP, SLOT_SIDES, textWidth, intersect, tagSize, tagRect, tagRectToward, choose, centerPair };
})();
""" % {"max_overlap": MC_TAG_MAX_OVERLAP}
