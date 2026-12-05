"""Independent spatial requirements for the synthetic circular PTM fixtures.

Use actual viewport rectangles so SVG transforms and zoom share one coordinate
system. Identity comes from DOM IDs, never from choosing the nearest shape.
"""
import math


def ptm_inventory_assertion(bodies, expected):
    actual = sorted((body.get("dataset_id"), body.get("site"), body.get("shape")) for body in bodies)
    return {"assertion": "Rendered dataset/site/shape inventory matches the independent ledger",
            "actual": actual, "expected": sorted(expected), "passed": actual == sorted(expected)}


def ptm_separation_assertion(bodies, minimum_clearance=2.0):
    """Check actual viewport body bounds, including stroke and SVG scaling.

    This conservative envelope test does not reuse production candidate search,
    snap positions or collision code. Missing ownership/geometry is an error.
    Inventory/count assertions must separately prevent empty-output false passes.
    """
    boxes, violations = [], []
    seen = set()
    for body in bodies:
        if not all(body.get(key) for key in ("id", "observation_id", "dataset_id")):
            raise ValueError("Rendered PTM body is missing its ownership identity")
        if body["id"] in seen:
            raise ValueError("Duplicate rendered PTM body identity")
        seen.add(body["id"])
        box = body["bounds"]
        scale, stroke = body["scale"], body["stroke_width"]
        if (not all(math.isfinite(value) for value in [*box.values(), scale, stroke])
                or box["width"] <= 0 or box["height"] <= 0 or scale <= 0 or stroke < 0):
            raise ValueError("Invalid rendered PTM viewport geometry")
        margin = stroke * scale / 2
        boxes.append({"id": body["id"], "observation_id": body["observation_id"],
                      "dataset_id": body["dataset_id"], "scale": scale,
                      "left": box["x"] - margin, "right": box["x"] + box["width"] + margin,
                      "top": box["y"] - margin, "bottom": box["y"] + box["height"] + margin})
    for index, a in enumerate(boxes):
        for b in boxes[index + 1:]:
            gap = minimum_clearance * max(a["scale"], b["scale"])
            separated = (a["right"] + gap <= b["left"] + .01 or b["right"] + gap <= a["left"] + .01
                         or a["bottom"] + gap <= b["top"] + .01 or b["bottom"] + gap <= a["top"] + .01)
            if not separated:
                violations.append({"first": a["id"], "second": b["id"],
                                   "datasets": [a["dataset_id"], b["dataset_id"]], "required_screen_gap": gap})
    return {"assertion": "All rendered PTM bodies have stroke-aware clearance across datasets and protein nodes",
            "actual": violations, "expected": [], "passed": not violations, "geometry_evidence": boxes}


def geometry_assertions(browser):
    glyphs = browser['glyphs']
    failures = {k: [] for k in ['label', 'symbol', 'fill', 'outline']}
    details = []
    web = browser.get('backend') == 'web'
    for placement in browser['auto_ptm_placements']:
        identity = placement['id']
        if web:
            body = [g for g in glyphs if g['attributes'].get('data-type') == 'ptm-shape' and g['attributes'].get('data-id') == identity]
            labels = [g for g in glyphs if g['attributes'].get('data-id') == identity.removesuffix('_shape') + '_label' or (g['attributes'].get('data-type') == 'ptm-internal-label' and g['attributes'].get('data-ptm-shape-id') == identity)]
            symbols = [g for g in glyphs if g['attributes'].get('data-id') == identity.removesuffix('_shape') + '_symbol']
            fills = [g for g in glyphs if g['attributes'].get('data-type') == 'ptm-shape-segment' and g['attributes'].get('data-ptm-shape-id') == identity]
            outlines = [g for g in glyphs if g['attributes'].get('data-type') == 'ptm-shape-outline' and g['attributes'].get('data-ptm-shape-id') == identity]
        else:
            owned = [g for g in glyphs if g['attributes'].get('data-ptm-id') == identity]
            body = [g for g in owned if g['attributes'].get('data-role') == 'ptm-body' and g['tag'] != 'image']
            labels = [g for g in owned if g['attributes'].get('data-role') == 'ptm-label']
            symbols = [g for g in owned if g['tag'] == 'image']
            outlines = [g for g in glyphs if f'_{identity}_' in g['attributes'].get('clip-path', '') and g['attributes'].get('stroke') not in {None, 'none', 'transparent'}]
            # CST fill paths have no IDs. Its emitted DOM block is fill paths,
            # identified clipped outlines, body, symbol, label. Preserve that
            # structural association; proximity would conceal displaced fills.
            end = min((g['dom_index'] for g in outlines), default=-1)
            previous = max((g['dom_index'] for g in glyphs if g['dom_index'] < end and g['attributes'].get('data-role') == 'ptm-label'), default=-1)
            fills = [g for g in glyphs if previous < g['dom_index'] < end and g['tag'] == 'path' and g['attributes'].get('fill') not in {None, 'none', 'transparent'}]
        if len(body) != 1:
            for key in failures: failures[key].append(placement['siteLabel'])
            details.append({'site': placement['siteLabel'], 'error': 'Expected exactly one identity-associated body'})
            continue
        b = body[0]['screen_bbox']
        size = max(b['width'], b['height'])
        if size <= 0 or not all(math.isfinite(v) for v in b.values()):
            raise ValueError('Invalid PTM viewport geometry')
        def box(g):
            return g['screen_bbox']
        def gap(a, other):
            return math.hypot(max(a['x']-other['x']-other['width'], other['x']-a['x']-a['width'], 0), max(a['y']-other['y']-other['height'], other['y']-a['y']-a['height'], 0)) / size
        def center_distance(a):
            return math.hypot(a['x']+a['width']/2-b['x']-b['width']/2, a['y']+a['height']/2-b['y']-b['height']/2) / size
        def bounded(a):
            return a['x'] >= b['x']-.05*size and a['y'] >= b['y']-.05*size and a['x']+a['width'] <= b['x']+b['width']+.05*size and a['y']+a['height'] <= b['y']+b['height']+.05*size
        label_gaps = [round(gap(box(g), b), 4) for g in labels]
        symbol_offsets = [round(center_distance(box(g)), 4) for g in symbols]
        # Regulatory annotations in the hand-authored site fixture independently
        # require symbols on 20,30,50; site 10/40 have none. Alignment site10
        # is unannotated. Do not take expected symbol existence from the renderer.
        expected_symbol = placement['siteLabel'] in {'20', '30', '50'}
        valid = {'label': len(labels) == 1 and label_gaps[0] <= .5,
                 'symbol': (len(symbols) == 1 and symbol_offsets[0] <= .15 and bounded(box(symbols[0]))) if expected_symbol else len(symbols) == 0}
        for key, parts in [('fill', fills), ('outline', outlines)]:
            boxes = [box(g) for g in parts]
            if boxes:
                union = {'x': min(a['x'] for a in boxes), 'y': min(a['y'] for a in boxes)}
                union.update(width=max(a['x']+a['width'] for a in boxes)-union['x'], height=max(a['y']+a['height'] for a in boxes)-union['y'])
                valid[key] = len(parts) == 2 and all(bounded(a) for a in boxes) and all(abs(union[k]-b[k])/size <= .05 for k in b)
            else: valid[key] = False
        for key, passed in valid.items():
            if not passed: failures[key].append(placement['siteLabel'])
        details.append({'site': placement['siteLabel'], 'body': b, 'label_gap_in_diameters': label_gaps, 'symbol_center_offset_in_diameters': symbol_offsets, 'components': {k: [{'id':g['attributes'].get('data-id'), 'dom_index':g['dom_index'], 'bounds':box(g)} for g in v] for k,v in [('label',labels),('symbol',symbols),('fill',fills),('outline',outlines)]}, 'passed':valid})
    names = {'label':'PTM labels adjacent to their own bodies (gap <= 0.5 diameter)', 'symbol':'PTM annotation symbols centered in their own bodies (offset <= 0.15 diameter)', 'fill':'PTM comparison fills cover their own bodies (5% tolerance)', 'outline':'PTM comparison outlines cover their own bodies (5% tolerance)'}
    return [{'assertion': names[k], 'actual': v, 'expected': [], 'passed': not v, 'geometry_evidence': details} for k,v in failures.items()]
