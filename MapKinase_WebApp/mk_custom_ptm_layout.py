"""Portable PTM arrangements, matched to the current inventory by pooled rank."""
import math

SLOTS = ('N1','N2','N3','S1','S2','S3','W1','W2','E1','E2')


def _number(value):
    if isinstance(value, bool):
        return None
    try:
        result = float(value)
        return result if math.isfinite(result) and abs(result) <= 1_000_000 else None
    except (TypeError, ValueError):
        return None


def sanitize_ptm_layout(raw):
    if not isinstance(raw, dict):
        return None
    result = {'version': 1, 'enabled': raw.get('enabled') is not False,
              'placements': [], 'hidden_ranks': []}
    seen = set()
    placements = raw.get('placements', [])
    for item in placements[:2000] if isinstance(placements, (list, tuple)) else []:
        if not isinstance(item, dict):
            continue
        rank = item.get('rank')
        dx, dy = _number(item.get('dx')), _number(item.get('dy'))
        if type(rank) is not int or not 0 <= rank < 100_000 or rank in seen or dx is None or dy is None:
            continue
        seen.add(rank)
        entry = {'rank': rank, 'dx': dx, 'dy': dy}
        if item.get('slot') in SLOTS:
            entry['slot'] = item['slot']
        for key in ('label_dx','label_dy','symbol_dx','symbol_dy'):
            value = _number(item.get(key))
            if value is not None:
                entry[key] = value
        if item.get('label_centering') in ('left','center','right'):
            entry['label_centering'] = item['label_centering']
        for key in ('label_anchor','symbol_anchor'):
            if item.get(key) is True:
                entry[key] = True
        result['placements'].append(entry)
    hidden = raw.get('hidden_ranks', [])
    if isinstance(hidden, (list, tuple)):
        result['hidden_ranks'] = sorted({rank for rank in hidden[:2000] if type(rank) is int and 0 <= rank < 100_000})
    return result


def layout_from_snapshot(protbox, protein, stretch=1):
    """Fallback for server snapshots; live viewers supply their actual geometry."""
    cx = float(protbox.get('x', 0)) + float(protbox.get('width', 46))/2
    cy = round(float(protbox.get('y', 0))*stretch) + float(protbox.get('height', 17))/2
    uid = protbox.get('selected_uniprot') or next(iter(protbox.get('proteins') or []), '')
    overrides = (protbox.get('ptm_overrides') or {}).get(uid, {})
    result = {'enabled': True, 'placements': [], 'hidden_ranks': []}
    for rank, (key, ptm) in enumerate((protein.get('PTMs') or {}).items()):
        values = {**ptm, **(overrides.get(key) or {})}
        if values.get('hidden'):
            result['hidden_ranks'].append(rank)
            continue
        x, y = _number(values.get('shape_x')), _number(values.get('shape_y'))
        if x is None or y is None:
            continue
        factor = 1 if values.get('coordinate_space') == 'viewer' else stretch
        item = {'rank': rank, 'dx': x-cx, 'dy': y*factor-cy, 'slot': values.get('ptm_position')}
        for part in ('label','symbol'):
            px, py = _number(values.get(part+'_x')), _number(values.get(part+'_y'))
            if px is not None and py is not None:
                item[part+'_dx'], item[part+'_dy'] = px-x, (py-y)*factor
        item['label_centering'] = values.get('label_centering')
        result['placements'].append(item)
    return sanitize_ptm_layout(result)


def apply_ranked_ptm_layout(protbox, uid, ptms, positions, limit, label_defaults, stretch=1, snap_radius=5):
    """Apply saved ranks first, then assign additional PTMs to free named slots."""
    layout = sanitize_ptm_layout(protbox.get('ptm_layout')) or {'enabled': True, 'placements': [], 'hidden_ranks': []}
    items = list(ptms.items())
    cx = float(protbox.get('x', 0)) + float(protbox.get('width', 46))/2
    cy = round(float(protbox.get('y', 0))*stretch) + float(protbox.get('height', 17))/2
    saved = {item['rank']: item for item in layout['placements'] if item['rank'] < len(items)}
    hidden = set(layout['hidden_ranks'])
    occupied = set()
    overrides = {}
    for rank, item in saved.items():
        if rank in hidden or not layout['enabled']:
            continue
        x, y = cx+item['dx'], cy+item['dy']
        slot = item.get('slot')
        if slot in positions and slot not in occupied:
            occupied.add(slot)
        else:
            slot = None
        # A freely moved body can still occupy one of this protein's snap points.
        for candidate, point in positions.items():
            if math.hypot(x-point[0], y-point[1]) <= snap_radius:
                occupied.add(candidate)
        key, _ = items[rank]
        defaults = label_defaults.get(slot, (0, -6, 'center'))
        overrides[key] = {'hidden': False, 'coordinate_space': 'viewer',
                          'shape_x': x, 'shape_y': y, 'ptm_position': slot,
                          'label_x': x+item.get('label_dx', defaults[0]),
                          'label_y': y+item.get('label_dy', defaults[1]),
                          'label_centering': item.get('label_centering', defaults[2]),
                          'label_svg_anchor': item.get('label_anchor') is True,
                          'symbol_svg_anchor': item.get('symbol_anchor') is True,
                          'symbol_x': x+item.get('symbol_dx', 0), 'symbol_y': y+item.get('symbol_dy', 0)}
    for rank, (key, _) in enumerate(items):
        if key in overrides:
            continue
        slot = next((slot for slot in positions if slot not in occupied), None)
        if not layout['enabled'] or rank in hidden or rank >= limit or slot is None:
            overrides[key] = {'hidden': True, 'layout_omitted': rank not in hidden}
            continue
        occupied.add(slot)
        x, y = positions[slot]
        dx, dy, center = label_defaults.get(slot, (0, -6, 'center'))
        overrides[key] = {'hidden': False, 'coordinate_space': 'viewer', 'ptm_position': slot,
                          'shape_x': x, 'shape_y': y, 'label_x': x+dx, 'label_y': y+dy,
                          'label_centering': center, 'symbol_x': x, 'symbol_y': y}
    protbox.setdefault('ptm_overrides', {})[uid] = overrides
