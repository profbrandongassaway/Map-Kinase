"""Checks for the Multi-Comparison PTM tag placement rules (mk_ptm_tag_layout.PTM_TAG_LAYOUT_JS).

The rules run in the browser; this runs the same JavaScript in Node with fixed rectangles.
Skipped when Node is not installed.
"""

import json
import shutil
import subprocess
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from MapKinase_WebApp.mk_ptm_tag_layout import MC_TAG_MAX_OVERLAP, PTM_TAG_LAYOUT_JS  # noqa: E402

_CASES = r"""
const out = {};
const size = { w: 20, h: 8, labelWidth: 14, gap: 2, icon: 4 };
const shapeAt = (x, y) => ({ x: x - 5, y: y - 5, w: 10, h: 10 });
const box = { rect: { x: 100, y: 100, w: 46, h: 17 }, kind: 'box', owner: 'own' };
// 1. Nothing in the way: the preferred slot and its usual side are kept.
let pick = mkPtmTagLayout.choose({ candidates: [{ key: 'N1', shape: shapeAt(109, 96) }, { key: 'E1', shape: shapeAt(150, 105) }],
  size, obstacles: [box], ownerId: 'own' });
out.free = { key: pick.key, side: pick.side, crowded: pick.crowded };
// 2. A neighbour covers N1's tag (both sides tried): the next slot is used.
const neighbour = { rect: { x: 60, y: 70, w: 60, h: 26 }, kind: 'box', owner: 'other' };
pick = mkPtmTagLayout.choose({ candidates: [{ key: 'N1', shape: shapeAt(109, 96) }, { key: 'E1', shape: shapeAt(150, 105) }],
  size, obstacles: [box, neighbour], ownerId: 'own' });
out.blocked = { key: pick.key, crowded: pick.crowded };
// 3. The usual side is blocked but another side of the same slot is clear.
const leftBlock = { rect: { x: 70, y: 80, w: 24, h: 14 }, kind: 'object' };
pick = mkPtmTagLayout.choose({ candidates: [{ key: 'N1', shape: shapeAt(109, 96) }], size, obstacles: [box, leftBlock], ownerId: 'own' });
out.otherSide = { key: pick.key, side: pick.side, crowded: pick.crowded };
// 4. Touching another tag at all is not allowed.
pick = mkPtmTagLayout.choose({ candidates: [{ key: 'E1', shape: shapeAt(150, 105) }],
  size, obstacles: [box, { rect: { x: 160, y: 100, w: 3, h: 3 }, kind: 'tag' }], ownerId: 'own' });
out.tagTouch = { side: pick.side, crowded: pick.crowded };
// 5. Everything is covered: the least-covered choice is returned and flagged.
const wall = { rect: { x: 0, y: 0, w: 400, h: 400 }, kind: 'object' };
pick = mkPtmTagLayout.choose({ candidates: [{ key: 'N1', shape: shapeAt(109, 96) }, { key: 'E1', shape: shapeAt(150, 105) }],
  size, obstacles: [box, wall], ownerId: 'own' });
out.crowded = { crowded: pick.crowded, hasKey: !!pick.key };
// 6. Up to the threshold is fine, just over it is not.
const tagArea = size.w * size.h;
const rightTag = mkPtmTagLayout.tagRect('right', shapeAt(150, 105), size);
const sliver = (share) => ({ rect: { x: rightTag.x, y: rightTag.y, w: rightTag.w, h: rightTag.h * share }, kind: 'object' });
pick = mkPtmTagLayout.choose({ candidates: [{ key: 'E1', shape: shapeAt(150, 105) }], size, obstacles: [box, sliver(MAX - 0.01)], ownerId: 'own' });
out.under = { side: pick.side, crowded: pick.crowded };
pick = mkPtmTagLayout.choose({ candidates: [{ key: 'E1', shape: shapeAt(150, 105) }], size, obstacles: [box, sliver(MAX + 0.05)], ownerId: 'own' });
out.over = { side: pick.side };
// 7. Direction-based tags (CST): right of the shape when pointing right, ending at it when pointing left.
const right = mkPtmTagLayout.tagRectToward(50, 50, 1, 0, 5, 5, size, 1);
const left = mkPtmTagLayout.tagRectToward(50, 50, -1, 0, 5, 5, size, 1);
const up = mkPtmTagLayout.tagRectToward(50, 50, 0, -1, 5, 5, size, 1);
out.toward = { rightX: right.x, leftEnd: left.x + left.w, upCenter: up.x + up.w / 2, upBottom: up.y + up.h };
// 8. Inside a wide PTM: label left, icon right, the pair centred as one object.
const fakeText = (width) => { const a = { 'font-size': '10', x: '0', y: '0' }; return { localName: 'text', style: {}, textContent: 'S205', isConnected: true,
  getAttribute: (k) => (k in a ? a[k] : null), setAttribute: (k, v) => { a[k] = String(v); }, removeAttribute: (k) => { delete a[k]; },
  getBBox: () => ({ x: Number(a.x) - 1.5, y: Number(a.y) - 9, width, height: 12 }) }; };
const fakeImage = (size) => { const a = { width: String(size), height: String(size) }; return { localName: 'image', style: {}, isConnected: true,
  getAttribute: (k) => (k in a ? a[k] : null), setAttribute: (k, v) => { a[k] = String(v); }, removeAttribute: (k) => { delete a[k]; } }; };
const pairLabel = fakeText(20), pairIcon = fakeImage(8);
mkPtmTagLayout.centerPair(pairLabel, pairIcon, 100, 50);
const lx = Number(pairLabel.getAttribute('x')), ix = Number(pairIcon.getAttribute('x'));
const ly = Number(pairLabel.getAttribute('y'));
out.pair = { left: lx - 1.5, right: ix + 8, labelRight: lx - 1.5 + 20, iconX: ix, labelMidY: ly - 9 + 6,
  iconMidY: Number(pairIcon.getAttribute('y')) + 4, anchor: pairLabel.getAttribute('text-anchor') };
const lone = fakeImage(8);
mkPtmTagLayout.centerPair(null, lone, 100, 50);
out.lone = Number(lone.getAttribute('x')) + 4;
console.log(JSON.stringify(out));
"""


@unittest.skipUnless(shutil.which("node"), "Node is not installed")
class PtmTagLayoutRules(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        script = "const document = { createElement: () => { throw new Error('no canvas'); } };\n"
        script += PTM_TAG_LAYOUT_JS + f"\nconst MAX = {MC_TAG_MAX_OVERLAP};\n" + _CASES
        result = subprocess.run(["node", "-e", script], capture_output=True, text=True, timeout=60)
        if result.returncode != 0:
            raise AssertionError(result.stderr)
        cls.out = json.loads(result.stdout)

    def test_threshold_is_ten_percent(self):
        self.assertEqual(MC_TAG_MAX_OVERLAP, 0.10)

    def test_free_slot_keeps_its_usual_side(self):
        self.assertEqual(self.out["free"], {"key": "N1", "side": "upLeft", "crowded": False})

    def test_covered_slot_moves_to_the_next(self):
        self.assertEqual(self.out["blocked"], {"key": "E1", "crowded": False})

    def test_label_may_change_side_before_the_slot_changes(self):
        self.assertEqual(self.out["otherSide"]["key"], "N1")
        self.assertNotEqual(self.out["otherSide"]["side"], "upLeft")
        self.assertFalse(self.out["otherSide"]["crowded"])

    def test_tags_never_touch(self):
        # The other tag sits on E1's right side only (3 x 3 px): that side is refused, another is used.
        self.assertNotEqual(self.out["tagTouch"]["side"], "right")
        self.assertFalse(self.out["tagTouch"]["crowded"])

    def test_no_clear_spot_is_flagged(self):
        self.assertEqual(self.out["crowded"], {"crowded": True, "hasKey": True})

    def test_overlap_threshold_boundary(self):
        self.assertEqual(self.out["under"], {"side": "right", "crowded": False})
        self.assertNotEqual(self.out["over"]["side"], "right")

    def test_direction_tags(self):
        toward = self.out["toward"]
        self.assertAlmostEqual(toward["rightX"], 56)  # shape edge 55 + gap 1
        self.assertAlmostEqual(toward["leftEnd"], 44)
        self.assertAlmostEqual(toward["upCenter"], 50)
        self.assertAlmostEqual(toward["upBottom"], 44)

    def test_inside_pair_is_centred_label_left_icon_right(self):
        pair = self.out["pair"]
        self.assertAlmostEqual((pair["left"] + pair["right"]) / 2, 100)  # centred as one object
        self.assertAlmostEqual(pair["iconX"], pair["labelRight"] + 2.5)  # icon right of label, gap 0.25 em
        self.assertAlmostEqual(pair["labelMidY"], 50)
        self.assertAlmostEqual(pair["iconMidY"], 50)
        self.assertEqual(pair["anchor"], "start")
        self.assertAlmostEqual(self.out["lone"], 100)



if __name__ == "__main__":
    unittest.main()
