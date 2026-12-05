import sys
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.m5_main_ui import (
    _apply_custom_layout,
    _build_blank_canvas,
    _custom_layout_protbox_uniprots,
    _sanitize_custom_layout,
)


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def main() -> None:
    exported_layout = {
        "schema_version": 1,
        "pathway_id": "WPTEST",
        "pathway_source": "custom",
        "protbox_data": [
            {
                "protbox_id": "p1",
                "x": 10,
                "y": 20,
                "width": 120,
                "height": 40,
                "backup_label": "MAPK1",
                "proteins": ["P28482"],
                "ptm_overrides": {"P28482": {"T185": {"x": 12, "y": 14}}},
            }
        ],
        "compound_data": [
            {
                "compound_id": "c1",
                "x": 150,
                "y": 20,
                "width": 60,
                "height": 25,
                "label": "ATP",
            }
        ],
        "text_data": [
            {
                "text_id": "t1",
                "x": 10,
                "y": 75,
                "width": 200,
                "height": 30,
                "label": "Custom pathway",
                "html": "<strong>Custom<br/>pathway</strong>",
            }
        ],
        "arrows": [
            {
                "protbox_id_1": "p1",
                "protbox_id_2": "p1",
                "protbox_id_1_side": "right",
                "protbox_id_2_side": "left",
            }
        ],
        "groups": [{"group_id": "g1", "members": [{"type": "protein", "id": "p1"}]}],
    }

    layout = _sanitize_custom_layout(exported_layout)
    _assert_case("custom layout keeps exported protbox metadata", layout["protbox_data"][0]["backup_label"] == "MAPK1")
    _assert_case("custom layout keeps list metadata as list", layout["protbox_data"][0]["proteins"] == ["P28482"])
    _assert_case("custom layout sanitizes text-box HTML", layout["text_data"][0]["html"] == "Custom<br/>pathway")
    _assert_case(
        "custom layout extracts tuple-string UniProt IDs",
        _custom_layout_protbox_uniprots({"proteins": "('E9QM38',)", "selected_uniprot": "E9QM38"}) == ["E9QM38"],
    )
    _assert_case(
        "custom layout extracts semicolon UniProt IDs",
        _custom_layout_protbox_uniprots({"uniprot_ids": "P28482;Q02750"}) == ["P28482", "Q02750"],
    )

    blank_payload = _build_blank_canvas({})
    _apply_custom_layout(blank_payload, layout, include_missing=True)
    _assert_case("figure import inserts protboxes into blank canvas", len(blank_payload.get("protbox_data") or []) == 1)
    _assert_case("figure import inserts compounds into blank canvas", len(blank_payload.get("compound_data") or []) == 1)
    _assert_case("figure import inserts text boxes into blank canvas", len(blank_payload.get("text_data") or []) == 1)
    _assert_case("figure import applies arrows", len(blank_payload.get("arrows") or []) == 1)
    _assert_case("figure import applies groups", len(blank_payload.get("groups") or []) == 1)

    override_payload = _build_blank_canvas({})
    _apply_custom_layout(override_payload, layout)
    _assert_case("non-figure layout override does not add missing protboxes", len(override_payload.get("protbox_data") or []) == 0)
    _assert_case("non-figure layout override still applies arrows", len(override_payload.get("arrows") or []) == 1)


if __name__ == "__main__":
    main()
