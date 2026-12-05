import sys
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def main() -> None:
    payload = {
        "protbox_data": [
            {
                "protbox_id": "p1",
                "proteins": [],
                "x": 10,
                "y": 10,
                "width": 40,
                "height": 20,
            }
        ],
        "protein_data": {},
        "groups": [],
        "arrows": [],
        "compound_data": [],
        "text_data": [],
        "kegg_bg_size": {"width": 1720, "height": 900},
        "general_data": {"settings": {}},
    }

    viewer_html = str(create_pathway_svg(payload))
    _assert_case(
        "KEGG background width expands the SVG viewBox",
        "viewBox = { x: 0, y: 0, width: 1720.0, height: 900.0 }" in viewer_html,
    )
    _assert_case(
        "KEGG background width expands the viewer container",
        "width: 1740.0px" in viewer_html,
    )

    export_key_pos = viewer_html.find("const exportKey")
    observer_pos = viewer_html.find("window.__mkResizeObservers")
    _assert_case(
        "viewer key is initialized before resize observer registration",
        export_key_pos >= 0 and observer_pos > export_key_pos,
    )
    _assert_case(
        "fullscreen keeps aspect-ratio fitting",
        "inFullscreen ? 'none'" not in viewer_html
        and "preserveAspectRatio: 'xMidYMid meet'" in viewer_html,
    )
    _assert_case(
        "returning to a tab refreshes visible pathway viewers",
        "document.addEventListener('shown.bs.tab'" in viewer_html
        and "api.refreshLayout()" in viewer_html,
    )
    _assert_case(
        "viewer refresh reapplies the pathway background",
        "refreshLayout: () =>" in viewer_html
        and "applyBackgroundPreview();" in viewer_html,
    )
    _assert_case(
        "delayed initialization is scoped to the current viewer",
        "setTimeout(safeInit, 1500)" in viewer_html
        and "setTimeout(window.__mkSafeInit, 1500)" not in viewer_html,
    )


if __name__ == "__main__":
    main()
