import os
import re
import sys
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

# Keep import side effects minimal during smoke validation.
os.environ.setdefault("M5_BUILD_GLOBAL_CATALOG_ON_STARTUP", "0")

from MapKinase_WebApp import m5_main_ui as m5


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def _read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def main() -> None:
    runtime_files = [
        ROOT_DIR / "MapKinase_WebApp" / "m1_file_processor.py",
        ROOT_DIR / "MapKinase_WebApp" / "m3_svg_viewer.py",
        ROOT_DIR / "MapKinase_WebApp" / "m4_json.py",
        ROOT_DIR / "MapKinase_WebApp" / "m5_main_ui.py",
        ROOT_DIR / "MapKinase_WebApp" / "m7_cst_viewer.py",
        ROOT_DIR / "MapKinase_WebApp" / "mk_security_limits.py",
        ROOT_DIR / "MapKinase_WebApp" / "mk_session_workspace.py",
    ]

    forbidden_exec_patterns = [
        r"(?<!\.)\beval\s*\(",
        r"(?<!\.)\bexec\s*\(",
        r"__import__\s*\(",
        r"pickle\.load\s*\(",
        r"pickle\.loads\s*\(",
        r"yaml\.load\s*\(",
        r"importlib\.import_module\s*\(",
    ]
    forbidden_shell_patterns = [
        r"os\.system\s*\(",
        r"os\.popen\s*\(",
        r"shell\s*=\s*True",
    ]

    combined_source = "\n".join(_read(path) for path in runtime_files)
    _assert_case(
        "runtime modules do not use eval/exec/dynamic import/pickle load on app paths",
        all(re.search(pattern, combined_source) is None for pattern in forbidden_exec_patterns),
    )
    _assert_case(
        "runtime modules do not use shell execution patterns",
        all(re.search(pattern, combined_source) is None for pattern in forbidden_shell_patterns),
    )

    sanitized_formula = m5._neutralize_spreadsheet_formula_cell("=2+2")
    _assert_case("CSV formula prefix '=' is neutralized", isinstance(sanitized_formula, str) and sanitized_formula.startswith("'=2+2"))
    _assert_case(
        "CSV formula prefixes '+', '-', '@', tab, and carriage return are neutralized",
        all(
            str(m5._neutralize_spreadsheet_formula_cell(value)).startswith("'")
            for value in ["+5", "-10", "@SUM(A1:A2)", "\tHYPERLINK()", "\rcmd"]
        ),
    )
    _assert_case(
        "safe CSV values are unchanged",
        m5._neutralize_spreadsheet_formula_cell("normal-value") == "normal-value",
    )

    malicious_layout = {
        "schema_version": 1,
        "pathway_id": "Custom<script>alert(1)</script>",
        "pathway_source": "custom",
        "text_data": [
            {
                "text_id": "text_1",
                "x": 10,
                "y": 20,
                "width": 180,
                "height": 60,
                "label": "<svg onload=alert(9)>bad</svg>",
                "html": "<img src=x onerror=alert(1)><script>alert(2)</script>Hello<br><b>World</b>",
            }
        ],
    }
    sanitized_layout = m5._sanitize_custom_layout(malicious_layout)
    text_entry = (sanitized_layout.get("text_data") or [{}])[0]
    sanitized_html = str(text_entry.get("html") or "")
    _assert_case(
        "custom pathway text HTML is sanitized to non-executable content",
        "<script" not in sanitized_html.lower()
        and "onerror" not in sanitized_html.lower()
        and "<img" not in sanitized_html.lower(),
    )
    _assert_case(
        "custom pathway text HTML remains inert text/line-break content",
        "Hello" in sanitized_html and "World" in sanitized_html and "<br/>" in sanitized_html,
    )

    exported_layout = m5._build_custom_layout_export(
        {
            "general_data": {"settings": {"pathway_id": "Custom"}},
            "text_data": [
                {
                    "text_id": "text_2",
                    "x": 0,
                    "y": 0,
                    "width": 100,
                    "height": 50,
                    "html": "<script>alert(3)</script><img src=x onerror=alert(4)>Text",
                    "label": "<b>Label</b>",
                }
            ],
        }
    )
    exported_html = str((exported_layout.get("text_data") or [{}])[0].get("html") or "")
    _assert_case(
        "custom pathway export sanitizes text HTML before JSON download",
        "<script" not in exported_html.lower()
        and "onerror" not in exported_html.lower()
        and "<img" not in exported_html.lower(),
    )

    m3_source = _read(ROOT_DIR / "MapKinase_WebApp" / "m3_svg_viewer.py")
    m5_source = _read(ROOT_DIR / "MapKinase_WebApp" / "m5_main_ui.py")
    m7_source = _read(ROOT_DIR / "MapKinase_WebApp" / "m7_cst_viewer.py")
    _assert_case(
        "main viewer sanitizes editor HTML and tooltip HTML before innerHTML assignment",
        "const sanitizeEditorHtml = (rawHtml)" in m3_source
        and "const sanitizeTooltipHtml = (rawHtml)" in m3_source
        and "editor.innerHTML = isShape ? '' : sanitizeEditorHtml(htmlContent || '');" in m3_source
        and "tb.html = sanitizeEditorHtml(editor.innerHTML);" in m3_source
        and "tooltip.innerHTML = sanitizeTooltipHtml(content || '');" in m3_source,
    )
    _assert_case(
        "CST viewer sanitizes tooltip HTML before innerHTML assignment",
        "const sanitizeTooltipHtml = (rawHtml)" in m7_source
        and "hoverTooltip.innerHTML = sanitizeTooltipHtml(pending.tip);" in m7_source,
    )
    _assert_case(
        "web viewer controls stay outside dynamic CST preview output",
        "shell.appendChild(overlay)" not in m5_source
        and "shell.appendChild(fullscreenBtn)" not in m5_source,
    )


if __name__ == "__main__":
    main()
