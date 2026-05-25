import importlib
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


RUNTIME_PACKAGE_IMPORTS = [
    ("shiny", "shiny"),
    ("pandas", "pandas"),
    ("numpy", "numpy"),
    ("requests", "requests"),
    ("Pillow", "PIL"),
    ("uvicorn", "uvicorn"),
    ("pywikipathways", "pywikipathways"),
    ("python-multipart", "multipart"),
]

OPTIONAL_PACKAGE_IMPORTS = [
    ("beautifulsoup4", "bs4"),
    ("lxml", "lxml"),
    ("PyQt5", "PyQt5"),
    ("pywebview", "webview"),
    ("opencv-python", "cv2"),
    ("pypdfium2", "pypdfium2"),
]

RUNTIME_APP_MODULES = [
    "MapKinase_WebApp.m1_file_processor",
    "MapKinase_WebApp.m2_protein_catalog",
    "MapKinase_WebApp.m3_svg_viewer",
    "MapKinase_WebApp.m4_json",
    "MapKinase_WebApp.m5_main_ui",
    "MapKinase_WebApp.m6_rank_pathways",
    "MapKinase_WebApp.m7_cst_viewer",
    "MapKinase_WebApp.a2_kegg_api",
    "MapKinase_WebApp.a2_wikipathways_api",
    "MapKinase_WebApp.mk_security_limits",
    "MapKinase_WebApp.mk_session_workspace",
]


def _try_import(module_name: str) -> tuple[bool, str]:
    try:
        importlib.import_module(module_name)
        return True, ""
    except Exception as exc:
        return False, str(exc)


def main() -> int:
    runtime_failures = 0

    for display_name, module_name in RUNTIME_PACKAGE_IMPORTS:
        ok, err = _try_import(module_name)
        if ok:
            print(f"PASS: runtime package import ok ({display_name})")
        else:
            runtime_failures += 1
            print(f"FAIL: runtime package import failed ({display_name} -> {module_name}): {err}")

    for module_name in RUNTIME_APP_MODULES:
        ok, err = _try_import(module_name)
        if ok:
            print(f"PASS: app module import ok ({module_name})")
        else:
            runtime_failures += 1
            print(f"FAIL: app module import failed ({module_name}): {err}")

    for display_name, module_name in OPTIONAL_PACKAGE_IMPORTS:
        ok, err = _try_import(module_name)
        if ok:
            print(f"PASS: optional package import ok ({display_name})")
        else:
            print(f"WARN: optional package not available ({display_name} -> {module_name}): {err}")

    if runtime_failures:
        print(f"FAIL: dependency import smoke test failed ({runtime_failures} runtime import failures)")
        return 1

    print("PASS: dependency import smoke test passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
