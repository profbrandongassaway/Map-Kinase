"""Local dependencies shared by the validation runner and browser checks."""

import os
from pathlib import Path


DEPENDENCY_DIR = Path(__file__).resolve().parents[1] / "validation_artifacts" / "test_dependencies"
PDFJS_DIR = DEPENDENCY_DIR / "vendor" / "pdfjs-3.11.174"
SVGJS_FILE = DEPENDENCY_DIR / "vendor" / "svg.js-3.2.0" / "svg.min.js"
VALIDATION_PYTHON = DEPENDENCY_DIR / "python" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
