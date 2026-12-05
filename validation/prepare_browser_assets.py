"""Fetch pinned PDF.js files for offline production viewer rendering (explicit setup)."""
from pathlib import Path
import hashlib
import urllib.request
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

from validation.dependency_paths import PDFJS_DIR, SVGJS_FILE

ASSETS = {
    "pdf.min.js": "5b5799e6f8c680663207ac5b42ee14eed2a406fa7af48f50c154f0c0b1566946",
    "pdf.worker.min.js": "feabdf309770ed24bba31a5467836cdc8cf639c705af27d52b585b041bb8527b",
}


def main():
    PDFJS_DIR.mkdir(parents=True, exist_ok=True)
    for name, expected in ASSETS.items():
        path = PDFJS_DIR / name
        if not path.exists():
            data = urllib.request.urlopen(f"https://cdnjs.cloudflare.com/ajax/libs/pdf.js/3.11.174/{name}", timeout=60).read()
        else:
            data = path.read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        if actual != expected:
            raise RuntimeError(f"PDF.js checksum mismatch for {name}: {actual}")
        path.write_bytes(data)
        print(name, actual)
    from validation.web_backend import SVGJS_SHA256
    path=SVGJS_FILE
    path.parent.mkdir(parents=True,exist_ok=True)
    data=path.read_bytes() if path.exists() else urllib.request.urlopen('https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js',timeout=60).read()
    if hashlib.sha256(data).hexdigest()!=SVGJS_SHA256:raise RuntimeError('SVG.js checksum mismatch')
    path.write_bytes(data)
    print('svg.min.js',SVGJS_SHA256)


if __name__ == "__main__":
    main()
