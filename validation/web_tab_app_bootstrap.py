"""Production app with local pathway downloads for the tab lifecycle regression.

Only the external KGML/GPML/image downloads are substituted. The Shiny
session, load handler, tab lifecycle, viewer and background controls are real.
"""
from pathlib import Path
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from PIL import Image, ImageDraw
from MapKinase_WebApp.a2_kegg_api import KeggAPI
from MapKinase_WebApp.a2_wikipathways_api import WikiPathwaysAPI


def image_fixture(self, pathway_id):
    image = Image.new("RGB", (480, 320), "#dbeafe")
    draw = ImageDraw.Draw(image)
    draw.rectangle((20, 20, 460, 300), outline="#1d4ed8", width=8)
    draw.line((30, 280, 450, 40), fill="#b91c1c", width=12)
    draw.text((40, 40), "TAB PERSISTENCE BACKGROUND", fill="#172554")
    return image


KeggAPI.download_pathway_data = lambda self, pathway_id, **kwargs: str(Path(os.environ.get("M5_TEST_KGML") or ROOT / "validation/fixtures/web/synthetic.kgml"))
WikiPathwaysAPI.download_pathway_data = lambda self, pathway_id, **kwargs: str(Path(os.environ.get("M5_TEST_GPML") or ROOT / "validation/fixtures/web/synthetic.gpml"))
KeggAPI.download_pathway_image = image_fixture
WikiPathwaysAPI.download_pathway_image = image_fixture
WikiPathwaysAPI.find_cached_pathway_svg = lambda self, pathway_id: None

def fail_fixture_download(download):
    def wrapped(self, pathway_id, **kwargs):
        if str(pathway_id) == 'validation_failure':
            raise RuntimeError('Deliberate pathway generation failure')
        return download(self, pathway_id, **kwargs)
    return wrapped

KeggAPI.download_pathway_data = fail_fixture_download(KeggAPI.download_pathway_data)
WikiPathwaysAPI.download_pathway_data = fail_fixture_download(WikiPathwaysAPI.download_pathway_data)

if os.environ.get('M5_TEST_CST_DIR'):
    from MapKinase_WebApp import m7_cst_viewer as cst
    cst.get_cst_pathway_catalog = lambda base_dir=None: [dict(id='cst_synthetic', name='Synthetic validation', filename='Synthetic.ai', file_path=str(Path(os.environ['M5_TEST_CST_DIR'])/'Synthetic.ai'))]

# These fixtures contain no metabolites. Avoid loading the large external HMDB
# resource in a comparison/UI regression that does not exercise metabolite mapping.
import pandas as pd
from MapKinase_WebApp import m4_json
m4_json._load_hmdb_metabolite_reference = lambda: (pd.DataFrame(), {})
m4_json._build_cached_reference_metabolite_index = lambda *args, **kwargs: {}

from MapKinase_WebApp import m5_main_ui

import faulthandler
if os.environ.get('M5_TEST_TRACE'):
    faulthandler.dump_traceback_later(25, repeat=True)
m5_main_ui._run_uvicorn_app()
