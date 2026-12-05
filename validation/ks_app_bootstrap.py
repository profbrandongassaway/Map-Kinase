"""Start the production Shiny app with a hand-authored KS mapping fixture."""
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from MapKinase_WebApp import m5_main_ui

fixture_path = Path(os.environ["MAPKINASE_KS_FIXTURE"])
fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
record = {
    "SUB_ACC_ID": fixture["substrate_accession"],
    "SUB_MOD_RSD": "S" + str(fixture["site"]),
    "SUB_ORGANISM": fixture["species"],
    "KIN_ACC_ID": fixture["kinase_accession"],
    "KINASE": fixture["kinase_label"],
    "IN_VIVO_RXN": "X" if fixture["evidence"] == "in_vivo" else "",
    "IN_VITRO_RXN": "X" if fixture["evidence"] == "in_vitro" else "",
}
synthetic_map = {
    (fixture["substrate_accession"], str(fixture["site"]), fixture["species"]): [record]
}
m5_main_ui.load_kinase_substrate_map = lambda _base_dir: synthetic_map
m5_main_ui._run_uvicorn_app()
