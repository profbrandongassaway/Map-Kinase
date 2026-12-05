"""Independent regression fixtures for pathway-ranking statistics."""
from pathlib import Path
import sys
import unittest
import warnings
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from MapKinase_WebApp.m5_main_ui import _count_site_observations
from MapKinase_WebApp import m4_json


class RankingRules(unittest.TestCase):
    def test_ptm_sites_remain_independent_observations(self):
        rows = pd.DataFrame({"_parent_uniprot": ["P00001", "P00001", "P00001", "P00002"]})
        self.assertEqual(_count_site_observations(rows, "_parent_uniprot"), 4)
        self.assertEqual(_count_site_observations(rows, "_parent_uniprot", pd.Series([True, False, True, False])), 2)

    def test_missing_hmdb_reference_emits_warning(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with patch.object(m4_json, "HMDB_METABOLITES_PARSED_FILE", ROOT / "validation" / "fixtures" / "missing-hmdb-reference.csv"):
                m4_json._load_hmdb_metabolite_reference.cache_clear()
                m4_json._load_hmdb_metabolite_reference()
                m4_json._load_hmdb_metabolite_reference.cache_clear()
        self.assertTrue(any("HMDB metabolite reference is unavailable" in str(item.message) for item in caught))


if __name__ == "__main__":
    unittest.main()
