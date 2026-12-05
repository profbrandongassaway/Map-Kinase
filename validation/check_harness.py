"""Regression checks for runner status/serialization, independent of application correctness."""
import json
import io
from pathlib import Path
import tempfile
import unittest
import contextlib
from unittest.mock import patch
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from validation.runner import ROOT, run, write_json, build_cst


class RunnerChecks(unittest.TestCase):
    def test_multi_ptm_inventory_detects_lost_observation_wrong_dataset_and_shape(self):
        from copy import deepcopy
        from validation.geometry import ptm_inventory_assertion
        expected = [("a", "10", "circle"), ("b", "10", "diamond")]
        bodies = [{"dataset_id": "a", "site": "10", "shape": "circle"},
                  {"dataset_id": "b", "site": "10", "shape": "diamond"}]
        self.assertTrue(ptm_inventory_assertion(bodies, expected)["passed"])
        self.assertFalse(ptm_inventory_assertion(bodies[:1], expected)["passed"])
        for field, wrong in (("dataset_id", "b"), ("shape", "diamond")):
            changed = deepcopy(bodies)
            changed[0][field] = wrong
            self.assertFalse(ptm_inventory_assertion(changed, expected)["passed"])

    def test_multi_ptm_separation_detects_overlap_stroke_and_missing_identity(self):
        from copy import deepcopy
        from validation.geometry import ptm_separation_assertion
        control = [{"id": "a", "observation_id": "oa", "dataset_id": "da", "scale": 2., "stroke_width": 1.,
                    "bounds": {"x": 0., "y": 0., "width": 20., "height": 20.}},
                   {"id": "b", "observation_id": "ob", "dataset_id": "db", "scale": 2., "stroke_width": 1.,
                    "bounds": {"x": 26., "y": 0., "width": 20., "height": 20.}}]
        self.assertTrue(ptm_separation_assertion(control)["passed"])
        for x in (10., 24.):
            changed = deepcopy(control)
            changed[1]["bounds"]["x"] = x
            self.assertFalse(ptm_separation_assertion(changed)["passed"])
        for field in ("observation_id", "bounds"):
            changed = deepcopy(control)
            changed[0].pop(field)
            with self.assertRaises((ValueError, KeyError)):
                ptm_separation_assertion(changed)

    def test_geometry_detector_accepts_control_and_rejects_displaced_parts(self):
        from validation.geometry import geometry_assertions
        import copy
        def glyph(kind, suffix, bounds, text=None):
            return {'tag':'text' if text else 'path','dom_index':0,'text':text,
                    'attributes':{'data-type':kind,'data-id':'site'+suffix,'data-ptm-shape-id':'site_shape'},
                    'screen_bbox':dict(zip(['x','y','width','height'],bounds))}
        browser={'backend':'web','auto_ptm_placements':[{'id':'site_shape','siteLabel':'20'}], 'glyphs':[
            glyph('ptm-shape','_shape',[100,100,20,20]),
            glyph('ptm-label','_label',[104,87,12,10],'20'),
            glyph('ptm-symbol','_symbol',[105,105,10,10]),
            glyph('ptm-shape-segment','_shape_segment_1',[100,100,10,20]),
            glyph('ptm-shape-segment','_shape_segment_2',[110,100,10,20]),
            glyph('ptm-shape-outline','_shape_outline_1',[100,100,10,20]),
            glyph('ptm-shape-outline','_shape_outline_2',[110,100,10,20])]}
        self.assertTrue(all(a['passed'] for a in geometry_assertions(browser)))
        for index,check in [(1,0),(2,1),(3,2),(5,3)]:
            with self.subTest(component=index):
                changed=copy.deepcopy(browser);changed['glyphs'][index]['screen_bbox']['x']+=50
                self.assertFalse(geometry_assertions(changed)[check]['passed'])
        missing=copy.deepcopy(browser);missing['glyphs'].pop(2)
        self.assertFalse(geometry_assertions(missing)[1]['passed'])

    def config(self):
        return {"_config_dir":str(ROOT), "pathway":{"backend":"cst"},"species":"human", "inputs":{"protein":"validation/fixtures/protein.csv"}}

    def test_execution_crash_is_error_with_traceback(self):
        with tempfile.TemporaryDirectory() as temp, patch("validation.runner.build_cst",side_effect=RuntimeError("synthetic production crash")):
            result=run(self.config(),Path(temp))
            self.assertEqual(result["status"],"ERROR")
            self.assertEqual(result["error_category"],"execution")
            self.assertIn("synthetic production crash",result["errors"][0]["traceback"])
            self.assertTrue((Path(temp)/"manifest.json").is_file())
            self.assertEqual(json.loads((Path(temp)/"run.json").read_text())["status"],"ERROR")

    def test_missing_input_is_blocked(self):
        config=self.config();config["inputs"]["protein"]="validation/fixtures/does-not-exist.csv"
        with tempfile.TemporaryDirectory() as temp:
            result=run(config,Path(temp))
            self.assertEqual(result["status"],"BLOCKED")
            self.assertIn("Missing protein",result["errors"][0])

    def test_absent_backend_is_blocked_not_fabricated(self):
        config=self.config();config["pathway"]["backend"]="kinase_substrate"
        with tempfile.TemporaryDirectory() as temp:
            result=run(config,Path(temp))
            self.assertEqual(result["status"],"BLOCKED")
            self.assertFalse((Path(temp)/"payload.json").exists())

    def test_nonfinite_evidence_remains_explicit_and_valid_json(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/"evidence.json"
            write_json(path,{"observed":float("nan")})
            self.assertEqual(json.loads(path.read_text())["observed"],{"status":"nonfinite","raw_value":"nan"})

    def test_existing_run_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/"run.json";path.write_text('{"preserve":true}')
            with self.assertRaisesRegex(ValueError,"overwrite"):
                run(self.config(),Path(temp))
            self.assertEqual(json.loads(path.read_text()),{"preserve":True})

    def test_observer_preserves_payload_and_markup(self):
        config=json.loads((ROOT/"validation/example_cst.json").read_text())
        config["_config_dir"]=str(ROOT/"validation")
        with contextlib.redirect_stdout(io.StringIO()):
            observed=build_cst(config,[])
            with patch("validation.runner.observe_cst", return_value=contextlib.nullcontext([])):
                direct=build_cst(config,[])
        self.assertEqual(observed[:3],direct[:3])
        self.assertTrue(observed[3])
        self.assertFalse(direct[3])

    def current_workflow(self, output, status, printer_fails=False):
        from validation.run_tests import run_current
        def suite(directory):
            counts={s:int(s==status) for s in ['PASS','FAIL','ERROR','BLOCKED']}
            write_json(directory/'summary.json',{'counts':counts,'tests':[], 'complete':status not in {'BLOCKED','ERROR'}})
            write_json(directory/'protected_files.json',{'before':[],'changed':[]})
            return 2 if status in {'BLOCKED','ERROR'} else 1 if status=='FAIL' else 0
        def printer(directory,path,channel,**kwargs):
            self.assertEqual(directory,output)
            self.assertEqual(kwargs,{'report_mode':'current'})
            if printer_fails:raise RuntimeError('PDF printing unavailable')
            path.write_bytes(b'workflow-test-placeholder')
        with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()),patch('validation.run_tests.run_suite',side_effect=suite),patch('validation.run_tests.additional_checks',return_value=[]),patch('validation.run_tests.generate',side_effect=printer) as report:
            code=run_current(output)
            self.assertEqual(report.call_count,1)
            return code

    def test_current_report_uses_only_fresh_run_and_preserves_blocked_exit(self):
        with tempfile.TemporaryDirectory() as temp:
            output=Path(temp)/'fresh'
            self.assertEqual(self.current_workflow(output,'BLOCKED'),2)
            result=json.loads((output/'workflow.json').read_text())
            self.assertFalse(result['historical_run_used'])
            self.assertEqual(result['report_status'],'COMPLETE')
            self.assertTrue((output/'MapKinase_Validation_Report.pdf').exists())

    def test_current_report_keeps_correctness_failures_and_still_prints(self):
        with tempfile.TemporaryDirectory() as temp:
            output=Path(temp)/'fresh'
            self.assertEqual(self.current_workflow(output,'FAIL'),1)
            self.assertEqual(json.loads((output/'summary.json').read_text())['counts']['FAIL'],1)

    def test_current_report_printer_error_is_not_success(self):
        with tempfile.TemporaryDirectory() as temp:
            output=Path(temp)/'fresh'
            self.assertEqual(self.current_workflow(output,'PASS',True),2)
            self.assertEqual(json.loads((output/'workflow.json').read_text())['status'],'ERROR')

    def test_current_report_refuses_to_mix_runs(self):
        from validation.run_tests import run_current
        with tempfile.TemporaryDirectory() as temp:
            marker=Path(temp)/'keep.txt';marker.write_text('preserve')
            with self.assertRaisesRegex(ValueError,'mix runs'):
                run_current(Path(temp))
            self.assertEqual(marker.read_text(),'preserve')


if __name__=="__main__":
    unittest.main()
