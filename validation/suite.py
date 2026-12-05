"""Initial independent semantic assertions, continuing after failures and blocks."""
from __future__ import annotations

import copy
import csv
import json
import re
from pathlib import Path
import traceback

from validation.geometry import geometry_assertions
from validation.runner import ROOT, checksum, manifest, run, write_json

FIXTURES = Path(__file__).parent / "fixtures"
EXPECTED = json.loads((FIXTURES / "expected.json").read_text())
# Independently hand-computed colors for the suite's linear -10/0/+10 stops.
COLORS = {1: [200,180,180], -2:[160,160,200], .25:[200,195,195], -.75:[185,185,200],
          -4:[120,120,200], 3:[200,140,140], -.5:[190,190,200], .5:[200,190,190],
          2:[200,160,160], 4:[200,120,120], 5:[200,100,100], .1:[200,198,198], .2:[200,196,196], .3:[200,194,194], .4:[200,192,192]}


def assertion(name, actual, expected):
    return {"assertion": name, "actual": actual, "expected": expected, "passed": actual == expected}


def selected_node(payload,browser):
    return browser['editable_nodes'][0] if browser.get('backend')=='web' else payload['initial_editable_nodes'][0]


def rgb(value):
    if isinstance(value,str) and re.fullmatch(r'#[0-9a-fA-F]{6}',value):
        return [int(value[i:i+2],16) for i in [1,3,5]]
    if isinstance(value,str) and value.startswith('rgb'):
        return [int(n) for n in re.findall(r'[0-9]+',value)[:3]]
    return value


def segment_glyphs(browser,entity,metric,index):
    glyphs=browser['glyphs']
    if browser.get('backend')=='web':
        kind={('protein','fill'):'prot-box-segment',('protein','outline'):'prot-box-outline',('ptm','fill'):'ptm-shape-segment',('ptm','outline'):'ptm-shape-outline'}[(entity,metric)]
        selected=[g for g in glyphs if g['attributes'].get('data-type')==kind]
        if entity=='protein' and metric=='outline':
            ends=[f'_top_{index}',f'_bottom_{index}','_left' if index==1 else '_right']
        else:ends=[f'_segment_{index}' if metric=='fill' else f'_outline_{index}']
        return [g for g in selected if any(g['attributes'].get('data-id','').endswith(end) for end in ends)]
    if entity=='protein':
        prefix='cst_temporal_clip_' if metric=='fill' else 'cst_temporal_outline_clip_'
        return [g for g in glyphs if prefix in g['attributes'].get('clip-path','') and g['attributes']['clip-path'].endswith(f'_node-family_{index})')]
    if metric=='fill':
        fills=sorted([g for g in glyphs if g['tag']=='path' and g['attributes'].get('fill','none') not in {'none','transparent'}],key=lambda g:g['bbox']['x'])
        return fills[index-1:index] if len(fills)==2 else []
    return [g for g in glyphs if 'cst_temporal_ptm_clip_' in g['attributes'].get('clip-path','') and g['attributes']['clip-path'].endswith(f'_1_{index})') and g['attributes'].get('stroke') not in {None,'none','transparent'}]


def segment_color_checks(browser,entity,metric,index,expected,name):
    glyphs=segment_glyphs(browser,entity,metric,index)
    count=3 if browser.get('backend')=='web' and entity=='protein' and metric=='outline' else 1
    attribute='fill' if metric=='fill' else 'stroke'
    return assertion(name,[rgb(g['attributes'].get(attribute)) for g in glyphs],[COLORS[expected]]*count)


def alignment_assertions(payload, browser, protein_order):
    node=selected_node(payload,browser);site=browser['auto_ptm_placements'][0]
    checks=[]
    for i,header in enumerate(protein_order,1):
        expected=EXPECTED['alignment'][header]
        for entity,obj in [('protein',node),('ptm',site)]:
            for metric,field in [('fill','fold_change'),('outline','outline_fold_change')]:
                value=expected[f'{entity}_{metric}']
                checks.append(assertion(f'{header} position {i} {entity} {metric}',obj[f'{field}_{i}'],value))
                checks.append(segment_color_checks(browser,entity,metric,i,value,f'{header} {entity} SVG segment {i} {metric}'))
    # Positions are measured from real geometry, not reconstructed from values.
    for entity in ['protein','ptm']:
        if entity=='protein' and browser.get('backend')!='web':
            left=[g['bbox']['x'] for g in browser['glyphs'] if g['parent_attributes'].get('id')=='cst_temporal_clip_cst_synthetic_node-family_1']
            right=[g['bbox']['x'] for g in browser['glyphs'] if g['parent_attributes'].get('id')=='cst_temporal_clip_cst_synthetic_node-family_2']
        else:
            left=[g['bbox']['x'] for g in segment_glyphs(browser,entity,'fill',1)]
            right=[g['bbox']['x'] for g in segment_glyphs(browser,entity,'fill',2)]
        checks.append(assertion(f'{entity} segment 1 is left of segment 2',bool(left and right and left[0]<right[0]),True))
    return checks


def identity_assertions(payload, browser, coherent=False):
    node=selected_node(payload,browser)
    ledger=EXPECTED['coherent_identity' if coherent else 'identity']
    label=node['displayLabel']
    checks=[assertion('Displayed label is a fixture member',label in ledger,True),assertion('Approved maximum-across-comparisons representative',node['matchedUniprot'],'P00001')]
    if label not in ledger:return checks
    expected=ledger[label]
    labels=[g['text'] for g in browser['glyphs'] if g['attributes'].get('data-type')=='prot-label'] if browser.get('backend')=='web' else [g['text'] for g in browser['glyphs'] if g['attributes'].get('class')=='cst-protein-oval-label']
    checks.extend([assertion('Static accession agrees with displayed label',node['matchedUniprot'],expected['accession']),assertion('Actual SVG displays the payload member label',labels,[label])])
    for i,header in enumerate(['C:A','C:B'],1):
        for metric,field in [('fill','fold_change'),('outline','outline_fold_change')]:
            checks.append(assertion(f'{header} {metric} belongs to displayed {label}',node[f'{field}_{i}'],expected[header][metric]))
            checks.append(segment_color_checks(browser,'protein',metric,i,expected[header][metric],f'{header} rendered {metric} belongs to displayed {label}'))
    return checks


def site_assertions(payload, browser, limit, include_geometry=True):
    visible = [p["siteLabel"] for p in browser["auto_ptm_placements"]]
    menu = browser["context_menus"][0]["ptm_site_labels"]
    input_set = sorted(EXPECTED["sites"]["all"])
    labels=[g['text'] for g in browser['glyphs'] if g['attributes'].get('data-type') in {'ptm-label','ptm-internal-label'} or g['attributes'].get('data-role')=='ptm-label']
    return [assertion("Displayed count respects configured cap", len(visible) <= limit, True),
            assertion("Approved stable regulatory/max-magnitude site order",visible,EXPECTED["sites"]["approved_priority"][:limit]),
            assertion("Actual SVG site labels agree with displayed site inventory",labels,visible),
            assertion("Actual SVG PTM bodies match renderer placements",sorted(browser['visible_ptm_glyph_ids']),sorted(p['id'] for p in browser['auto_ptm_placements'])),
            assertion("Visible site IDs are unique", len(set(visible)), len(visible)),
            assertion("All input sites remain available in real PTM context menu", sorted(menu), input_set),
            assertion("Displayed plus menu inventory conserves input identities", sorted(set(visible) | set(menu)), input_set)] + (geometry_assertions(browser) if include_geometry else [])


def named_legend_assertions(payload, browser):
    names = browser.get("comparison_name_legend")
    expected = ["1. C:A", "2. C:B"]
    checks = [assertion("Visible comparison legend has configured names", names, expected)]
    exported = browser.get("export") or {}
    settings = ((exported.get("general_data") or {}).get("settings") or {}) if isinstance(exported, dict) else {}
    checks.append(assertion("Project export preserves comparison names", settings.get("main_columns"), ["C:A", "C:B"]))
    return checks


def metabolite_catalog_assertions(payload, browser):
    catalog = payload.get("metabolite_search_catalog") or []
    entry = next((item for item in catalog if item.get("hmdbId") == "HMDB0000001"), None)
    checks = [assertion("Synthetic metabolite remains in the production CST search catalog", bool(entry), True)]
    checks.append(assertion(
        "CST metabolite catalog values follow protein comparison names despite reversed file order",
        [entry.get("fold_change_1"), entry.get("fold_change_2")] if entry else None,
        [-3.0, 7.0],
    ))
    return checks


def metabolite_segment_assertions(payload, browser):
    """Check a user-added CST metabolite against a hand-authored comparison ledger."""
    expected = EXPECTED["metabolite_manual_add"]
    action = browser.get("manual_metabolite_action") or {}
    node = action.get("node") or {}
    node_id = str(action.get("node_id") or "")
    segments = [item for item in browser.get("temporal_segments", []) if item.get("node_id") == node_id]
    expected_segments = [
        {"comparison_index": index, "comparison_name": item["name"], "fold_change": str(item["value"]), "fill": item["fill"]}
        for index, item in enumerate(expected["comparisons"], start=1)
    ]
    actual_segments = [{key: item.get(key) for key in expected_segments[0]} for item in segments]
    start = action.get("start_position") or {}
    moved = bool(node) and (float(node.get("cx") or 0) != float(start.get("cx") or 0) or float(node.get("cy") or 0) != float(start.get("cy") or 0))
    return [
        assertion("Production CST compound control adds the selected HMDB entry", (node.get("compoundHmdbId"), node.get("displayLabel")), (expected["hmdb_id"], expected["display_label"])),
        assertion("The user can reposition the manually added compound", moved, True),
        assertion("Added compound retains hand-ledger comparison measurements", [node.get("fold_change_1"), node.get("fold_change_2")] if node else None, [item["value"] for item in expected["comparisons"]]),
        assertion("Added compound renders one semantic fill segment for each named comparison", actual_segments, expected_segments),
        assertion("Only the explicitly selected metabolite is added by this manual-add action", [item.get("compoundHmdbId") for item in browser.get("editable_nodes", []) if item.get("isCompoundNode")], [expected["hmdb_id"]]),
    ]


def explicit_double_site_assertions(payload, browser, composite_present=True, annotation_positions=(125, 127)):
    placements = [item for item in browser.get("auto_ptm_placements", []) if item.get("siteLabel") in {"125", "127", "125;127"}]
    labels = [item.get("siteLabel") for item in placements]
    if not composite_present:
        return [
            assertion("Separate 125 and 127 rows do not synthesize a composite placement", "125;127" in labels, False),
            assertion("Separate rows remain two single-site placements", sorted(labels), ["125", "127"]),
        ]
    composites = [item for item in placements if item.get("siteLabel") == "125;127"]
    checks = [
        assertion("Explicit 125;127 input produces exactly one PTM placement", len(composites), 1),
        assertion("Composite PTM retains both site positions", composites[0].get("sitePositions", composites[0].get("site_positions")) if composites else None, [125, 127]),
        assertion("Separate single-site rows remain separate alongside the composite", sorted(labels), ["125", "125;127", "127"]),
        assertion("Composite placement has exactly one actual rendered PTM body", sum(1 for item in browser.get("visible_ptm_glyph_ids", []) if composites and item == composites[0].get("id")), 1),
    ]
    capture = browser.get("site_annotation_tooltip") or {}
    cards = capture.get("cards") or []
    card_site_flags = [("Site 125" in item.get("text", ""), "Site 127" in item.get("text", "")) for item in cards]
    wanted_flags = [(pos == 125, pos == 127) for pos in annotation_positions]
    checks.extend([
        assertion("Rendered hover annotation tooltip was captured", "error" not in capture, True),
        assertion("Each rendered annotation card identifies exactly its annotated site", card_site_flags, wanted_flags),
        assertion("Paired site callouts are physically in ascending site order", len(cards) < 2 or cards[0]["bbox"]["x"] < cards[1]["bbox"]["x"], True),
        assertion("Paired callouts are narrower than the ordinary tooltip", len(cards) < 2 or all(item["bbox"]["width"] < capture.get("bbox", {}).get("width", 0) for item in cards), True),
    ])
    return checks


def permute(source, destination, order, reverse_rows=False):
    with source.open(newline="", encoding="utf-8-sig") as handle:
        records = list(csv.DictReader(handle))
    headers = list(records[0])
    # Change C: positions independently while keeping O: deliberately reversed.
    headers = headers[:2] + list(order) + [h for h in headers[2:] if not h.startswith("C:")]
    if reverse_rows:
        records.reverse()
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers)
        writer.writeheader()
        writer.writerows(records)


def run_suite(out):
    out.mkdir(parents=True, exist_ok=True)
    if (out / "summary.json").exists():
        print(f"HARNESS ERROR: refusing to overwrite completed suite {out}")
        return 2
    base = json.loads((Path(__file__).parent / "example_cst.json").read_text())
    base["_config_dir"] = str(Path(__file__).parent.resolve())
    backend_configs = {'CST':base}
    for label,file in [('KEGG','example_kegg.json'),('WikiPathways','example_wikipathways.json')]:
        config=json.loads((Path(__file__).parent/file).read_text(encoding='utf-8'))
        config['_config_dir']=base['_config_dir']
        backend_configs[label]=config
    results = []
    protected = list((ROOT / "MapKinase_WebApp").rglob("*.py"))
    for folder in ["reviewer_docs", "sample_input_files", "stored_pathways/cst", "MapKinase_WebApp/annotation_files"]:
        protected.extend(p for p in (ROOT / folder).rglob("*") if p.is_file())
    before = {str(p):checksum(p) for p in protected}
    expected_cases=[]
    for backend in backend_configs:
        expected_cases += [f"ALN-001.{backend}.{p}-{t}" for p in ['AB','BA'] for t in ['AB','BA']]
        expected_cases += [f'{stem}.{backend}.{suffix}' for stem,suffix in [('ID-001','member-switch'),('ID-001','control'),('SITE-002','control-all'),('SITE-002','limited'),('SITE-002','reversed')]]
        expected_cases += [f'SITE-001.{backend}.priority',f'ALN-001.{backend}.named-legend',f'PTM-002.{backend}.explicit-double',f'PTM-002.{backend}.separate-rows',f'PTM-002.{backend}.single-site-annotation']
    expected_cases += ['ALN-001.CST.metabolite','ALN-001.CST.metabolite-segments','HARNESS-001.protected-files','HARNESS-002.assertion-sensitivity']
    write_json(out / "suite_plan.json", {"expected_test_ids":expected_cases,"status":"RUNNING; summary.json must exist before treating this run as finished"})

    def blocked(test_id, issue, reason, evidence_paths=None):
        results.append({"test_id":test_id,"reviewer_references":issue,"status":"BLOCKED", "reason":reason,"evidence":evidence_paths or []})

    def case(test_id, issues, config, checker):
        directory = out / test_id
        try:
            generated = run(config, directory)
            result = {"test_id":test_id,"reviewer_references":issues,"run":str(directory.relative_to(out)), "assertions":[], "failure_kind":None}
            if generated["status"] != "COMPLETE":
                result.update(status="BLOCKED" if generated["status"] in {"BLOCKED","INCOMPLETE"} else "ERROR",
                              failure_kind="execution" if generated["status"]=="ERROR" else "resource_or_capability", errors=generated["errors"])
            else:
                payload = json.loads((directory / "payload.json").read_text())
                browser = json.loads((directory / "browser.json").read_text())
                result["assertions"] = checker(payload, browser)
                result["status"] = "PASS" if all(a["passed"] for a in result["assertions"]) else "FAIL"
                result["failure_kind"] = None if result["status"]=="PASS" else "correctness"
            write_json(directory / "test_result.json", result)
            results.append(result)
        except Exception as exc:
            results.append({"test_id":test_id,"reviewer_references":issues,"status":"ERROR", "failure_kind":"harness", "error":str(exc),"traceback":traceback.format_exc()})
        print(test_id, results[-1]["status"], flush=True)

    for backend,backend_base in backend_configs.items():
        # Four independent permutations. Equal orders are valid controls, not xfails.
        for porder in [("C:A","C:B"),("C:B","C:A")]:
            for torder in [("C:A","C:B"),("C:B","C:A")]:
                tag = "".join(h[-1] for h in porder)+"-"+"".join(h[-1] for h in torder)
                test_id = f"ALN-001.{backend}.{tag}"
                config = copy.deepcopy(backend_base)
                fixture_dir = out / "inputs" / backend / tag
                fixture_dir.mkdir(parents=True, exist_ok=True)
                permute(FIXTURES / "protein.csv", fixture_dir / "protein.csv", porder)
                permute(FIXTURES / "ptm.csv", fixture_dir / "ptm.csv", torder)
                config["inputs"] = {"protein":str((fixture_dir / "protein.csv").resolve()),"ptm":str((fixture_dir / "ptm.csv").resolve())}
                case(test_id,["R2.M1"],config,lambda p,b,order=porder:alignment_assertions(p,b,order))
        for coherent in [False, True]:
            config = copy.deepcopy(backend_base)
            config["inputs"] = {"protein":str(FIXTURES / ("family_coherent.csv" if coherent else "family.csv"))}
            case(f"ID-001.{backend}."+("control" if coherent else "member-switch"),["R2.M3"],config,lambda p,b,coherent=coherent:identity_assertions(p,b,coherent))
        for limit, shuffled in [(10,False),(4,False),(4,True)]:
            config = copy.deepcopy(backend_base)
            path = FIXTURES / "sites.csv"
            if shuffled:
                path = out / "inputs" / backend / "sites-reversed.csv"
                permute(FIXTURES / "sites.csv", path, ["C:A","C:B"], reverse_rows=True)
            config["inputs"]["ptm"] = str(path.resolve())
            config["regulatory_annotations"] = "fixtures/regulatory.json"
            config["display"]["ptm"]["ptm_max_display"] = limit
            test_id = f"SITE-002.{backend}." + ("control-all" if limit==10 else "reversed" if shuffled else "limited")
            case(test_id,["R2.M5","R2.min"],config,lambda p,b,limit=limit:site_assertions(p,b,limit))
        config = copy.deepcopy(backend_base)
        config["inputs"]["ptm"] = str((FIXTURES/"sites.csv").resolve())
        config["regulatory_annotations"] = "fixtures/regulatory.json"
        case(f"SITE-001.{backend}.priority",["R2.M5"],config,lambda p,b:site_assertions(p,b,4))
        config = copy.deepcopy(backend_base)
        case(f'ALN-001.{backend}.named-legend',['R2.M1'],config,named_legend_assertions)
        config = copy.deepcopy(backend_base)
        config["inputs"]["ptm"] = str((FIXTURES/"ptm_explicit_double.csv").resolve())
        config["regulatory_annotations"] = "fixtures/regulatory_double.json"
        config["display"]["ptm"]["ptm_max_display"] = 10
        config["browser"]["capture_site_annotation_tooltips"] = True
        case(f"PTM-002.{backend}.explicit-double",["R2.M7","R2.M9"],config,lambda p,b:explicit_double_site_assertions(p,b,True))
        config = copy.deepcopy(backend_base)
        config["inputs"]["ptm"] = str((FIXTURES/"ptm_explicit_double.csv").resolve())
        config["regulatory_annotations"] = "fixtures/regulatory_single_double.json"
        config["display"]["ptm"]["ptm_max_display"] = 10
        config["browser"]["capture_site_annotation_tooltips"] = True
        case(f"PTM-002.{backend}.single-site-annotation",["R2.M7","R2.M9"],config,lambda p,b:explicit_double_site_assertions(p,b,True,(127,)))
        config = copy.deepcopy(backend_base)
        config["inputs"]["ptm"] = str((FIXTURES/"ptm_separate_sites.csv").resolve())
        config["display"]["ptm"]["ptm_max_display"] = 10
        case(f"PTM-002.{backend}.separate-rows",["R2.M7","R2.M9"],config,lambda p,b:explicit_double_site_assertions(p,b,False))
    config = copy.deepcopy(backend_configs['CST'])
    config['inputs']['metabolite'] = 'fixtures/metabolite_alignment.csv'
    case('ALN-001.CST.metabolite',['R2.M1','R2.M10'],config,metabolite_catalog_assertions)
    config = copy.deepcopy(backend_configs['CST'])
    config['inputs']['metabolite'] = 'fixtures/metabolite_manual_segments.csv'
    config['browser']['add_metabolite_hmdb'] = EXPECTED['metabolite_manual_add']['hmdb_id']
    case('ALN-001.CST.metabolite-segments',['R2.M1','R2.M10'],config,metabolite_segment_assertions)
    # Demonstrate detectors reject meaningful corruptions of observations, not just crashes.
    mutations=[];mutation_blocks=[]
    for backend in backend_configs:
        try:
            control=out/f'ALN-001.{backend}.AB-AB'
            payload=json.loads((control/'payload.json').read_text());browser=json.loads((control/'browser.json').read_text())
            baseline=alignment_assertions(payload,browser,['C:A','C:B'])
            if not all(c['passed'] for c in baseline):raise RuntimeError('Alignment control did not pass')
            browser['auto_ptm_placements'][0]['fold_change_1']=3
            mutations.append(assertion(f'{backend}: swapped PTM value is detected',not all(c['passed'] for c in alignment_assertions(payload,browser,['C:A','C:B'])),True))
            control=out/f'ID-001.{backend}.control'
            payload=json.loads((control/'payload.json').read_text());browser=json.loads((control/'browser.json').read_text())
            if not all(c['passed'] for c in identity_assertions(payload,browser,True)):raise RuntimeError('Identity control did not pass')
            selected_node(payload,browser)['outline_fold_change_2']=.1
            mutations.append(assertion(f'{backend}: wrong member outline is detected',not all(c['passed'] for c in identity_assertions(payload,browser,True)),True))
            control=out/f'SITE-002.{backend}.control-all'
            payload=json.loads((control/'payload.json').read_text());browser=json.loads((control/'browser.json').read_text())
            if not all(c['passed'] for c in site_assertions(payload,browser,10,include_geometry=False)):raise RuntimeError('Site control did not pass')
            browser['auto_ptm_placements']=[p for p in browser['auto_ptm_placements'] if p['siteLabel']!='50']
            browser['context_menus'][0]['ptm_site_labels'].remove('50')
            mutations.append(assertion(f'{backend}: lost site is detected',not all(c['passed'] for c in site_assertions(payload,browser,10,include_geometry=False)),True))
        except Exception as exc:
            mutation_blocks.append(f'{backend}: successful controls required: {exc}')
    mutation_bad=any(not c['passed'] for c in mutations)
    results.append({'test_id':'HARNESS-002.assertion-sensitivity','reviewer_references':[],'status':'ERROR' if mutation_bad else 'BLOCKED' if mutation_blocks else 'PASS','failure_kind':'harness' if mutation_bad else None,'assertions':mutations,'reason':'; '.join(mutation_blocks)})
    changed = [str(p) for p in protected if checksum(p) != before[str(p)]]
    results.append({"test_id":"HARNESS-001.protected-files","reviewer_references":[],"status":"ERROR" if changed else "PASS", "failure_kind":"harness" if changed else None,"changed_files":changed})
    write_json(out / "protected_files.json", {"before":list(before.values()),"changed":changed})
    # Copy hand-authored expectations into the run, independent from actual evidence.
    write_json(out / "expected.json", EXPECTED)
    counts = {s:sum(r["status"]==s for r in results) for s in ["PASS","FAIL","ERROR","BLOCKED"]}
    summary = {"schema_version":1,"suite":"initial","complete":counts["BLOCKED"]==0 and counts["ERROR"]==0,
               "counts":counts,"tests":results, "notes":["No xfail markers; FAIL means semantic disagreement, ERROR means execution or harness failure.","Known failures remain correctness failures. Unsupported capabilities and unresolved rules are BLOCKED."]}
    write_json(out / "coverage_matrix.json", {backend:[{"test_id":t["test_id"],"status":t["status"]} for t in results if f".{backend}." in t["test_id"]] for backend in backend_configs})
    write_json(out / "summary.json", summary)
    write_json(out / "manifest.json", manifest({"backends":backend_configs},[FIXTURES / "expected.json",*Path(__file__).parent.glob('*.py')]))
    (out / "summary.txt").write_text("\n".join(f'{r["status"]}: {r["test_id"]}' for r in results)+f'\nCounts: {counts}\nComplete: {summary["complete"]}\n',encoding="utf-8")
    print(json.dumps(counts), "complete=", summary["complete"], flush=True)
    return 2 if counts["ERROR"] or counts["BLOCKED"] else 1 if counts["FAIL"] else 0
