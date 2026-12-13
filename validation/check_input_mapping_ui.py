"""Browser regression for upload, role assignment, comparison alignment and Run."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from validation.check_input_species_ui import _chrome_path, _free_port


def main():
    from playwright.sync_api import sync_playwright, expect
    import requests

    output = ROOT / "validation_artifacts/input-mapping-ui"
    output.mkdir(parents=True, exist_ok=True)
    fixtures = {
        "protein": "Gene,DrugA_log2FC,Notes,UniProt,DrugB_log2FC,DrugA_q\nMapk3,1.2,example,P00015,-0.4,0.01\n",
        "ptm": "Site position,DrugA-log2FC,UniProt\n202,0.9,P00015\n",
        "metabolite": "HMDB,DrugA_log2FC,DrugB_log2FC\nHMDB0000001,1.1,-0.3\n",
    }
    for role, text in fixtures.items():
        (output / f"{role}.csv").write_text(text, encoding="utf-8")
    port = _free_port()
    env = dict(os.environ, M5_PORT=str(port))
    checks = []
    errors = []
    with (output / "app.log").open("w", encoding="utf-8") as log:
        process = subprocess.Popen([sys.executable, "app.py"], cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
    try:
        deadline = time.monotonic() + 60
        while time.monotonic() < deadline:
            if process.poll() is not None:
                raise RuntimeError((output / "app.log").read_text(encoding="utf-8")[-6000:])
            try:
                if requests.get(f"http://127.0.0.1:{port}", timeout=1).status_code == 200:
                    break
            except requests.RequestException:
                time.sleep(.25)
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True, executable_path=_chrome_path())
            page = browser.new_page(viewport={"width": 1440, "height": 1100})
            page.on("pageerror", lambda error: errors.append(str(error)))
            page.goto(f"http://127.0.0.1:{port}", wait_until="domcontentloaded")
            page.get_by_text("Input", exact=True).first.click()
            page.locator("#input_protein_upload").wait_for(state="attached", timeout=30000)
            page.locator('.mk-layout-example[data-layout="two_dimensions"]:visible').click()
            page.locator("#input_species").select_option("mouse")
            for role in ("ptm", "metabolite", "protein"):
                page.locator(f"#input_{role}_upload").set_input_files(str(output / f"{role}.csv"))
                expect(page.locator(f"#map_file_{role}")).to_contain_text("File read", timeout=30000)
            checks.append("Optional datasets upload before protein")
            expect(page.locator("select[id^='map_role_']")).to_have_count(0)
            expect(page.locator("select[id^='map_category_'][id$='_protein_uniprot']")).to_have_value("3")
            comparison_control = page.locator("select[id^='map_category_'][id$='_protein_comparison']")
            expect(comparison_control).to_have_values(["1", "4"])
            outline_control = page.locator("select[id^='map_category_'][id$='_protein_outline']")
            outline_control.locator("..").locator(".selectize-input").click()
            outline_control.locator("..").locator(".selectize-input input").fill("DrugA_q")
            page.locator(".selectize-dropdown-content .option[data-value='5']:visible").click()
            expect(outline_control).to_have_values(["5"])
            checks.append("Category selectors prefill identifiers and comparisons and allow searchable outline selection")
            page.locator("#map_build_alignment").click()
            page.locator("#map_apply").wait_for(timeout=15000)
            expect(page.locator("select.mk-align-locked")).to_have_count(2)
            expect(page.locator("select.mk-align-locked").first).to_be_disabled()
            expect(page.locator("select.mk-align-locked").first).to_contain_text("DrugA_log2FC")
            checks.append("Protein comparison columns show in locked boxes")
            expect(page.locator("select[id^='map_fill_'][id$='_ptm_p4']")).to_have_value("")
            expect(page.locator("select[id^='map_fill_'][id$='_ptm_p4'] option:checked")).to_have_text("Not measured in this dataset")
            page.locator("select[id^='map_fill_'][id$='_ptm_p1']").select_option("")
            page.locator("#map_apply").click()
            expect(page.locator("#map_review_panel")).to_contain_text("not assigned to any comparison row: DrugA-log2FC (column 2)", timeout=15000)
            expect(page.locator("#input_run_pipeline")).to_be_disabled()
            expect(page.locator(".mk-align-invalid select[id^='map_fill_'][id$='_ptm_p1']")).to_have_count(1)
            checks.append("A comparison column left out of every row blocks Run, is named and its cells are outlined")
            page.locator("select[id^='map_fill_'][id$='_ptm_p1']").select_option("1")
            expect(page.locator(".mk-align-invalid select[id^='map_fill_'][id$='_ptm_p1']")).to_have_count(0)
            expect(page.locator("select[id^='map_fill_'][id$='_ptm_p4'] option[value='1']")).to_be_disabled()
            checks.append("A column chosen in one row cannot be chosen again in another")
            page.locator("select[id^='map_outline_'][id$='_protein_p1']").select_option("5")
            page.locator("#map_apply").click()
            expect(page.locator("#map_review_panel")).to_contain_text("2 comparisons ready", timeout=15000)
            expect(page.locator("#map_review_panel")).to_contain_text("PTM 1: DrugB_log2FC")
            expect(page.locator("#input_run_pipeline")).to_be_enabled()
            checks.append("Mapping validates original column order, outlines and explicit omissions")
            label = page.locator("input[id^='map_label_'][id$='_p1']")
            label.fill("Drug A vs vehicle")
            label.press("Tab")
            expect(page.locator("#input_run_pipeline")).to_be_disabled(timeout=15000)
            page.locator("#map_apply").click()
            expect(page.locator("#input_run_pipeline")).to_be_enabled(timeout=15000)
            checks.append("Editing a mapping invalidates committed data")
            page.screenshot(path=str(output / "desktop.png"), full_page=True)
            page.locator("#input_run_pipeline").click()
            expect(page.locator(".input-run-status")).to_contain_text("run complete", timeout=120000)
            checks.append("Mapped datasets complete the production Run pipeline")
            page.locator("#map_remove_ptm").click()
            expect(page.locator("#map_file_ptm")).to_contain_text("No file loaded")
            expect(page.locator("#input_run_pipeline")).to_be_disabled()
            checks.append("Removing an optional file invalidates stale results")
            expect(page.locator("#input_ptm_upload")).to_have_value("")
            # Replacing protein data must expose source coordinates for bad measurements.
            (output / "invalid.csv").write_text("Gene,DrugA_log2FC,UniProt\nMapk3,not-a-number,P00015\n", encoding="utf-8")
            page.locator("#input_protein_upload").set_input_files(str(output / "invalid.csv"))
            expect(page.locator("#map_file_protein")).to_contain_text("invalid.csv")
            page.locator("#map_remove_metabolite").click()
            page.locator("#map_build_alignment").click()
            page.locator("#map_apply").click()
            expect(page.locator("#map_review_panel")).to_contain_text("Source row 2, source column 2 (DrugA_log2FC)")
            expect(page.locator("#input_run_pipeline")).to_be_disabled()
            checks.append("File replacement reports original source coordinates for invalid values")
            # Hidden outline inputs do not exist in Shiny; neither validation nor
            # readiness may try to read them when the dataset has no outlines.
            (output / "no_outlines.csv").write_text("Gene,DrugA_log2FC,UniProt\nMapk3,1.2,P00015\n", encoding="utf-8")
            page.locator("#input_protein_upload").set_input_files(str(output / "no_outlines.csv"))
            expect(page.locator("#map_file_protein")).to_contain_text("no_outlines.csv")
            page.locator("#map_build_alignment").click()
            expect(page.locator("#map_apply")).to_be_visible()
            expect(page.locator("select[id^='map_outline_']")).to_have_count(0)
            page.locator("#map_apply").click()
            expect(page.locator("#map_review_panel")).to_contain_text("1 comparisons ready", timeout=15000)
            expect(page.locator("#input_run_pipeline")).to_be_enabled()
            checks.append("No-outline mappings validate and enable Run without reading absent inputs")
            page.locator('.mk-layout-example[data-layout="outline_significance"]:visible').click()
            expect(page.locator("select[id^='map_category_'][id$='_protein_outline']").locator("..")).to_be_hidden()
            expect(page.locator("select[id^='map_category_'][id$='_protein_pvalue']").locator("..")).to_be_visible()
            expect(page.locator("select[id^='map_category_'][id$='_protein_significance']").locator("..")).to_be_hidden()
            expect(page.locator("#input_significance_threshold")).to_be_visible()
            page.locator('#input_significance_source input[value="plus"]').check()
            expect(page.locator("select[id^='map_category_'][id$='_protein_pvalue']").locator("..")).to_be_hidden()
            expect(page.locator("select[id^='map_category_'][id$='_protein_significance']").locator("..")).to_be_visible()
            expect(page.locator("#input_significance_threshold")).to_be_hidden()
            expect(page.locator("select[id^='map_category_'][id$='_protein_tooltip']").locator("..")).to_be_visible()
            checks.append("Significance layout switches p/q and + columns while retaining tooltips")
            page.locator('#input_significance_source input[value="p_q"]').check()
            (output / "significance.csv").write_text(
                "Gene,FC_log2FC,UniProt,Q\nMapk3,1.2,P00015,0.04\n", encoding="utf-8")
            page.locator("#input_protein_upload").set_input_files(str(output / "significance.csv"))
            expect(page.locator("#map_file_protein")).to_contain_text("significance.csv")
            page.locator("select[id^='map_category_'][id$='_protein_pvalue']").evaluate(
                "element => element.selectize.addItem('3')")
            page.locator("#map_build_alignment").click()
            expect(page.locator("select[id^='map_significance_'][id$='_protein_p1']")).to_have_value("3")
            page.locator("#map_apply").click()
            expect(page.locator("#map_review_panel")).to_contain_text("1 comparisons ready", timeout=15000)
            checks.append("A p/q column aligns and validates through the Input workflow")
            page.set_viewport_size({"width": 390, "height": 844})
            page.screenshot(path=str(output / "mobile.png"), full_page=True)
            assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth + 1"), "Page overflows mobile viewport"
            checks.append("Narrow layout keeps tables inside scrolling containers")
            page.set_viewport_size({"width": 1440, "height": 1100})
            page.locator("input[name='input_mode'][value='examples']").check()
            page.locator("#input_example").select_option("aldehoff")
            expect(page.locator("#map_file_metabolite")).to_contain_text("aldehoff_metabolomics.txt")
            page.locator("#input_example").select_option("gassaway")
            expect(page.locator("#map_file_ptm")).to_contain_text("gassaway_phospho_wPPN.txt")
            expect(page.locator("#map_file_metabolite")).to_have_text("No file loaded")
            expect(page.locator("#map_review_panel")).to_contain_text("comparisons ready", timeout=20000)
            expect(page.locator("#input_species")).to_be_hidden()
            expect(page.locator("#map_apply")).to_be_hidden()
            expect(page.locator("#input_run_pipeline")).to_be_enabled(timeout=20000)
            page.locator("#input_run_pipeline").click()
            expect(page.locator(".input-run-status")).to_contain_text("Navigation unlocked", timeout=120000)
            other = browser.new_page()
            other.goto(f"http://127.0.0.1:{port}", wait_until="domcontentloaded")
            other.get_by_text("Input", exact=True).first.click()
            other.locator("input[name='input_mode'][value='examples']").check()
            other.locator("#input_example").select_option("udeshi")
            expect(other.locator("#map_file_ptm")).to_contain_text("udeshi_ubiquitylome.txt")
            page.locator("#input_clear").click()
            expect(page.locator("input[name='input_mode'][value='user']")).to_be_checked()
            expect(page.locator("#input_species")).to_have_value("human")
            expect(page.locator("#input_example")).to_have_value("")
            expect(page.locator("#map_file_protein")).to_contain_text("No file loaded")
            expect(page.locator("#input_protein_upload")).to_have_value("")
            expect(page.locator("#input_run_pipeline")).to_be_disabled()
            expect(other.locator("#input_example")).to_have_value("udeshi")
            expect(other.locator("#map_file_ptm")).to_contain_text("udeshi_ubiquitylome.txt")
            other.close()
            checks.append("Example switching removes unused datasets and Clear Input resets only its own session")
            assert not errors, errors
            browser.close()
        (output / "summary.json").write_text(json.dumps({"status": "PASS", "checks": checks}, indent=2))
        print(json.dumps({"status": "PASS", "checks": checks}, indent=2), flush=True)
        return 0
    except Exception as exc:
        if "page" in locals():
            try:
                page.screenshot(path=str(output / "error.png"), full_page=True)
                (output / "page.txt").write_text(page.locator("body").inner_text(), encoding="utf-8")
            except Exception:
                pass
        print(json.dumps({"status": "FAIL", "checks": checks, "error": str(exc), "browser_errors": errors}, indent=2), flush=True)
        raise
    finally:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait(timeout=5)


if __name__ == "__main__":
    raise SystemExit(main())
