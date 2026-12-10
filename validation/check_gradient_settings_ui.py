"""Exercise the two real gradient Apply buttons against an isolated Shiny server."""
import json
import threading
import time

import requests
import uvicorn
from playwright.sync_api import sync_playwright, expect

from MapKinase_WebApp.m5_main_ui import app
from validation.check_input_species_ui import _chrome_path, _free_port


def main():
    port = _free_port()
    server = uvicorn.Server(uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error"))
    thread = threading.Thread(target=server.run, daemon=True)
    thread.start()
    url = f"http://127.0.0.1:{port}"
    try:
        for _ in range(100):
            try:
                if requests.get(url, timeout=1).status_code == 200:
                    break
            except requests.RequestException:
                pass
            time.sleep(.1)
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True, executable_path=_chrome_path())
            page = browser.new_page()
            page.goto(url, wait_until="domcontentloaded")
            page.get_by_text("Input", exact=True).first.click()
            page.locator("input[name='input_mode'][value='examples']").check()
            page.locator("#input_example").select_option("gassaway")
            expect(page.locator("#input_example_status")).to_contain_text("Gassaway loaded")
            expect(page.locator("#input_run_pipeline")).to_be_enabled(timeout=20000)
            page.locator("#input_run_pipeline").click()
            expect(page.locator(".input-run-status")).to_contain_text("Navigation unlocked", timeout=120000)

            def tab(name):
                page.locator(f'#bookmark_selector a[data-value="{name}"]').click()

            tab("settings")
            page.locator("#settings_gradient_table_editor").wait_for(state="attached")

            def saved(outline=False):
                identifier = "settings_outline_gradient_stops_json" if outline else "settings_gradient_stops_json"
                rows = json.loads(page.locator("#" + identifier).input_value())["rows"]
                return {float(row["value"]): row["color"] for row in rows}

            def edit(colors, outline=False):
                table = "settings_outline_gradient_table_editor" if outline else "settings_gradient_table_editor"
                page.evaluate("""({table, colors}) => {
                    document.querySelectorAll('#' + table + ' tbody tr').forEach(row => {
                        const value = row.querySelector('.mk-grad-value');
                        const color = row.querySelector('.mk-grad-color');
                        if (value.value !== '' && colors[value.value]) {
                            color.value = colors[value.value];
                            color.dispatchEvent(new Event('change', {bubbles: true}));
                        }
                    });
                }""", {"table": table, "colors": colors})

            def wait_saved(colors, outline=False):
                identifier = "settings_outline_gradient_stops_json" if outline else "settings_gradient_stops_json"
                page.wait_for_function("""({identifier, colors}) => {
                    const rows = JSON.parse(document.getElementById(identifier).value).rows;
                    return rows.every(row => {
                        const rgb = row.color;
                        const hex = Array.isArray(rgb) ? '#' + rgb.map(c => c.toString(16).padStart(2,'0')).join('') : rgb;
                        return colors[String(row.value)] === hex;
                    });
                }""", arg={"identifier": identifier, "colors": colors})

            def figure_settings(expected_node_color):
                tab("figure")
                selector = '#figure_pathway_preview [id="pathway-data"]'
                data = page.locator(selector)
                data.wait_for(state="attached", timeout=30000)
                page.wait_for_function("""({selector, color}) => {
                    const text = document.querySelector(selector)?.textContent;
                    if (!text) return false;
                    const current = JSON.parse(text).general_data.settings.gradient_stops[0].color;
                    return JSON.stringify(current) === JSON.stringify(color);
                }""", arg={"selector": selector, "color": expected_node_color})
                return json.loads(data.text_content())["general_data"]["settings"]

            defaults = {-2.: [2, 81, 150], 0.: [255, 255, 255], 2.: [253, 179, 56]}
            assert saved() == defaults
            tab("settings")
            page.locator("#settings_outline_use_node_gradient").uncheck()
            expect(page.locator("#settings_outline_gradient_table_editor")).to_be_visible()
            node = {"-2": "#112233", "0": "#ffffff", "2": "#445566"}
            outline = {"-2": "#aa0000", "0": "#00aa00", "2": "#0000aa"}
            edit(node)
            edit(outline, outline=True)
            assert saved() == defaults and saved(True) == defaults
            page.locator("#settings_apply_outline_gradient").click()
            wait_saved(outline, outline=True)
            assert saved() == defaults, "Outline Apply changed the node gradient"
            settings = figure_settings([2, 81, 150])
            assert settings["gradient_stops"][0]["color"] == [2, 81, 150]
            assert settings["outline_gradient_stops"][0]["color"] == [170, 0, 0]
            assert settings["outline_use_node_gradient"] is False
            assert settings["use_black_protein_outlines"] is False
            tab("settings")
            page.locator("#settings_apply_gradient").click()
            wait_saved(node)
            wait_saved(outline, outline=True)
            settings = figure_settings([17, 34, 51])
            assert settings["gradient_stops"][0]["color"] == [17, 34, 51]
            assert settings["outline_gradient_stops"][0]["color"] == [170, 0, 0]
            tab("settings")
            # Unsaved outline edits must stay separate from a later node Apply.
            edit({"-2": "#eeeeee", "0": "#dddddd", "2": "#cccccc"}, outline=True)
            node["2"] = "#778899"
            edit(node)
            page.locator("#settings_apply_gradient").click()
            wait_saved(node)
            wait_saved(outline, outline=True)
            # Every preset replaces the configured stops with the correct three values.
            page.locator("#settings_gradient_preset").select_option("red_blue")
            page.locator("#settings_gradient_preset").select_option("main_default")
            actual = page.locator("#settings_gradient_table_editor").evaluate("""table => [...table.querySelectorAll('tbody tr')]
                .filter(row => row.querySelector('.mk-grad-value').value !== '')
                .map(row => [Number(row.querySelector('.mk-grad-value').value), row.querySelector('.mk-grad-color').value])""")
            assert actual == [[-2, "#025196"], [0, "#ffffff"], [2, "#fdb338"]], actual
            fresh = browser.new_page()
            fresh.goto(url, wait_until="domcontentloaded")
            fresh.locator("#settings_gradient_stops_json").wait_for(state="attached")
            initial = json.loads(fresh.locator("#settings_gradient_stops_json").input_value())["rows"]
            assert initial[0]["color"] == [2, 81, 150] and initial[-1]["color"] == [253, 179, 56]
            browser.close()
            print("PASS: default direction, separate drafts/actions, live viewer metadata, and fresh session defaults")
    finally:
        server.should_exit = True
        thread.join(timeout=10)


if __name__ == "__main__":
    main()
