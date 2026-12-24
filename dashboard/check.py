"""Manual browser regression test for the published survey. Requires Playwright."""
import json
import shutil
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread
from xml.etree.ElementTree import parse

from playwright.sync_api import sync_playwright

docs = Path(__file__).resolve().parents[1] / "docs"
data = json.loads((docs / "data.json").read_text())
assert data["targets"] and all(t[k] for t in data["targets"] for k in ("light","fold","power"))
handler = partial(SimpleHTTPRequestHandler, directory=str(docs))
with ThreadingHTTPServer(("127.0.0.1", 0), handler) as server, sync_playwright() as pw:
    Thread(target=server.serve_forever, daemon=True).start()
    browser = pw.chromium.launch(executable_path=shutil.which("chromium"))
    for width in (1440, 768, 390, 320):
        page = browser.new_page(viewport={"width": width, "height": 900}, reduced_motion="reduce")
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto("http://127.0.0.1:%d/" % server.server_port)
        page.wait_for_selector("#eventPlot svg")
        page.wait_for_selector("#rows tr")
        assert page.locator("#beatView circle").count()==17
        assert "17 of 17" in page.inner_text("#beatResult")
        page.select_option("#sourceView","SAP")
        page.select_option("#waveView","1")
        assert "16 of 17" in page.inner_text("#beatResult")
        assert page.locator("#beatView circle").count()==17
        page.fill("#kic", page.locator("#rows td:nth-child(2)").first.inner_text())
        assert page.locator("#rows tr").count() >= 1
        page.fill("#kic", "")
        page.select_option("#match", "1")
        assert page.locator("#rows td:last-child").first.inner_text() == "Yes"
        page.select_option("#match", "all")
        page.wait_for_selector("#chart svg")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        for kind in ("fold", "power", "light"):
            page.click("[data-plot=%s]" % kind)
            assert page.locator("#chart svg").get_attribute("aria-label")
        page.select_option("#sort", "score")
        first = max(data["targets"], key=lambda t: t["score"] or 0)
        assert first["id"] in page.inner_text("#target")
        page.fill("#query","no such TIC")
        assert not page.is_visible("#detail")
        page.fill("#query",data["targets"][0]["id"])
        page.locator("#chart svg").press("ArrowRight")
        assert page.is_visible("#chart .tip")
        plot = page.locator("#chart svg")
        plot.scroll_into_view_if_needed()
        rect = plot.bounding_box()
        y = rect["y"] + 120
        page.mouse.move(rect["x"]+65, y)
        page.mouse.down()
        page.mouse.move(rect["x"] + rect["width"]*.86, y)
        page.mouse.up()
        assert page.is_enabled("#reset")
        page.click("#reset")
        with page.expect_download() as event:
            page.click("#save")
        assert parse(event.value.path()).getroot().tag.endswith("svg")
        assert not errors, errors
        page.close()
    browser.close()
    server.shutdown()
print("Survey, field note, sorting, search, zoom, reset and SVG export passed.")
