#!/usr/bin/env python3
"""Render a built ED2 site in Chromium; optionally use pinned local MathJax."""

import argparse
from contextlib import contextmanager
from functools import partial
import hashlib
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from importlib.metadata import version
import json
import mimetypes
from pathlib import Path
import sys
from threading import Thread
from urllib.parse import unquote, urlparse

from check_site import Page, audit as audit_static
from site_contract import REQUIRED_PAGES

MATHJAX_PREFIX = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/"
PINNED_MATHJAX = "3.2.2"


@contextmanager
def serve(site, prefix):
    class Handler(SimpleHTTPRequestHandler):
        def do_GET(self):
            if not urlparse(self.path).path.startswith(prefix):
                self.send_error(404)
                return
            self.path = self.path[len(prefix) - 1:]
            super().do_GET()

        def log_message(self, *args):
            pass

    server = ThreadingHTTPServer(("127.0.0.1", 0), partial(Handler, directory=str(site)))
    thread = Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield "http://127.0.0.1:{}".format(server.server_port) + prefix
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


def local_mathjax(path):
    path = path.resolve()
    package = path.parent / "package.json"
    metadata = json.loads(package.read_text(encoding="utf-8"))
    if metadata.get("name") != "mathjax" or metadata.get("version") != PINNED_MATHJAX:
        raise ValueError("Offline QA requires npm mathjax@" + PINNED_MATHJAX)
    entry = path / "tex-mml-chtml.js"
    if not entry.is_file():
        raise ValueError("Missing MathJax tex-mml-chtml.js")
    return path, {
        "version": metadata["version"],
        "entry_sha256": hashlib.sha256(entry.read_bytes()).hexdigest(),
        "mode": "pinned local npm assets routed to the existing CDN URL",
        "live_cdn_validated": False,
    }


def render_math(page):
    page.wait_for_function("window.MathJax && window.MathJax.startup && window.MathJax.startup.promise")
    return page.evaluate("""async () => {
      let timer;
      try {
        await Promise.race([
          MathJax.startup.promise,
          new Promise((_, reject) => {
            timer = setTimeout(() => reject(new Error('MathJax startup timeout')), 30000);
          })
        ]);
      } finally { clearTimeout(timer); }
      const nodes = Array.from(document.querySelectorAll('.md-content .arithmatex'));
      const missing = nodes.filter(node => !node.querySelector('mjx-container'));
      const errors = Array.from(document.querySelectorAll('mjx-merror, [data-mjx-error]'));
      return {
        math_containers: nodes.length,
        rendered_containers: nodes.length - missing.length,
        missing: missing.slice(0, 10).map(node => node.textContent),
        errors: errors.slice(0, 10).map(node => node.getAttribute('data-mjx-error') || node.textContent),
        mathjax_version: MathJax.version
      };
    }""")


def audit(site, mathjax_es5, executable_path=None):
    static = audit_static(site)
    if static["status"] != "PASS":
        raise ValueError("Static-site checks must pass first: " + "; ".join(static["errors"][:5]))
    assets = None
    mathjax = {"mode": "live CDN", "live_cdn_validated": False}
    if mathjax_es5:
        assets, mathjax = local_mathjax(mathjax_es5)
    # Delayed import allows static-only checks and useful dependency errors.
    from playwright.sync_api import sync_playwright

    pages = sorted(set(REQUIRED_PAGES) | {
        name for name in static["html_sha256"]
        if Page(site / name).math and name != "404.html"
    })
    errors, rendered, mobile = [], [], []
    asset_hashes = {}
    with serve(site, static["publication_path_prefix"]) as base:
        with sync_playwright() as playwright:
            launch_options = {"headless": True}
            if executable_path:
                launch_options["executable_path"] = str(executable_path)
            browser = playwright.chromium.launch(**launch_options)
            browser_version = browser.version
            context = browser.new_context(viewport={"width": 1280, "height": 900})
            context.set_default_timeout(30000)
            origin = urlparse(base).netloc

            def route_request(route):
                url = route.request.url
                if url.startswith(MATHJAX_PREFIX) and assets:
                    relative = unquote(urlparse(url).path.split("/es5/", 1)[1])
                    target = (assets / relative).resolve()
                    if assets not in target.parents or not target.is_file():
                        errors.append("Missing or unsafe MathJax asset: " + relative)
                        route.abort()
                        return
                    content = target.read_bytes()
                    asset_hashes[relative] = hashlib.sha256(content).hexdigest()
                    content_type = mimetypes.guess_type(str(target))[0] or "application/octet-stream"
                    route.fulfill(status=200, content_type=content_type, body=content,
                                  headers={"Access-Control-Allow-Origin": "*"})
                elif urlparse(url).netloc == origin:
                    route.continue_()
                elif url.startswith(MATHJAX_PREFIX) and not assets:
                    route.continue_()
                else:
                    # Google webfonts and other external resources are not
                    # prerequisites for testing local navigation/MathJax.
                    route.abort()

            context.route("**/*", route_request)
            page = context.new_page()
            page.on("pageerror", lambda error: errors.append("JS: " + str(error)))
            for name in pages:
                response = page.goto(base + name, wait_until="domcontentloaded")
                if response is None or response.status != 200:
                    raise ValueError("Browser could not load " + name)
                page.locator(".md-content").wait_for(state="visible")
                result = render_math(page)
                result.update({"page": name, "html_sha256": static["html_sha256"][name]})
                if result["missing"] or result["errors"]:
                    errors.append("Unrendered or erroneous math in " + name)
                rendered.append(result)
                print("ED2_DOCS_BROWSER_PAGE {} math={}".format(name, result["rendered_containers"]), flush=True)

            page.set_viewport_size({"width": 390, "height": 844})
            for start, label, target in (
                ("theory/symmetry-adapted-basis/", "Overview", "theory/algorithms/"),
                ("vp/mixed_spin_plateau/", "Symmetry-breaking response near saturation",
                 "vp/symmetry_breaking_response/"),
            ):
                page.goto(base + start, wait_until="domcontentloaded")
                render_math(page)
                page.locator('.md-header label[for="__drawer"]').click()
                if not page.locator("#__drawer").is_checked():
                    raise ValueError("Mobile navigation drawer did not open")
                sidebar = page.locator(".md-sidebar--primary")
                sidebar.get_by_role("link", name=label, exact=True).click()
                page.wait_for_url(base + target)
                page.locator(".md-content").wait_for(state="visible")
                result = render_math(page)
                if result["missing"] or result["errors"]:
                    errors.append("Mobile math error in " + target)
                mobile.append({"start": start, "target": target, "link": label,
                               "drawer_opened": True, "navigation_completed": True,
                               "math_containers": result["math_containers"]})
            context.close()
            browser.close()
    if not assets and not errors:
        mathjax["live_cdn_validated"] = True
    mathjax["requested_asset_sha256"] = asset_hashes
    return {
        "status": "FAIL" if errors else "PASS",
        "scope": "local built-site Chromium rendering and mobile navigation; not a deployed Read the Docs check",
        "browser": browser_version, "playwright": version("playwright"),
        "mathjax": mathjax,
        "desktop": {"viewport": {"width": 1280, "height": 900}, "pages": rendered},
        "mobile": {"viewport": {"width": 390, "height": 844}, "navigation": mobile},
        "errors": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    parser.add_argument("--mathjax-es5", type=Path,
                        help="Installed npm mathjax@3.2.2 es5 directory; omit for a separate live-CDN check")
    parser.add_argument("--executable-path", type=Path,
                        help="Optional already-installed Chromium executable")
    parser.add_argument("--json-out", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = audit(args.site.resolve(), args.mathjax_es5, args.executable_path)
    except Exception as error:
        # A dependency/network/browser failure must never appear as PASS.
        result = {"status": "FAIL", "error": "{}: {}".format(type(error).__name__, error),
                  "scope": "browser QA did not complete; no deployed-site claim"}
    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if result["status"] == "PASS":
        print("ED2_DOCS_BROWSER_PASS pages={} mobile_navigations={}".format(
            len(result["desktop"]["pages"]), len(result["mobile"]["navigation"])))
    else:
        print(json.dumps(result, indent=2, sort_keys=True), file=sys.stderr)
    return int(result["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
