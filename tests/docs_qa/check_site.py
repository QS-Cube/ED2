#!/usr/bin/env python3
"""Check a built MkDocs site without contacting external sites or running JS."""

import argparse
from collections import Counter
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import sys
from urllib.parse import unquote, urljoin, urlparse

from site_contract import DISPLAY_MINIMA, REQUIRED_PAGES, THEORY_SECTIONS

ORIGIN = "https://ed2-docs.invalid/"


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__(convert_charrefs=True)
        self.ids = Counter()
        self.references = []
        self.hrefs = set()
        self.display_math = 0
        self.math = 0
        self.canonical = None
        self.sha256 = hashlib.sha256(path.read_bytes()).hexdigest()
        self.feed(path.read_text(encoding="utf-8"))

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids[attrs["id"]] += 1
        if tag == "a" and attrs.get("href"):
            self.hrefs.add(attrs["href"])
        if tag == "link" and attrs.get("rel") == "canonical":
            self.canonical = attrs.get("href")
        key = "href" if tag in ("a", "link") else "src"
        if tag in ("a", "link", "script", "img", "iframe") and attrs.get(key):
            self.references.append((tag, attrs[key]))
        if "arithmatex" in (attrs.get("class") or "").split():
            self.math += 1
            self.display_math += int(tag == "div")


def checked_path(site, path):
    target = (site / path).resolve()
    if target != site and site not in target.parents:
        raise ValueError("Reference leaves site: " + path)
    return target


def audit(site):
    site = site.resolve()
    pages = {str(path.relative_to(site)): Page(path)
             for path in sorted(site.rglob("*.html"))}
    if not pages or "index.html" not in pages:
        raise ValueError("Expected a complete built site including index.html")
    # MkDocs 404.html deliberately uses absolute paths under site_url (for
    # example /en/latest/); ordinary pages use relative links. Resolve both
    # against the same publication prefix rather than silently skipping 404.
    prefix = urlparse(pages["index.html"].canonical or ORIGIN).path
    prefix = "/" + prefix.strip("/") + "/" if prefix.strip("/") else "/"
    base = ORIGIN.rstrip("/") + prefix
    errors = []
    for name in REQUIRED_PAGES:
        if name not in pages:
            errors.append("Missing required page: " + name)
    checked_links = 0
    external_references = set()
    for name, page in pages.items():
        for anchor, count in page.ids.items():
            if count > 1:
                errors.append("Duplicate id {} in {}".format(anchor, name))
        for tag, reference in page.references:
            parsed = urlparse(urljoin(base + name, reference))
            if parsed.scheme not in ("http", "https"):
                continue
            if parsed.netloc != "ed2-docs.invalid":
                external_references.add(reference)
                continue
            full_path = unquote(parsed.path)
            if not full_path.startswith(prefix):
                errors.append("Internal reference outside publication prefix {} from {}".format(reference, name))
                continue
            path = full_path[len(prefix):]
            try:
                target = checked_path(site, path)
                if target.is_dir():
                    target = target / "index.html"
                if not target.is_file():
                    errors.append("Missing internal target {} from {}".format(reference, name))
                    continue
                checked_links += 1
                if parsed.fragment and tag == "a" and target.suffix == ".html":
                    target_name = str(target.relative_to(site))
                    anchor = unquote(parsed.fragment)
                    if anchor not in pages[target_name].ids:
                        errors.append("Missing anchor {} from {}".format(reference, name))
            except ValueError as error:
                errors.append("{} from {}".format(error, name))

    overview_name = "theory/algorithms/index.html"
    overview = pages.get(overview_name)
    if overview:
        if overview.ids["theory-and-algorithms"] != 1:
            errors.append("Missing unique theory overview heading")
        links = {urljoin(base + overview_name, href) for href in overview.hrefs}
        for chapter, anchors in THEORY_SECTIONS.items():
            page = pages.get("theory/{}/index.html".format(chapter))
            if page is None:
                continue
            for anchor in anchors:
                if overview.ids[anchor] != 1:
                    errors.append("Missing unique legacy anchor: " + anchor)
                if page.ids[anchor] != 1:
                    errors.append("Missing unique destination anchor: " + anchor)
                destination = base + "theory/{}/#{}".format(chapter, anchor)
                if destination not in links:
                    errors.append("Missing compatibility link: " + destination)
            if page.display_math < DISPLAY_MINIMA[chapter]:
                errors.append("Display-math count {} < {} in {}".format(
                    page.display_math, DISPLAY_MINIMA[chapter], chapter))
    return {
        "status": "FAIL" if errors else "PASS",
        "scope": "built-site internal links, anchors and math markup; no JS execution or external-link validation",
        "html_pages": len(pages),
        "publication_path_prefix": prefix,
        "internal_references_checked": checked_links,
        "legacy_theory_anchors": sum(len(v) for v in THEORY_SECTIONS.values()),
        "minimum_theory_display_math": sum(DISPLAY_MINIMA.values()),
        "math_containers": sum(page.math for page in pages.values()),
        "html_sha256": {name: page.sha256 for name, page in pages.items()},
        "external_references_not_checked": sorted(external_references),
        "errors": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    try:
        result = audit(args.site)
    except (OSError, ValueError) as error:
        result = {"status": "FAIL", "error": str(error)}
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(encoded, encoding="utf-8")
    if result["status"] == "PASS":
        print("ED2_DOCS_STATIC_PASS pages={} internal_references={} legacy_anchors={}".format(
            result["html_pages"], result["internal_references_checked"],
            result["legacy_theory_anchors"]))
    else:
        print(encoded, end="", file=sys.stderr)
    return int(result["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
