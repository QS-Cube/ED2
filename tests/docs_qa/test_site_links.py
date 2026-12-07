#!/usr/bin/env python3
"""Regression tests for publication-prefix and broken-link failure handling."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import check_site


class SiteLinks(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.root = Path(self.directory.name)
        (self.root / "next").mkdir()
        (self.root / "assets").mkdir()
        (self.root / "assets/style.css").write_text("body {color: black}")
        (self.root / "index.html").write_text(
            '<link rel="canonical" href="https://ed2.readthedocs.io/en/latest/">'
            '<a href="next/#ok">next</a><script src="assets/script.js"></script>')
        (self.root / "assets/script.js").write_text("void 0;")
        (self.root / "next/index.html").write_text('<h1 id="ok">target</h1>')
        (self.root / "404.html").write_text(
            '<link rel="stylesheet" href="/en/latest/assets/style.css">'
            '<a href="/en/latest/next/#ok">next</a>')
        # These cases isolate URL checks; the real site separately exercises
        # the unchanged complete theory/application content contract.
        self.required = patch.object(check_site, "REQUIRED_PAGES", ("index.html",))
        self.required.start()

    def tearDown(self):
        self.required.stop()
        self.directory.cleanup()

    def audit(self):
        return check_site.audit(self.root)

    def test_relative_and_absolute_publication_prefix_links(self):
        result = self.audit()
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["publication_path_prefix"], "/en/latest/")
        self.assertEqual(result["internal_references_checked"], 4)

    def test_missing_internal_stylesheet_fails(self):
        (self.root / "assets/style.css").unlink()
        result = self.audit()
        self.assertEqual(result["status"], "FAIL")
        self.assertTrue(any("style.css" in e for e in result["errors"]))

    def test_missing_fragment_fails_even_when_page_exists(self):
        (self.root / "next/index.html").write_text('<h1 id="renamed">target</h1>')
        result = self.audit()
        self.assertEqual(result["status"], "FAIL")
        self.assertTrue(any("Missing anchor" in e for e in result["errors"]))

    def test_duplicate_identifier_fails(self):
        (self.root / "next/index.html").write_text('<h1 id="ok">one</h1><h2 id="ok">two</h2>')
        result = self.audit()
        self.assertEqual(result["status"], "FAIL")
        self.assertTrue(any("Duplicate id" in e for e in result["errors"]))

    def test_root_link_outside_publication_prefix_fails(self):
        (self.root / "404.html").write_text('<a href="/next/#ok">wrong prefix</a>')
        result = self.audit()
        self.assertEqual(result["status"], "FAIL")
        self.assertTrue(any("outside publication prefix" in e for e in result["errors"]))

    def test_external_urls_are_explicitly_unchecked(self):
        url = "https://example.invalid/not-inspected"
        (self.root / "404.html").write_text('<a href="{}">external</a>'.format(url))
        result = self.audit()
        self.assertEqual(result["status"], "PASS")
        self.assertIn(url, result["external_references_not_checked"])

    def test_escaped_fragment_is_resolved(self):
        (self.root / "next/index.html").write_text('<h1 id="a b">target</h1>')
        for name in ("index.html", "404.html"):
            path = self.root / name
            path.write_text(path.read_text().replace("#ok", "#a%20b"))
        self.assertEqual(self.audit()["status"], "PASS")


if __name__ == "__main__":
    unittest.main()
