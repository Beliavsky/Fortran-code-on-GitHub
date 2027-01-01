"""Regression: University of Miami Wave Model is catalogued once."""
import os
import unittest

from subcategories import norm_url, parse_readme, read_assign

URL = "https://github.com/umwm/umwm"
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class TestUmwmListed(unittest.TestCase):
    def test_readme_lists_umwm_under_earth_science(self):
        hits = [e for e in parse_readme() if norm_url(e["url"]) == norm_url(URL)]
        self.assertEqual(len(hits), 1)
        entry = hits[0]
        self.assertEqual(entry["category"], "Earth Science")
        self.assertIn("UMWM", entry["name"])
        self.assertIn("wave", entry["text"].lower())

    def test_subcategory_is_ocean_waves(self):
        assigned = {norm_url(url): sub for _, url, sub in read_assign()}
        self.assertEqual(assigned.get(norm_url(URL)), "Ocean Waves and Coastal Processes")

    def test_earth_science_page_links_umwm(self):
        path = os.path.join(HERE, "subcategories", "earth_science.md")
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        self.assertIn(URL, text)


if __name__ == "__main__":
    unittest.main()
