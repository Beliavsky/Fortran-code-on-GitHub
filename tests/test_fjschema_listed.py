"""fJSchema stays listed under File I/O / JSON (issue 183)."""
import csv
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
URL = "https://github.com/nncarlson/fjschema"


class TestFjschemaListed(unittest.TestCase):
    def test_readme_file_io_entry(self):
        text = (ROOT / "README.md").read_text(encoding="utf-8")
        section = text.split("## File I/O", 1)[1].split("\n## ", 1)[0]
        self.assertIn(URL, section)

    def test_subcategory_is_json(self):
        with (ROOT / "subcategories.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        matches = [row for row in rows if row["url"].rstrip("/") == URL]
        self.assertEqual(matches, [{"url": URL, "subcategory": "JSON"}])

    def test_generated_json_section(self):
        page = (ROOT / "subcategories" / "file_i_o.md").read_text(encoding="utf-8")
        json_part = page.split("### JSON", 1)[1].split("\n### ", 1)[0]
        self.assertIn(URL, json_part)


if __name__ == "__main__":
    unittest.main()
