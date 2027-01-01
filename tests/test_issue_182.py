"""Regression test for issue 182.

Gio137/ode-solvers-fortran is a versioned Fortran 2018 one-step ODE library
and belongs in the Ordinary Differential Equations list.
"""
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
URL = "https://github.com/Gio137/ode-solvers-fortran"


class TestIssue182(unittest.TestCase):
    def test_readme_lists_ode_solvers_fortran(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn(URL, readme)
        self.assertIn("[ode-solvers-fortran](" + URL + ")", readme)

    def test_subcategory_is_assigned(self):
        rows = (ROOT / "subcategories.csv").read_text(encoding="utf-8").splitlines()
        matches = [row for row in rows if row.startswith(URL + ",")]
        self.assertEqual(matches, [URL + ",Other"])

    def test_subcategory_page_lists_it(self):
        page = (ROOT / "subcategories" / "ordinary_differential_equations.md").read_text(
            encoding="utf-8"
        )
        self.assertIn(URL, page)


if __name__ == "__main__":
    unittest.main()
