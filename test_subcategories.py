#!/usr/bin/env python3
"""Regression checks for README entries and subcategory assignments."""
import subcategories

FTSK = "https://github.com/sebastian-mutz/ftsk"
FTSK_SUB = "Terminal Applications and Interactive Tools"


def ftsk_entry():
    url = subcategories.norm_url(FTSK)
    hits = [e for e in subcategories.parse_readme()
            if subcategories.norm_url(e["url"]) == url]
    assert len(hits) == 1, "FTSK must appear once in README.md"
    return hits[0]


def test_ftsk_listed_in_general_purpose():
    entry = ftsk_entry()
    assert entry["category"] == "General Purpose"
    assert "\n" not in entry["text"], "FTSK README entry must stay on one line"
    assign = {subcategories.norm_url(u): s
              for _, u, s in subcategories.read_assign()}
    assert assign.get(subcategories.norm_url(FTSK)) == FTSK_SUB


def test_subcategory_check_clean():
    assert subcategories.check() == 0


if __name__ == "__main__":
    test_ftsk_listed_in_general_purpose()
    test_subcategory_check_clean()
    print("OK")
