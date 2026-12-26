#!/usr/bin/env python3
"""Tools for repo subcategories of Fortran-code-on-GitHub.

README.md stays the single source of truth for categories and entry text.
Subcategories live in two CSV files:

  subcategory_list.csv  category,subcategory   -- allowed subcategories
  subcategories.csv     url,subcategory        -- one row per repo URL

A repo URL may appear only once in subcategories.csv, so a repo can have
at most one subcategory. The category is not stored: it is read from the
README heading the entry sits under.

Usage:
  python subcategories.py check                 report problems
  python subcategories.py todo  CATEGORY        list entries lacking a subcategory
  python subcategories.py generate [CATEGORY]   write subcategories/<category>.md
  python subcategories.py counts                entries per category/subcategory
"""
import csv
import os
import re
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
README = os.path.join(HERE, "README.md")
LIST_CSV = os.path.join(HERE, "subcategory_list.csv")
ASSIGN_CSV = os.path.join(HERE, "subcategories.csv")
OUT_DIR = os.path.join(HERE, "subcategories")
OTHER = "Other"  # heading for entries with no subcategory yet

ENTRY_RE = re.compile(r"^\[(?P<name>.*?)\]\((?P<url>[^)\s]+)\)")


def norm_url(url):
    """Normalize a repo URL for matching: lowercase, no trailing slash or .git."""
    url = url.strip().rstrip("/")
    if url.endswith(".git"):
        url = url[:-4]
    return url.lower()


def parse_readme(path=README):
    """Return list of dicts with category, name, url, text (full paragraph), line."""
    entries = []
    category = None
    cur = None
    with open(path, encoding="utf-8") as f:
        lines = f.read().splitlines()
    for i, line in enumerate(lines, 1):
        if line.startswith("## "):
            category = line[3:].strip()
            cur = None
            continue
        if not line.strip():
            cur = None
            continue
        m = ENTRY_RE.match(line)
        if m and category:
            cur = dict(category=category, name=m["name"], url=m["url"],
                       text=line, line=i)
            entries.append(cur)
        elif cur is not None:  # continuation line of the same paragraph
            cur["text"] += "\n" + line
    return entries


def read_list():
    allowed = defaultdict(list)  # category -> ordered subcategories
    if os.path.exists(LIST_CSV):
        with open(LIST_CSV, encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                allowed[row["category"].strip()].append(row["subcategory"].strip())
    return allowed


def read_assign():
    rows = []
    if os.path.exists(ASSIGN_CSV):
        with open(ASSIGN_CSV, encoding="utf-8", newline="") as f:
            for n, row in enumerate(csv.DictReader(f), 2):
                rows.append((n, row["url"].strip(), row["subcategory"].strip()))
    return rows


def slug(category):
    return re.sub(r"[^a-z0-9]+", "_", category.lower()).strip("_")


def check():
    entries = parse_readme()
    allowed = read_list()
    assign = read_assign()
    problems = 0

    def report(msg):
        nonlocal problems
        problems += 1
        print(msg)

    readme_cats = {e["category"] for e in entries}
    by_url = defaultdict(list)
    for e in entries:
        by_url[norm_url(e["url"])].append(e)

    for cat, subs in allowed.items():
        if cat not in readme_cats:
            report(f"subcategory_list.csv: category not in README: {cat!r}")
        for s, k in Counter(subs).items():
            if k > 1:
                report(f"subcategory_list.csv: {cat!r} lists {s!r} {k} times")

    for url, es in by_url.items():
        cats = sorted({e["category"] for e in es})
        if len(es) > 1:
            where = ", ".join(f"{e['category']} (line {e['line']})" for e in es)
            report(f"README: {es[0]['url']} listed {len(es)} times: {where}")

    seen = {}
    for n, url, sub in assign:
        key = norm_url(url)
        if key in seen:
            report(f"subcategories.csv:{n}: {url} already assigned on line {seen[key]}")
            continue
        seen[key] = n
        es = by_url.get(key)
        if not es:
            report(f"subcategories.csv:{n}: {url} not found in README")
            continue
        cats = {e["category"] for e in es}
        if not any(sub in allowed.get(c, []) for c in cats):
            report(f"subcategories.csv:{n}: {sub!r} is not an allowed subcategory "
                   f"of {' / '.join(sorted(cats))}")

    for cat in allowed:
        missing = [e for e in entries if e["category"] == cat
                   and norm_url(e["url"]) not in seen]
        if missing:
            report(f"{cat}: {len(missing)} entries without a subcategory "
                   f"(run: python subcategories.py todo \"{cat}\")")

    print(f"{problems} problem(s)" if problems else "OK")
    return 1 if problems else 0


def todo(category):
    seen = {norm_url(u) for _, u, _ in read_assign()}
    for e in parse_readme():
        if e["category"] == category and norm_url(e["url"]) not in seen:
            print(f"{e['url']}\t{' '.join(e['text'].split())[:220]}")


def subcategory_of():
    return {norm_url(u): s for _, u, s in read_assign()}


def generate(only=None):
    entries = parse_readme()
    allowed = read_list()
    sub_of = subcategory_of()
    os.makedirs(OUT_DIR, exist_ok=True)
    for cat, subs in allowed.items():
        if only and cat != only:
            continue
        groups = defaultdict(list)
        for e in entries:
            if e["category"] != cat:
                continue
            s = sub_of.get(norm_url(e["url"]))
            groups[s if s in subs else OTHER].append(e)
        order = [s for s in subs if s != OTHER] + [OTHER]
        out = [f"## {cat}", ""]
        out += [f"* [{s}](#{re.sub(r'[^a-z0-9 -]', '', s.lower()).replace(' ', '-')})"
                f" ({len(groups[s])})" for s in order if groups[s]]
        for s in order:
            if not groups[s]:
                continue
            out += ["", f"### {s}", ""]
            for e in sorted(groups[s], key=lambda e: e["name"].lower()):
                out += [e["text"], ""]
        path = os.path.join(OUT_DIR, slug(cat) + ".md")
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(out).rstrip() + "\n")
        print(f"wrote {path}")


def counts():
    entries = parse_readme()
    sub_of = subcategory_of()
    tally = defaultdict(Counter)
    for e in entries:
        tally[e["category"]][sub_of.get(norm_url(e["url"]), "(none)")] += 1
    for cat in sorted(tally, key=lambda c: -sum(tally[c].values())):
        print(f"{sum(tally[cat].values()):5d}  {cat}")
        if set(tally[cat]) != {"(none)"}:
            for s, k in tally[cat].most_common():
                print(f"{k:11d}  {s}")


def main(argv):
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if len(argv) < 2:
        print(__doc__)
        return 2
    cmd, args = argv[1], argv[2:]
    if cmd == "check":
        return check()
    if cmd == "todo" and len(args) == 1:
        todo(args[0])
        return 0
    if cmd == "generate":
        generate(args[0] if args else None)
        return 0
    if cmd == "counts":
        counts()
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
