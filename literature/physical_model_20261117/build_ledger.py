"""Merge the five agent ledgers into reading_ledger.json and build references.bib from DOIs.

BibTeX entries are fetched from doi.org content negotiation (Crossref/DataCite metadata).
DOIs that fail to resolve are listed in bib_failures.json, not guessed.
"""
from __future__ import annotations

import glob
import json
import pathlib
import re
import time
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent


def norm_doi(s):
    s = (s or "").strip()
    s = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:)", "", s, flags=re.I).strip()
    return s if s.startswith("10.") else ""


def main():
    recs = []
    for f in sorted(glob.glob(str(HERE / "agent*_*.json"))):
        for r in json.load(open(f, encoding="utf-8")):
            r["agent_file"] = pathlib.Path(f).name
            r["doi_norm"] = norm_doi(r.get("doi"))
            recs.append(r)
    (HERE / "reading_ledger.json").write_text(json.dumps(recs, indent=1, ensure_ascii=False), encoding="utf-8")
    dois = sorted({r["doi_norm"].lower() for r in recs if r["doi_norm"]})
    bib, fails = [], []
    for d in dois:
        req = urllib.request.Request("https://doi.org/" + d, headers={"Accept": "application/x-bibtex",
                                                                      "User-Agent": "literature-ledger/0.1"})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                txt = resp.read().decode("utf-8", "replace").strip()
            if txt.startswith("@"):
                bib.append(txt)
            else:
                fails.append({"doi": d, "reason": "non-bibtex response"})
        except Exception as e:  # noqa: BLE001
            fails.append({"doi": d, "reason": repr(e)[:200]})
        time.sleep(0.2)
    (HERE / "references.bib").write_text("\n\n".join(bib) + "\n", encoding="utf-8")
    (HERE / "bib_failures.json").write_text(json.dumps(fails, indent=1), encoding="utf-8")
    from collections import Counter
    print(json.dumps({"records": len(recs), "by_confidence": Counter(r.get("confidence") for r in recs),
                      "unique_dois": len(dois), "bib_entries": len(bib), "bib_failures": len(fails)}, indent=1,
                     default=dict))


if __name__ == "__main__":
    main()
