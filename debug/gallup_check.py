"""Debugging pass of 19 December 2026: a spot check of the table that
whraudit.gallup parsed from Gallup's Country Data Set Details
(data/derived/gallup_modes_raw.csv), against the text of the document read
with another PDF library (pypdfium2 instead of pdfplumber).

For a random sample of rows it checks that the cited page carries the
country, the year and the number of interviews, and that the mode families
assigned agree with the mode text; for every row it checks that the
interviews by mode add up to the total where the parser marked the row ok.

    python3 -I debug/gallup_check.py --pdf <World_Poll_Dataset_Details_022026.pdf> [--rows 40] [--seed 1]
"""
import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

import pandas as pd


def families(text):
    t = text.lower()
    out = set()
    if re.search(r"face|in-person|capi", t):
        out.add("f2f")
    if re.search(r"phone|landline|mobile|cati", t):
        out.add("tel")
    if re.search(r"web|online|cawi", t):
        out.add("web")
    return out


def check(pdf_path, rows=40, seed=1):
    import pypdfium2 as pdfium
    g = pd.read_csv(ROOT / "data" / "derived" / "gallup_modes_raw.csv")
    pdf = pdfium.PdfDocument(str(pdf_path))
    text = {}

    def page_text(p):
        if p not in text:
            text[p] = re.sub(r"\s+", " ", pdf[int(p) - 1].get_textpage().get_text_range())
        return text[p]
    ok = g[g.status == "ok"]
    sums = (ok[["f2f", "tel", "web"]].sum(axis=1) - ok.total).abs()
    sample = ok.sample(rows, random_state=seed)
    out = []
    for r in sample.itertuples():
        t = page_text(r.page)
        name = re.sub(r"\s*\((Qtr \d|\d+(\.\d+)?)\)\s*$", "", r.gallup_country).strip()
        modes = {m for m in ("f2f", "tel", "web") if getattr(r, m) > 0}
        out.append({"country": r.gallup_country, "year": r.year, "page": r.page,
                    "country on page": name in t, "year on page": str(r.year) in t,
                    "total on page": f"{r.total:,}" in t or str(r.total) in t,
                    "modes agree": modes == families(r.mode_text) if len(families(r.mode_text)) == 1 else None})
    return pd.DataFrame(out), int((sums > 0).sum()), len(ok)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pdf", required=True, type=Path)
    p.add_argument("--rows", type=int, default=40)
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()
    t, bad_sums, n_ok = check(a.pdf, a.rows, a.seed)
    print(f"rows marked ok whose modes do not add up to the total: {bad_sums} of {n_ok}")
    cols = ["country on page", "year on page", "total on page", "modes agree"]
    print({c: f"{int((t[c] == True).sum())} of {int(t[c].notna().sum())}" for c in cols})
    print(t[~t[cols[:3]].all(axis=1) | (t["modes agree"] == False)].to_string(index=False))
    sys.exit(0)
