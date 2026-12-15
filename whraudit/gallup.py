"""Interview mode and sample size by country and year, read from Gallup's
Country Data Set Details (February 2026), the public PDF pinned in
data/pins.sha256.

The PDF is a table whose multi-line cells are centred vertically on the row
that carries the data collection year. Words are therefore assigned to the
nearest such row, column by column, using the column positions of the table,
which are the same on every page.

A row of the result is one country-year with the total number of interviews
and the number of interviews by mode (face-to-face, telephone, web). Mixed-mode
years (for instance the web subsamples of 2023) list their subsamples as
"Phone: 800", "Web: 210", "Total: 1,011"; single-mode years give one number
and the mode in the mode column.
"""
import re
from pathlib import Path

import pandas as pd

# column boundaries (x0 of the words, in PDF points), identical on all pages
COLUMNS = [("year", 0, 110), ("country", 110, 170), ("date", 170, 275),
           ("interviews", 275, 325), ("deff", 325, 375), ("moe", 375, 420),
           ("mode", 420, 505), ("languages", 505, 570), ("oversample", 570, 605),
           ("exclusions", 605, 10_000)]
YEAR = re.compile(r"^(\d{4})(-(\d{4}))?$")
HEADER_WORDS = {"Year", "Interviews", "Effecta", "Errorb", "Interviewing", "Samplec",
                "representative", "otherwise)", "Languages"}
LABEL = re.compile(r"(Phone|Telephone|Web|Online|F2F|Face-to-Face|CAPI|Total)\s*:\s*([\d,]+)", re.I)


def _column(x0):
    for name, lo, hi in COLUMNS:
        if lo <= x0 < hi:
            return name
    return None


def _lines(words):
    """Join words into text lines, top to bottom, left to right."""
    out = {}
    for w in sorted(words, key=lambda w: (round(w["top"], 0), w["x0"])):
        out.setdefault(round(w["top"], 0), []).append(w["text"])
    return [" ".join(v) for _, v in sorted(out.items())]


def read_records(pdf_path):
    """One record per row of the table, with the raw text of each column."""
    import pdfplumber
    records = []
    with pdfplumber.open(pdf_path) as pdf:
        for pno, page in enumerate(pdf.pages, start=1):
            words = page.extract_words()
            head = [w["top"] for w in words if w["text"] in HEADER_WORDS and w["top"] < 240]
            top_min = max(head) + 1 if head else 0
            words = [w for w in words if top_min < w["top"] < page.height - 30]
            anchors = [w for w in words if w["x0"] < 110 and YEAR.match(w["text"])]
            if not anchors:
                continue
            cells = [{c[0]: [] for c in COLUMNS} for _ in anchors]
            for w in words:
                col = _column(w["x0"])
                if col is None or (col == "year" and w in anchors):
                    continue
                k = min(range(len(anchors)), key=lambda i: abs(anchors[i]["top"] - w["top"]))
                cells[k][col].append(w)
            for a, c in zip(anchors, cells):
                rec = {"page": pno, "year_text": a["text"]}
                for name, _, _ in COLUMNS[1:]:
                    rec[name] = " | ".join(_lines(c[name]))
                records.append(rec)
    return pd.DataFrame(records)


def _number(s):
    return int(s.replace(",", ""))


def classify(mode_text):
    """Mode family of a single-mode cell: f2f, tel or web (None if unknown)."""
    t = mode_text.lower()
    fams = []
    if "face" in t or "in-person" in t or "capi" in t:
        fams.append("f2f")
    if "phone" in t or "landline" in t or "mobile" in t or "cati" in t:
        fams.append("tel")
    if "web" in t or "online" in t or "cawi" in t:
        fams.append("web")
    return fams


def parse_counts(rec):
    """Interviews by mode for one record: dict with total, f2f, tel, web."""
    text = rec["interviews"]
    labels = LABEL.findall(text)
    fams = classify(rec["mode"])
    out = {"total": None, "f2f": 0, "tel": 0, "web": 0, "status": "ok"}
    if labels:
        for lab, num in labels:
            n = _number(num)
            lab = lab.lower()
            if lab == "total":
                out["total"] = n
            elif lab in ("phone", "telephone"):
                out["tel"] += n
            elif lab in ("web", "online"):
                out["web"] += n
            else:
                out["f2f"] += n
        parts = out["f2f"] + out["tel"] + out["web"]
        if out["total"] is None:
            out["total"] = parts
        elif out["total"] != parts:
            out["status"] = "subsamples do not add up"
        return out
    nums = re.findall(r"\d{1,3}(?:,\d{3})+|\d+", text)
    if not nums:
        out["status"] = "interviews unreadable"
        return out
    if len(nums) > 1:
        # two numbers in the cell: the record's own number is on its last line
        out["status"] = "two numbers, last taken"
    n = _number(nums[-1])
    out["total"] = n
    if len(fams) == 1:
        out[fams[0]] = n
    elif fams:
        # mixed mode with no subsample sizes: split equally among the listed modes
        for f in fams:
            out[f] = n / len(fams)
        out["status"] = "mixed mode without subsamples, split equally"
    else:
        out["status"] = "mode unclassified"
    return out


def mode_table(pdf_path, cache=None):
    """Country-year table of interviews by mode. Years are the calendar years
    of the Gallup World Poll; the 2005-2006 wave is coded 2006."""
    if cache is not None and Path(cache).exists():
        return pd.read_csv(cache)
    raw = read_records(pdf_path)
    rows = []
    for rec in raw.to_dict("records"):
        m = YEAR.match(rec["year_text"])
        year = int(m.group(3) or m.group(1))
        name = rec["country"].replace(" | ", " ").strip()
        counts = parse_counts(rec)
        rows.append({"gallup_country": name, "year": year, **counts,
                     "mode_text": rec["mode"], "interviews_text": rec["interviews"],
                     "page": rec["page"]})
    out = pd.DataFrame(rows)
    if cache is not None:
        Path(cache).parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(cache, index=False)
    return out


def clean_name(name):
    """Drop the survey markers that some names carry, e.g. 'Germany (6.2)'."""
    return re.sub(r"\s*\((Qtr \d|\d+(\.\d+)?)\)\s*$", "", str(name)).strip()


def country_years(table, crosswalk):
    """Interviews by mode for each ISO3 code and year. A country-year with
    several surveys (quarterly in 2011, three waves in China in 2012) adds
    them up."""
    t = table.copy()
    t["name"] = t.gallup_country.map(clean_name)
    codes = {}
    for r in crosswalk.itertuples():
        for n in str(r.gallup_names).split(";"):
            if n:
                codes[n] = r.iso3
    t["iso3"] = t.name.map(codes)
    if t.iso3.isna().any():
        raise ValueError(f"Gallup names without a code: {sorted(t.name[t.iso3.isna()].unique())}")
    flags = t.status.where(t.status != "ok", "")
    t = t.assign(flag=flags)
    out = t.groupby(["iso3", "year"]).agg(
        total=("total", "sum"), f2f=("f2f", "sum"), tel=("tel", "sum"), web=("web", "sum"),
        surveys=("total", "size"),
        notes=("flag", lambda s: ";".join(sorted({x for x in s if x}))))
    return out.reset_index()


def window(cy, years):
    """Interviews and mode shares of each country over a window of years.
    Shares are taken over the interviews whose mode is known; dominant is the
    mode with the most interviews."""
    w = cy[cy.year.isin(list(years))].groupby("iso3")[["total", "f2f", "tel", "web"]].sum()
    known = w[["f2f", "tel", "web"]].sum(axis=1)
    for m in ["f2f", "tel", "web"]:
        w["p_" + m] = w[m] / known.where(known > 0)
    w["n"] = w.total
    w["dominant"] = w[["f2f", "tel", "web"]].idxmax(axis=1).where(known > 0)
    return w
