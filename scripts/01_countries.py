"""Build the country crosswalk data/external/countries.csv from the pinned
public files: every name used by the WHR Figure 2.1 files (2020, 2021, 2026)
and by Gallup's Country Data Set Details, mapped to ISO 3166 codes, with the
WHR region (2020-2021 files, three countries assigned by hand) and the World
Bank income group of fiscal year 2026.

Names are matched to ISO codes with pycountry's exact lookup; the names that
it does not resolve, or resolves wrongly, are in OVERRIDE below. Territories
without an ISO code get a code starting with X, as the World Bank does for
Kosovo.

Usage: python3 -I scripts/01_countries.py   (from the repository root)
"""
import sys
from pathlib import Path

import pandas as pd
import pycountry

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from whraudit import gallup  # noqa: E402

RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "external" / "countries.csv"

OVERRIDE = {
    # WHR names
    "Côte d’Ivoire": "CIV", "Ivory Coast": "CIV", "DR Congo": "COD", "Congo (Kinshasa)": "COD",
    "Congo (Brazzaville)": "COG", "Hong Kong SAR of China": "HKG", "Hong Kong S.A.R. of China": "HKG",
    "Kosovo": "XKX", "Lao PDR": "LAO", "Laos": "LAO", "North Cyprus": "XNC",
    "Republic of Korea": "KOR", "South Korea": "KOR", "Somaliland Region": "XSL",
    "Somaliland region": "XSL", "State of Palestine": "PSE", "Palestinian Territories": "PSE",
    "Swaziland": "SWZ", "Taiwan Province of China": "TWN", "Macedonia": "MKD",
    "North Macedonia": "MKD", "Turkey": "TUR", "Türkiye": "TUR", "Russia": "RUS",
    # Gallup names
    "Congo (the Democratic Republic of the)": "COD", "Cote D'Ivoire": "CIV",
    "Hong Kong, S.A.R. of China": "HKG", "Moldova (the Republic of)": "MDA",
    "Nagorno- Karabakh region": "XNK", "Netherlands (Kingdom of the)": "NLD",
    "Northern Cyprus": "XNC", "Swaziland (Eswatini)": "SWZ",
    "West Bank and East Jerusalem": "PSE",
}
# WHR regions of the three 2026 countries absent from the 2020 and 2021 files (protocol, Section 4)
REGION_BY_HAND = {"BLZ": "Latin America and Caribbean", "OMN": "Middle East and North Africa",
                  "SOM": "Sub-Saharan Africa"}


def iso3(name):
    if name in OVERRIDE:
        return OVERRIDE[name]
    try:
        return pycountry.countries.lookup(name).alpha_3
    except LookupError:
        return None


def iso2(code):
    c = pycountry.countries.get(alpha_3=code)
    return c.alpha_2 if c else {"XKX": "XK"}.get(code)


def main():
    w26 = pd.read_excel(RAW / "whr" / "WHR26_Data_Figure_2.1.xlsx")
    whr_names = sorted(w26.iloc[:, 2].unique())
    reg = []
    for f in ["WHR20_Data_Figure_2.1.xls", "WHR21_Data_Figure_2.1.xls"]:
        r = pd.read_excel(RAW / "whr" / f).iloc[:, :2]
        r.columns = ["name", "region"]
        reg.append(r)
    reg = pd.concat(reg).drop_duplicates()
    g = gallup.mode_table(RAW / "gallup" / "World_Poll_Dataset_Details_022026.pdf",
                          cache=ROOT / "data" / "derived" / "gallup_modes_raw.csv")
    gallup_names = sorted({gallup.clean_name(n) for n in g.gallup_country})

    rows = {}
    for n in whr_names:
        code = iso3(n)
        if code is None:
            raise SystemExit(f"no code for WHR name {n!r}")
        rows.setdefault(code, {"iso3": code, "whr_names": [], "gallup_names": []})["whr_names"].append(n)
    for n in gallup_names:
        code = iso3(n)
        if code is None:
            raise SystemExit(f"no code for Gallup name {n!r}")
        rows.setdefault(code, {"iso3": code, "whr_names": [], "gallup_names": []})["gallup_names"].append(n)

    reg["iso3"] = [iso3(n) for n in reg.name]
    missing = reg[reg.iso3.isna()]
    if len(missing):
        raise SystemExit(f"no code for region names {missing.name.tolist()}")
    region = reg.drop_duplicates("iso3").set_index("iso3").region.to_dict()
    clash = reg.groupby("iso3").region.nunique()
    if (clash > 1).any():
        raise SystemExit(f"regions differ between 2020 and 2021 for {clash[clash > 1].index.tolist()}")
    region.update(REGION_BY_HAND)

    wb = pd.read_excel(RAW / "worldbank" / "OGHIST.xlsx", sheet_name="Country Analytical History", header=None)
    fy = list(wb.iloc[4])
    col = fy.index("FY26")
    inc = {r[0]: r[col] for r in wb.iloc[6:].itertuples(index=False) if isinstance(r[0], str)}

    latest = set(w26[w26.iloc[:, 0] == 2025].iloc[:, 2])
    out = []
    for code, r in sorted(rows.items()):
        now = [n for n in r["whr_names"] if n in latest]
        out.append({"iso3": code, "iso2": iso2(code),
                    "whr_name": now[0] if now else (r["whr_names"][-1] if r["whr_names"] else ""),
                    "whr_names": ";".join(r["whr_names"]), "gallup_names": ";".join(r["gallup_names"]),
                    "region": region.get(code, ""), "income_fy2026": inc.get(code, "")})
    out = pd.DataFrame(out)
    out["in_whr2026"] = out.whr_names.apply(lambda s: any(n in latest for n in s.split(";") if n))
    for c in ["region"]:
        miss = out[out.in_whr2026 & (out[c] == "")]
        if len(miss):
            raise SystemExit(f"WHR 2026 countries without {c}: {miss.whr_name.tolist()}")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, index=False)
    print(f"{len(out)} codes, {out.in_whr2026.sum()} in WHR 2026; written to {OUT.relative_to(ROOT)}")
    print("WHR 2026 countries without a Gallup name:", out[out.in_whr2026 & (out.gallup_names == "")].whr_name.tolist())
    print("WHR 2026 countries without income group:",
          out[out.in_whr2026 & ~out.income_fy2026.isin(["L", "LM", "UM", "H"])].whr_name.tolist())


if __name__ == "__main__":
    main()
