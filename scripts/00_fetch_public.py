"""Download every public source of the study into data/raw/ and check it.

Run from the repository root:
    python3 scripts/00_fetch_public.py            # fetch what is missing, then check
    python3 scripts/00_fetch_public.py --force    # fetch everything again
    python3 scripts/00_fetch_public.py --check    # only compare with data/pins.sha256

Every file is written atomically and hashed (SHA-256). data/raw/MANIFEST.sha256 lists
the files on disk; data/pins.sha256 (tracked) holds the hashes of the files used by
the study, and the check reports any file that differs from its pin, since providers
do update files (the WHR 2025 data are already at "v3").

Sources that need registration or a licence (GFS wave 3, ESS, EVS/WVS, Gallup World
Poll microdata, the WHR country-year panel) are not fetched here; see DATA.md.
"""
import argparse
import hashlib
import os
import sys
import time
import urllib.request

UA = {"User-Agent": "Mozilla/5.0 (compatible; whr_audit-fetch/0.1)"}
WHR = "https://files.worldhappiness.report/"
FRED = "https://fred.stlouisfed.org/graph/fredgraph.csv?id="
ALFRED = "https://alfred.stlouisfed.org/graph/alfredgraph.csv?vintage_date=2025-10-01&id="
IMF = "https://www.imf.org/external/datamapper/api/v1/"

SOURCES = [
    # World Happiness Report: data for Figure 2.1, statistical appendices, reports
    ("whr/WHR26_Data_Figure_2.1.xlsx", WHR + "WHR26_Data_Figure_2.1.xlsx"),
    ("whr/WHR26_Statistical_Appendix.pdf", WHR + "WHR26_Statistical_Appendix.pdf"),
    ("whr/WHR26.pdf", WHR + "WHR26.pdf"),
    ("whr/WHR25_Data_Figure_2.1v3.xlsx", WHR + "WHR25_Data_Figure_2.1v3.xlsx"),
    ("whr/WHR25_Ch02_Appendix_B.pdf", WHR + "WHR25_Ch02_Appendix_B.pdf"),
    ("whr/WHR25.pdf", WHR + "WHR25.pdf"),
    ("whr/WHR24_Data_Figure_2.1.xls", WHR + "WHR24_Data_Figure_2.1.xls"),
    ("whr/WHR24_Statistical_Appendix.pdf", WHR + "WHR24_Statistical_Appendix.pdf"),
    ("whr/WHR24.pdf", WHR + "WHR24.pdf"),
    ("whr/WHR23_Data_Figure_2.1.xls", WHR + "WHR23_Data_Figure_2.1.xls"),
    ("whr/WHR23_Statistical_Appendix.pdf", WHR + "WHR23_Statistical_Appendix.pdf"),
    ("whr/WHR23.pdf", WHR + "WHR23.pdf"),
    ("whr/WHR22_Data_Figure_2.1.xls", WHR + "WHR22_Data_Figure_2.1.xls"),
    ("whr/WHR22_Statistical_Appendix.pdf", WHR + "WHR22_Statistical_Appendix.pdf"),
    ("whr/WHR22.pdf", WHR + "WHR22.pdf"),
    ("whr/WHR21_Data_Figure_2.1.xls", WHR + "WHR21_Data_Figure_2.1.xls"),
    ("whr/WHR21_Statistical_Appendix_01.pdf", WHR + "WHR21_Statistical_Appendix_01.pdf"),
    ("whr/WHR21.pdf", WHR + "WHR21.pdf"),
    ("whr/WHR20_Data_Figure_2.1.xls", WHR + "WHR20_Data_Figure_2.1.xls"),
    ("whr/WHR20_Statistical_Appendix_01.pdf", WHR + "WHR20_Statistical_Appendix_01.pdf"),
    ("whr/WHR20.pdf", WHR + "WHR20.pdf"),
    # Gallup World Poll: interview mode by country and year
    ("gallup/World_Poll_Dataset_Details_022026.pdf",
     "https://www.gallup.com/file/services/177797/World_Poll_Dataset_Details_022026.pdf"),
    # Global Flourishing Study, open waves 1 and 2 (non-sensitive, global)
    ("gfs/gfs_all_countries_wave2.csv", "https://osf.io/download/vrejf/"),
    ("gfs/GFS_codebook_wave2.pdf", "https://osf.io/download/285w7/"),
    # World Bank income classifications by fiscal year (column FY26 is used), updated each July
    ("worldbank/OGHIST.xlsx", "https://ddh-openapi.worldbank.org/resources/DR0095334/download"),
] + [
    # Penn World Table 11.0 through FRED, and the 10.01 vintage through ALFRED
    ("pwt/%s.csv" % s, FRED + s) for s in (
        "RGDPESVEA666NRUG", "RGDPESYEA666NRUG", "RGDPESFIA666NRUG", "RGDPNAVEA666NRUG",
        "POPTTLVEA148NRUG", "POPTTLYEA148NRUG", "POPTTLFIA148NRUG", "PLGDPOVEA670NRUG")
] + [
    ("pwt/%s_v10.csv" % s, ALFRED + s) for s in ("RGDPESVEA666NRUG", "POPTTLVEA148NRUG")
] + [
    # IMF World Economic Outlook (vintage served by the DataMapper on the download date)
    ("imf/%s_VEN.json" % i, IMF + "%s/VEN" % i) for i in ("PPPPC", "NGDP_RPCH", "LP")
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url, dest, tries=3):
    tmp = dest + ".part"
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r, \
                    open(tmp, "wb") as f:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    f.write(chunk)
            os.replace(tmp, dest)
            return
        except Exception as e:  # network errors: retry, then stop with the reason
            if attempt == tries:
                if os.path.exists(tmp):
                    os.remove(tmp)
                raise SystemExit("failed: %s (%s)" % (url, e))
            time.sleep(5 * attempt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    root = os.path.join("data", "raw")
    if not a.check:
        for rel, url in SOURCES:
            dest = os.path.join(root, rel)
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            if a.force or not os.path.exists(dest):
                print("fetch", rel)
                fetch(url, dest)
    lines = []
    for rel, _ in SOURCES:
        dest = os.path.join(root, rel)
        if os.path.exists(dest):
            lines.append("%s  %s" % (sha256(dest), rel))
        else:
            print("missing", rel)
    with open(os.path.join(root, "MANIFEST.sha256"), "w") as f:
        f.write("\n".join(sorted(lines, key=lambda s: s.split("  ")[1])) + "\n")
    pins = {}
    if os.path.exists(os.path.join("data", "pins.sha256")):
        with open(os.path.join("data", "pins.sha256")) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    h, rel = line.split()
                    pins[rel] = h
    differs = 0
    for line in lines:
        h, rel = line.split("  ")
        if rel in pins and pins[rel] != h:
            differs += 1
            print("DIFFERS from pin:", rel)
        elif rel not in pins:
            print("no pin:", rel)
    print("%d files, %d differ from their pins" % (len(lines), differs))
    sys.exit(1 if differs else 0)


if __name__ == "__main__":
    main()
