"""Step 6. Tables, figures and the results document, from the output folder
(reporting only: nothing is estimated). Writes <paper>/tables/*.tex,
<paper>/figures/*.pdf, <paper>/facts.tex (the numbers quoted in the text) and
<paper>/results.tex (a copy of paper/results.tex), with the manuscript
(paper/manuscript.tex and paper/references.bib), which reads the same tables,
figures and facts, and compiles both documents with latexmk when asked. The paper folder holds results from GFS wave 3, so
it stays on the author's computer like the output folder.
  python3 -I scripts/50_results.py --out <output folder> --paper <folder> [--beyond <folder>] [--compile]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import argparse  # noqa: E402
import subprocess  # noqa: E402

from whraudit import results  # noqa: E402

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path, help="output folder of the analysis")
    p.add_argument("--paper", required=True, type=Path, help="folder for the document")
    p.add_argument("--beyond", type=Path, help="folder of the exploratory runs beyond the cap (scripts/60), if any")
    p.add_argument("--compile", action="store_true", help="compile results.tex with latexmk")
    a = p.parse_args()
    for f in results.write(a.out, a.paper, a.beyond):
        print(f)
    if a.compile:
        for doc in ["results", "manuscript"]:
            if (a.paper / f"{doc}.tex").exists():
                subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", f"{doc}.tex"], cwd=a.paper,
                               check=True, stdout=subprocess.DEVNULL)
                print(f"{doc}.pdf")
