"""Step 6. Tables, figures, the paper and its Supplementary Material, from
the output folder (reporting only: nothing is estimated). Writes
<paper>/tables/*.tex, <paper>/figures/*.pdf, <paper>/facts.tex (the numbers
quoted in the text), copies of the templates paper/manuscript.tex (the paper)
and paper/supplement.tex (its Supplementary Material, a separate document), of
their shared paper/preamble.tex and of paper/references.bib, and, given
--text, the parts of the text that state findings (abstract.tex, results.tex,
discussion.tex, conclusions.tex) under <paper>/text/. It reports the tables
and figures that neither document reads, or that they read twice, and
compiles both with latexmk when asked (manuscript.pdf, supplement.pdf). The
edition sets the identity that the paper carries and its layout: named (the
default, with line numbers), anonymous (for anonymous review: no author, no
acknowledgements, the study's own deposits cited without their addresses) or
preprint (named, without line numbers). The paper folder and the text hold
results from GFS wave 3, so they stay on the author's computer like the
output folder.
  python3 -I scripts/50_results.py --out <output folder> --paper <folder> [--beyond <folder>] [--text <folder>]
                                   [--edition named|anonymous|preprint] [--compile]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import argparse  # noqa: E402

from whraudit import results  # noqa: E402

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path, help="output folder of the analysis")
    p.add_argument("--paper", required=True, type=Path, help="folder for the paper")
    p.add_argument("--beyond", type=Path, help="folder of the exploratory runs beyond the cap (scripts/60), if any")
    p.add_argument("--text", type=Path, help="folder of the parts of the text that state findings, if any")
    p.add_argument("--edition", choices=sorted(results.EDITIONS), default="named", help="identity and layout of the paper")
    p.add_argument("--compile", action="store_true", help="compile manuscript.tex and supplement.tex with latexmk")
    a = p.parse_args()
    for f in results.write(a.out, a.paper, a.beyond, a.text, a.edition):
        print(f)
    missing, twice = results.placement(a.paper)
    if missing:
        print("not in the paper:", ", ".join(missing))
    if twice:
        print("in the paper more than once:", ", ".join(twice))
    if a.compile:
        for f in results.compile_paper(a.paper):
            print(f.name)
