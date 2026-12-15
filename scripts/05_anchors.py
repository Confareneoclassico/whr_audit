"""Descriptive companion (protocol, Section 5.1): the country that sets each
anchor in editions 2020-2026 and its distance from the next country, in
ladder points and, with the coefficients of data/external/table21_editions.csv,
in the factor's units. Public data only.
  python3 -I scripts/05_anchors.py --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import pandas as pd  # noqa: E402

from whraudit.cli import parser  # noqa: E402
from whraudit import anchors, whr

if __name__ == "__main__":
    a = parser(__doc__).parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    coef = whr.EXTERNAL / "table21_editions.csv"           # the coefficients printed in each edition
    coef = pd.read_csv(coef, comment="#") if coef.exists() else None
    anchors.anchors_by_edition(coefficients=coef).to_csv(a.out / "anchors.csv", index=False)
