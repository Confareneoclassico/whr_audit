"""Descriptive companion (protocol, Section 5.1): the country that sets each
anchor in editions 2020-2026 and its distance from the next country. Public
data only.
  python3 -I scripts/05_anchors.py --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

from whraudit.cli import parser  # noqa: E402
from whraudit import anchors

if __name__ == "__main__":
    a = parser(__doc__).parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    anchors.anchors_by_edition().to_csv(a.out / "anchors.csv", index=False)
