"""Step 4. Decisions of H1-H5 (protocol, Section 7) from the outputs of
steps 1 and 2.
  python3 -I scripts/40_hypotheses.py --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

from whraudit.cli import parser  # noqa: E402
from whraudit import pipeline

if __name__ == "__main__":
    a = parser(__doc__).parse_args()
    pipeline.hypotheses_run(a.out)
