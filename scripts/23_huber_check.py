"""Step 2b. Huber fits of the main experiment that reach the iteration limit
(protocol, Section 8: non-convergence is reported): over every run of the
design at the run's N, the fits of X11 that had not met their tolerance after
the 50 iterations of experiment.huber, and what completing them would change
in the outputs. Nothing in the run changes. Writes experiment/huber_check.json.
  python3 -I scripts/23_huber_check.py --out <output folder>
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

from whraudit import pipeline  # noqa: E402
from whraudit.cli import parser  # noqa: E402

if __name__ == "__main__":
    a = parser(__doc__).parse_args()
    print(json.dumps(pipeline.huber_check(a.out), indent=1))
