"""Step 2. The main experiment (protocol, Sections 5.1 and 6): runs until the
convergence criteria hold or N = 2^16, then writes the indices, the
uncertainty tables and the inputs of H4 and H5. Needs step 1.
  python3 -I scripts/20_experiment.py --out <output folder> --workers 8
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

from whraudit.cli import parser  # noqa: E402
from whraudit import pipeline

if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--m0", type=int, default=10)
    p.add_argument("--m-max", type=int, default=16)
    a = p.parse_args()
    pipeline.experiment_run(a.out, workers=a.workers, m0=a.m0, m_max=a.m_max)
