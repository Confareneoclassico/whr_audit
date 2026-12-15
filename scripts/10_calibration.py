"""Step 1. Calibration of X2-X3 (tau), X6 (mode effects) and X7 (question
offsets), protocol Section 5.2, and the country estimates of H1-H3.

Reads GFS waves 1-3 and ESS round 11, so it runs on the author's computer:
  python3 -I scripts/10_calibration.py --gfs <gfs_all_countries_Y1_Y2_Y3.csv> \\
      --ess <folder of the ESS archives> --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

from whraudit.cli import parser, read_ess, read_gfs
from whraudit import pipeline

if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--gfs", required=True, type=Path)
    p.add_argument("--ess", required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    gfs = read_gfs(a.gfs, (1, 2, 3), a, a.out)
    ess = read_ess(a.ess, a, a.out, samples={pipeline.ESS_CALIBRATION_SAMPLE})
    pipeline.calibrate(a.out, gfs, ess)
