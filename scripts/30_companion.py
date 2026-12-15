"""Step 3. The companion experiment on one dataset (protocol, Section 5.3):
GFS (wave 3), ESS (rounds 9-11), EVS/WVS, or the exploratory pooled run of
GFS waves 1-3.
  python3 -I scripts/30_companion.py --dataset ESS --ess <folder> --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

from whraudit.cli import parser, read_ess, read_evs_wvs, read_gfs
from whraudit import pipeline

if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--dataset", required=True, choices=list(pipeline.COMPANION))
    p.add_argument("--gfs", type=Path)
    p.add_argument("--ess", type=Path)
    p.add_argument("--evs-wvs", type=Path)
    p.add_argument("--m0", type=int, default=10)
    p.add_argument("--m-max", type=int, default=16)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.dataset.startswith("GFS"):
        frame = read_gfs(a.gfs, pipeline.COMPANION[a.dataset]["rounds"], a, a.out)
    elif a.dataset == "ESS":
        frame = read_ess(a.ess, a, a.out)
    else:
        frame = read_evs_wvs(a.evs_wvs, a, a.out)
    pipeline.companion_run(a.dataset, frame, a.out, workers=a.workers, m0=a.m0, m_max=a.m_max)
