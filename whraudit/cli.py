"""Shared command-line options of the analysis steps (scripts/), and the
optional overrides of variable names, a JSON file
{"GFS": {...}, "ESS": {...}, "EVS/WVS": {...}}."""
import argparse
import json
from pathlib import Path

from . import microdata, pipeline


def parser(doc):
    p = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path, help="output folder (kept on the author's computer)")
    p.add_argument("--names", type=Path, help="JSON file of variable names that differ from the defaults")
    p.add_argument("--workers", type=int, default=None, help="processes for the given-data indices")
    return p


def names(args):
    return json.loads(args.names.read_text()) if args.names else {}


def read_gfs(path, waves, args, out):
    frame, reports = microdata.read_all([microdata.gfs_source(path, w, names(args).get("GFS")) for w in waves])
    pipeline.write_json(reports, Path(out) / "readers_gfs.json")
    return frame


def read_ess(folder, args, out, samples=None):
    srcs = [s for s in microdata.ess_sources(folder, names(args).get("ESS")) if samples is None or s.sample in samples]
    frame, reports = microdata.read_all(srcs)
    pipeline.write_json(reports, Path(out) / "readers_ess.json")
    return frame


def read_evs_wvs(folder, args, out):
    frame, reports = microdata.read_all([microdata.evs_wvs_source(folder, names(args).get("EVS/WVS"))])
    pipeline.write_json(reports, Path(out) / "readers_evs_wvs.json")
    return frame
