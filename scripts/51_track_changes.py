"""Track-changes versions of the paper and of its Supplementary Material
between two builds, each a folder written by scripts/50_results.py
(manuscript.tex and supplement.tex with their preamble, text parts, tables,
facts and figures). Each document of each build is flattened into one file:
the preamble, tables and text parts are inlined and every fact (\\fact{key}
and the \\fact... macros of facts.tex) is replaced by its value, so that
latexdiff marks changed numbers as well as changed words. A build made while
manuscript.tex still held the Supplementary Material is split where the
supplement starts. A figure whose file changed (metadata aside) is shown
twice, the old one crossed out at half size above the new one, as latexdiff's
--graphics-markup=both does. The differences, manuscript_diff.pdf and
supplement_diff.pdf, are compiled in a copy of the new build, whose labels
resolve each document's references to the other.
  python3 -I scripts/51_track_changes.py --old <build> --new <build> --dest <folder> [--latexdiff <script>]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import argparse  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402

from whraudit.latex import expand, flatten, parse_facts  # noqa: E402

DOCUMENTS = ["manuscript", "supplement"]     # the paper and its Supplementary Material


def flat_build(build):
    """{document: flattened text} of a build, for the documents it has. A build
    whose manuscript.tex still held the Supplementary Material, after the line
    \\supplementstart, is split there, the supplement keeping the preamble."""
    build = Path(build)
    keys, macros = parse_facts((build / "facts.tex").read_text())
    docs = {d: expand(flatten(build, (build / f"{d}.tex").read_text()), keys, macros)
            for d in DOCUMENTS if (build / f"{d}.tex").exists()}
    m = None if "supplement" in docs else re.search(r"^\\supplementstart[ \t]*$", docs["manuscript"], re.M)
    if m:                                                       # a build from before the split
        t = docs["manuscript"]
        docs = {"manuscript": t[:m.start()].rstrip() + "\n\n\\end{document}\n",
                "supplement": t[:t.index("\\begin{document}")] + "\\begin{document}\n" + t[m.start():]}
    return docs


def _content(pdf):
    """A figure's bytes without the dates and identifiers that change at every save."""
    return re.sub(rb"/(CreationDate|ModDate) \(D:[^)]*\)|/ID \[<[0-9a-fA-F]*> *<[0-9a-fA-F]*>\]", b"", pdf.read_bytes())


def changed_figures(old, new):
    return sorted(f.name for f in (new / "figures").glob("*")
                  if (old / "figures" / f.name).exists() and _content(old / "figures" / f.name) != _content(f))


def track_changes(old, new, dest, latexdiff="latexdiff", compile_=True):
    """<document>_diff.tex for each document of the new build, compiled unless
    compile_ is false; returns the PDF files (or the .tex files)."""
    old, new, dest = Path(old), Path(new), Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    def ignore(folder, names):        # the build's own outputs but its .aux files, which hold the labels; not its figures
        if Path(folder) != new:
            return []
        return [n for n in names if n.endswith((".log", ".out", ".fls", ".fdb_latexmk", ".bbl", ".blg", ".pdf",
                                                ".synctex.gz"))]
    shutil.copytree(new, dest, ignore=ignore)
    olds, news = flat_build(old), flat_build(new)
    redrawn = changed_figures(old, new)
    if redrawn:
        (dest / "figures_old").mkdir()
    for name in redrawn:                                       # the old figure under its own path, so that both show
        shutil.copy(old / "figures" / name, dest / "figures_old" / name)
    (dest / "redrawn_figures.txt").write_text("\n".join(redrawn) + ("\n" if redrawn else ""))
    made = []
    for doc in [d for d in DOCUMENTS if d in news and d in olds]:
        old_text = olds[doc]
        for name in redrawn:
            stem = re.escape(Path(name).stem)
            old_text = re.sub(r"(\\includegraphics(?:\[[^\]]*\])?\{)figures/(" + stem + r")((?:\.pdf|\.png)?)\}",
                              r"\1figures_old/\2\3}", old_text)
        (dest / f"old_{doc}.tex").write_text(old_text)
        (dest / f"new_{doc}.tex").write_text(news[doc])
        cmd = (["perl", latexdiff] if Path(latexdiff).exists() else [latexdiff]) + [
            "--encoding=utf8", "--math-markup=whole", "--disable-citation-markup", "--graphics-markup=both",
            f"old_{doc}.tex", f"new_{doc}.tex"]
        r = subprocess.run(cmd, cwd=dest, capture_output=True, text=True, check=True)
        (dest / f"{doc}_diff.tex").write_text(r.stdout)
        if compile_:
            subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", f"{doc}_diff.tex"], cwd=dest,
                           capture_output=True, text=True, check=True)
        made.append(dest / f"{doc}_diff.{'pdf' if compile_ else 'tex'}")
    return made


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--old", required=True, type=Path)
    p.add_argument("--new", required=True, type=Path)
    p.add_argument("--dest", required=True, type=Path)
    p.add_argument("--latexdiff", default="latexdiff", help="latexdiff, or the path of its (self-contained) script")
    a = p.parse_args()
    for f in track_changes(a.old, a.new, a.dest, a.latexdiff):
        print(f)
    sys.exit(0)
