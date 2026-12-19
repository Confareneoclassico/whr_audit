"""Track-changes version of the paper between two builds, each a folder
written by scripts/50_results.py (manuscript.tex with its text parts, tables,
facts and figures). Each build is flattened into one file: the tables and
text parts are inlined and every fact (\\fact{key} and the \\fact... macros of
facts.tex) is replaced by its value, so that latexdiff marks changed numbers
as well as changed words. A figure whose file changed (metadata aside) is shown
twice, the old one crossed out at half size above the new one, as latexdiff's
--graphics-markup=both does. The difference is compiled in a copy of the new
build.
  python3 -I scripts/51_track_changes.py --old <build> --new <build> --dest <folder> [--latexdiff <script>]
"""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path


def braced(s, i):
    """Content of the brace group that opens at s[i], and the index after it."""
    if s[i] != "{":
        raise ValueError(f"no brace group at {i}: {s[i:i + 30]!r}")
    depth, j = 0, i
    while j < len(s):
        c = s[j]
        if c == "\\":
            j += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1
    raise ValueError("unbalanced braces")


def parse_facts(text):
    """{key: value} of \\factdef{key}{value} and {name: value} of
    \\newcommand{\\factName}{value}."""
    keys, macros = {}, {}
    for m in re.finditer(r"\\factdef(?=\{)", text):
        k, i = braced(text, m.end())
        keys[k], _ = braced(text, i)
    for m in re.finditer(r"\\newcommand\{\\(fact[A-Za-z]+)\}(?=\{)", text):
        macros[m.group(1)], _ = braced(text, m.end())
    return keys, macros


def expand(text, keys, macros, rounds=3):
    for _ in range(rounds):
        out, i = [], 0
        for m in re.finditer(r"\\fact(?=\{)", text):
            if m.start() < i:
                continue
            k, j = braced(text, m.end())
            if k not in keys:
                raise KeyError(f"unknown fact {k}")
            out += [text[i:m.start()], keys[k]]
            i = j
        text = "".join(out) + text[i:]
        text = re.sub(r"\\(fact[A-Za-z]+)(?![A-Za-z])",
                      lambda m: macros[m.group(1)] if m.group(1) in macros else m.group(0), text)
    return text


def flatten(build, text):
    """Inline \\input{...} (but facts) and \\textpart{name}{placeholder}."""
    def inline(m):
        name = m.group(1)
        if name == "facts":
            return m.group(0)
        f = build / (name if name.endswith(".tex") else name + ".tex")
        return flatten(build, f.read_text()) + "\n" if f.exists() else m.group(0)
    lines = []
    for line in text.split("\n"):                            # \input in a comment stays as it is
        k = next((i for i, c in enumerate(line) if c == "%" and (i == 0 or line[i - 1] != "\\")), len(line))
        lines.append(re.sub(r"\\input\{([^}]*)\}", inline, line[:k]) + line[k:])
    text = "\n".join(lines)
    out, i = [], 0
    for m in re.finditer(r"\\textpart(?=\{)", text):
        if m.start() < i:
            continue
        name, j = braced(text, m.end())
        todo, j = braced(text, j)
        f = build / "text" / f"{name}.tex"
        out += [text[i:m.start()], " " + flatten(build, f.read_text()) + "\n" if f.exists() else r"\todo{" + todo + "}"]
        i = j
    return "".join(out) + text[i:]


def flat_build(build):
    build = Path(build)
    keys, macros = parse_facts((build / "facts.tex").read_text())
    return expand(flatten(build, (build / "manuscript.tex").read_text()), keys, macros)


def _content(pdf):
    """A figure's bytes without the dates and identifiers that change at every save."""
    return re.sub(rb"/(CreationDate|ModDate) \(D:[^)]*\)|/ID \[<[0-9a-fA-F]*> *<[0-9a-fA-F]*>\]", b"", pdf.read_bytes())


def changed_figures(old, new):
    return sorted(f.name for f in (new / "figures").glob("*")
                  if (old / "figures" / f.name).exists() and _content(old / "figures" / f.name) != _content(f))


def track_changes(old, new, dest, latexdiff="latexdiff", compile_=True):
    old, new, dest = Path(old), Path(new), Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    def ignore(folder, names):                                  # the build's own outputs, not its figures
        if Path(folder) != new:
            return []
        return [n for n in names if n.endswith((".aux", ".log", ".out", ".fls", ".fdb_latexmk", ".bbl", ".blg",
                                                ".pdf", ".synctex.gz"))]
    shutil.copytree(new, dest, ignore=ignore)
    old_text = flat_build(old)
    redrawn = changed_figures(old, new)
    if redrawn:
        (dest / "figures_old").mkdir()
    for name in redrawn:                                       # the old figure under its own path, so that both show
        shutil.copy(old / "figures" / name, dest / "figures_old" / name)
        stem = re.escape(Path(name).stem)
        old_text = re.sub(r"(\\includegraphics(?:\[[^\]]*\])?\{)figures/(" + stem + r")((?:\.pdf|\.png)?)\}",
                          r"\1figures_old/\2\3}", old_text)
    (dest / "old.tex").write_text(old_text)
    (dest / "new.tex").write_text(flat_build(new))
    (dest / "redrawn_figures.txt").write_text("\n".join(redrawn) + ("\n" if redrawn else ""))
    cmd = (["perl", latexdiff] if Path(latexdiff).exists() else [latexdiff]) + [
        "--encoding=utf8", "--math-markup=whole", "--disable-citation-markup", "--graphics-markup=both",
        "old.tex", "new.tex"]
    r = subprocess.run(cmd, cwd=dest, capture_output=True, text=True, check=True)
    (dest / "manuscript_diff.tex").write_text(r.stdout)
    if compile_:
        subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "manuscript_diff.tex"], cwd=dest,
                       capture_output=True, text=True, check=True)
        return dest / "manuscript_diff.pdf"
    return dest / "manuscript_diff.tex"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--old", required=True, type=Path)
    p.add_argument("--new", required=True, type=Path)
    p.add_argument("--dest", required=True, type=Path)
    p.add_argument("--latexdiff", default="latexdiff", help="latexdiff, or the path of its (self-contained) script")
    a = p.parse_args()
    print(track_changes(a.old, a.new, a.dest, a.latexdiff))
    sys.exit(0)
