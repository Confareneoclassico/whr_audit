"""Self-contained LaTeX sources of the paper from a compiled build
(scripts/50_results.py --compile), for systems that compile what they are
sent: one .tex file with the preamble, tables, text and references inlined and
every fact replaced by its value, its figures beside it (Fig1.pdf, Fig2.pdf,
...), and nothing else, zipped.
  --as paper     the paper alone; the numbers of the tables, figures and
                 sections of its Supplementary Material, which goes apart as a
                 PDF file, are written out
  --as preprint  the paper and its Supplementary Material in one document, the
                 supplement after the references, which list the works that
                 either cites
The sources are compiled with pdflatex alone in the destination folder, where
the PDF file stays. A build of the anonymous edition is refused if the source
or the PDF files of either document hold anything that identifies the author,
apart from the published works that the text cites in the third person.
  python3 -I scripts/52_sources.py --build <build> --dest <new folder> --as paper|preprint [--name <name>]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import argparse  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402
import zipfile  # noqa: E402

from whraudit import latex  # noqa: E402

# what the anonymous edition may not hold, and the works by the author that it cites like any other
IDENTIFYING = ["Lo Piano", "Lo~Piano", "Samuele", "Gdansk", "Gda\u0144sk", "Pompeu", "2625-483X", "pg.edu.pl",
               "Confareneoclassico", "zenodo.25", "WJKER", "wjker"]
THIRD_PERSON = ["kuc2020", "lopiano2022"]


def pdflatex(folder, name, times=3):
    for _ in range(times):
        subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{name}.tex"], cwd=folder, check=True,
                       stdout=subprocess.DEVNULL)
    log = (folder / f"{name}.log").read_text(errors="ignore")
    bad = [w for w in ("There were undefined references", "There were undefined citations", "multiply defined", "Rerun to get")
           if w in log]
    if bad:
        raise RuntimeError(f"{name}.tex: {bad}")


def paper_source(build):
    """The paper with the numbers of its supplement written out and its
    references (the .bbl file of the build) inlined."""
    own, other = (latex.labels((build / f"{d}.aux").read_text()) for d in ("manuscript", "supplement"))
    text = latex.single_references(latex.single(build, "manuscript"), own, other)
    return inline_references(text, (build / "manuscript.bbl").read_text())


def preprint_source(build):
    """The paper and, after its references, the Supplementary Material."""
    paper, supplement = (latex.single(build, d) for d in ("manuscript", "supplement"))
    body = supplement.split("\\begin{document}\n", 1)[1].split("\\bibliographystyle", 1)[0]
    if paper.count("\\end{document}") != 1:
        raise ValueError("manuscript.tex does not end once")
    return paper.replace("\\end{document}", body.rstrip() + "\n\n\\end{document}")


def inline_references(text, bbl):
    text = re.sub(r"^\\bibliographystyle\{[^}]*\}\n", "", text, flags=re.M)
    return re.sub(r"^\\bibliography\{[^}]*\}$", lambda m: bbl.strip(), text, flags=re.M)


def identifying(text):
    """The identifying strings that a source or the text of a PDF file holds,
    its references to THIRD_PERSON aside."""
    for key in THIRD_PERSON:
        text = re.sub(r"\\bibitem(?:\[(?:[^\[\]]|\{[^{}]*\})*\])?\{" + key + r"\}.*?(?=\\bibitem|\\end\{thebibliography\})", "", text, flags=re.S)
    return sorted({w for w in IDENTIFYING if w in text})


def check_anonymous(build, text):
    """No identifying string in the source of the paper, in the .tex files and
    references of the build or in the metadata of its PDF files."""
    found = {"source": identifying(text)}
    for d in ("manuscript", "supplement"):
        found[f"{d}.pdf"] = identifying(subprocess.run(["pdfinfo", build / f"{d}.pdf"], capture_output=True, text=True, check=True).stdout)
        found[f"{d}.tex"] = identifying(latex.single(build, d))
        found[f"{d}.bbl"] = identifying((build / f"{d}.bbl").read_text())
    found = {k: v for k, v in found.items() if v}
    if found:
        raise ValueError(f"the anonymous edition identifies the author: {found}")


def sources(build, dest, kind, name):
    build, dest = Path(build), Path(dest)
    dest.mkdir(parents=True)
    text = paper_source(build) if kind == "paper" else preprint_source(build)
    text, figures = latex.rename_figures(text)
    for path, new in figures.items():
        shutil.copyfile(build / path, dest / new)
    if kind == "preprint":                       # one list of references for both documents
        for f in ("references.bib", "deposits.bib", "plainnat-doi.bst"):
            shutil.copyfile(build / f, dest / f)
        (dest / f"{name}.tex").write_text(text)
        subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", f"{name}.tex"], cwd=dest, check=True,
                       stdout=subprocess.DEVNULL)
        text = inline_references(text, (dest / f"{name}.bbl").read_text())
        for f in [*dest.glob(f"{name}.*"), *(dest / f for f in ("references.bib", "deposits.bib", "plainnat-doi.bst"))]:
            f.unlink()
    if "anonymous review" in (build / "identity.tex").read_text().split("\\newcommand", 1)[1]:
        check_anonymous(build, text)
    (dest / f"{name}.tex").write_text(text)
    pdflatex(dest, name)
    for f in dest.glob(f"{name}.*"):
        if f.suffix not in (".tex", ".pdf"):
            f.unlink()
    with zipfile.ZipFile(dest / f"{name}.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for f in [dest / f"{name}.tex", *(dest / new for new in figures.values())]:
            z.write(f, f.name)
    return [dest / f"{name}.zip", dest / f"{name}.pdf"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--build", required=True, type=Path, help="compiled paper folder of scripts/50_results.py")
    p.add_argument("--dest", required=True, type=Path, help="folder to make")
    p.add_argument("--as", required=True, choices=["paper", "preprint"], dest="kind")
    p.add_argument("--name", default="manuscript", help="name of the .tex, .pdf and .zip files")
    a = p.parse_args()
    for f in sources(a.build, a.dest, a.kind, a.name):
        print(f)
