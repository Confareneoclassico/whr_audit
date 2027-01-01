"""The paper (scripts/50_results.py) on the outputs of a synthetic run at a
tiny sample size, with a stand-in for the text that states findings: every
table and figure is written and placed once, the numbers quoted in the text
are defined, and the paper and its Supplementary Material compile as two
documents that resolve each other's references. The convergence
scripts 21 and 31 run first, since the document reads the indices at N/2 that
they save; their saved indices must reproduce the change criterion. No
estimate from real survey data is made."""
import importlib.util
import re
import shutil
import subprocess
import sys
import zipfile
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import synthetic

from whraudit import latex, microdata, pipeline, results, whr

ROOT = Path(__file__).resolve().parents[1]

# a stand-in for the text that states findings, kept on the author's computer: it places the tables and
# figures of the main text, which the template leaves to the Results, each between paragraphs as in the real text
STAND_IN = {
    "abstract": "Stand-in abstract.",
    "results": "\n\n".join([
        r"\subsection{Calibration}\label{sec:res_calibration} Table~\ref{tab:tau}, Tables~\ref{tab:mode} and~\ref{tab:offsets}, "
        r"$\tau=\fact{tau:all:tau}$, Finland \fact{rank:FIN:median}, \fact{idx:main:Y1:ST:X5} and \fact{shift:main:Y10:X9:2}.",
        r"\input{tables/tab_tau}",
        (r"\subsection{Uncertainty}\label{sec:res_ua} Table~\ref{tab:ua}, Figures~\ref{fig:distributions} and~\ref{fig:ranks}, Tables~\ref{tab:ranks_top} and~\ref{tab:ranks_all}. "
         r"Published ranges: median width \fact{whrrange:width:median}, \fact{whrrange:inside} inside."),
        r"\input{tables/tab_ua}",
        r"\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/fig_distributions.pdf}\caption{Distributions.}\label{fig:distributions}\end{figure}",
        r"\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/fig_ranks.pdf}\caption{Ranks. \factRankNamed}\label{fig:ranks}\end{figure}",
        r"\input{tables/tab_ranks_top}",
        r"\subsection{Sensitivity}\label{sec:res_sa} Figure~\ref{fig:indices}.",
        r"\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/fig_indices.pdf}\caption{Indices.}\label{fig:indices}\end{figure}",
        r"\subsection{Companion}\label{sec:res_companion} Tables~\ref{tab:companion_ua} and~\ref{tab:companion_sa}.",
        r"\input{tables/tab_companion_ua}",
        r"\input{tables/tab_companion_sa}",
        r"\subsection{Hypotheses}\label{sec:res_hypotheses} Table~\ref{tab:hypotheses}. \factHypotheses",
        r"\input{tables/tab_hypotheses}"]),
    "discussion": "Stand-in discussion.",
    "conclusions": "Stand-in conclusions.",
}


def script_module(name):
    """A numbered script, whose name is not one that import takes, as a module."""
    spec = importlib.util.spec_from_file_location("script_" + name[:2], ROOT / "scripts" / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pdf_words(pdf):
    return subprocess.run(["pdftotext", str(pdf), "-"], capture_output=True, text=True, check=True).stdout


def run(script, *args):
    r = subprocess.run([sys.executable, "-I", str(ROOT / "scripts" / script), *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.mark.slow
def test_results_document(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    synthetic.gfs_wide(raw / "gfs.csv")
    synthetic.ess_archives(raw)
    synthetic.evs_archive(raw)
    out = tmp_path / "out"
    gfs3, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", 3)])
    gfs, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", w) for w in (1, 2, 3)])
    ess, _ = microdata.read_all(microdata.ess_sources(raw))
    evs, _ = microdata.read_all([microdata.evs_wvs_source(raw)])
    cy, panel = synthetic.mode_inputs(whr.current())
    pipeline.calibrate(out, gfs, ess, cy=cy, panel=panel, R=100)
    pipeline.experiment_run(out, m0=5, m_max=6, R=20)
    pipeline.huber_check(out)
    for name, frame in [("GFS", gfs3), ("EVS/WVS", evs), ("ESS", ess), ("GFS waves 1-3", gfs)]:
        pipeline.companion_run(name, frame, out, m0=5, m_max=6, R=20)
    pipeline.hypotheses_run(out)
    run("05_anchors.py", "--out", out)
    run("21_convergence_table.py", "--out", out)
    for name, arg in [("GFS", ["--gfs", raw / "gfs.csv"]), ("EVS/WVS", ["--evs-wvs", raw]), ("ESS", ["--ess", raw]),
                      ("GFS waves 1-3", ["--gfs", raw / "gfs.csv"])]:
        run("31_companion_convergence_table.py", "--dataset", name, *arg, "--out", out)
    # the saved indices at N/2 reproduce the change criterion of every pair
    for sub in ["experiment", "companion/GFS", "companion/EVS_WVS", "companion/ESS", "companion/GFS_waves_1-3"]:
        d = out / sub
        full, half = pd.read_csv(d / "indices.csv"), pd.read_csv(d / "indices_half.csv")
        for r in pd.read_csv(d / "convergence_final.csv").itertuples():
            a = full[(full.output == r.output) & (full.metric == r.metric)].set_index("input")["index"]
            b = half[(half.output == r.output) & (half.metric == r.metric)].set_index("input")["index"]
            assert np.nanmax(np.abs(a - b.reindex(a.index))) == pytest.approx(r.change, abs=1e-12), (sub, r.output, r.metric)
    # the replays with a record of every sample size, which the figures of convergence of the indices read
    run("22_convergence_history.py", "--out", out, "--m0", 5, "--R", 20)
    for name, arg in [("GFS", ["--gfs", raw / "gfs.csv"]), ("EVS/WVS", ["--evs-wvs", raw]), ("ESS", ["--ess", raw]),
                      ("GFS waves 1-3", ["--gfs", raw / "gfs.csv"])]:
        run("32_companion_convergence_history.py", "--dataset", name, *arg, "--out", out, "--m0", 5, "--R", 20)
    # the exploratory continuation beyond the cap, which a section of its own reports
    beyond = tmp_path / "beyond"
    run("60_beyond_the_cap.py", "--dataset", "main", "--out", out, "--dest", beyond, "--m0", 5, "--m-max", 7, "--R", 20)
    for name, arg in [("GFS", ["--gfs", raw / "gfs.csv"]), ("EVS/WVS", ["--evs-wvs", raw]), ("ESS", ["--ess", raw]),
                      ("GFS waves 1-3", ["--gfs", raw / "gfs.csv"])]:
        run("60_beyond_the_cap.py", "--dataset", name, *arg, "--out", out, "--dest", beyond, "--m0", 5, "--m-max", 7, "--R", 20)
    text = tmp_path / "text"
    text.mkdir()
    for part, body in STAND_IN.items():
        (text / f"{part}.tex").write_text(body + "\n")
    paper = tmp_path / "paper"
    printed = run("50_results.py", "--out", out, "--paper", paper, "--beyond", beyond, "--text", text,
                  *(["--compile"] if shutil.which("latexmk") else []))
    assert "not in the paper" not in printed and "more than once" not in printed, printed
    assert results.placement(paper) == ([], [])
    assert sorted(p.name for p in (paper / "text").glob("*.tex")) == sorted(f"{k}.tex" for k in STAND_IN)
    assert not (paper / "results.tex").exists()
    D = results.data_facts(results.Outputs(out))
    assert {"tau:all:tau", "ua:Y1:median", "rank:FIN:pfirst", "hyp:H5:diff", "comp:GFS:yc1", "idx:main:Y1:ST:X5",
            "otpart:Y10:X9:loc", "shift:main:Y10:X9:2", "shift:main:Y1:X3:last", "agree:main:Y1:ST-delta",
            "whrrange:width:median", "whrrange:inside"} <= set(D)
    assert D["whrrange:width:median"] == "18"     # the published ranges do not depend on the runs
    ranks_all = (paper / "tables" / "tab_ranks_all.tex").read_text()
    assert "WHR range" in ranks_all and "Finland & 1 & 1--1 &" in ranks_all
    assert "\\factdef{tau:all:tau}{" + D["tau:all:tau"] + "}" in (paper / "facts.tex").read_text()
    assert "\\beyondtrue" in (paper / "facts.tex").read_text()
    tables = {p.stem for p in (paper / "tables").glob("*.tex")}
    assert tables >= {"tab_tau", "tab_mode", "tab_offsets", "tab_ua", "tab_ranks_top", "tab_ranks_all", "tab_anchors",
                      "tab_hypotheses", "tab_convergence", "tab_dummy", "tab_agreement", "tab_agreement_outputs",
                      "tab_companion_ua", "tab_companion_sa", "tab_indices_main", "tab_indices_companion", "tab_ot_parts",
                      "tab_shifts_main", "tab_shifts_companion"}
    assert {p.stem for p in (paper / "figures").glob("*.pdf")} == {"fig_distributions", "fig_ranks", "fig_indices",
                                                                   "fig_shifts_main", "fig_shifts_companion",
                                                                   "fig_convergence", "fig_conv_S1", "fig_conv_ST",
                                                                   "fig_conv_delta", "fig_conv_ot", "fig_conv_YC1",
                                                                   "fig_conv_YC4", "fig_beyond"}
    facts = (paper / "facts.tex").read_text()
    template = "".join((paper / f).read_text() for f in ["preamble.tex", "manuscript.tex", "supplement.tex"])
    used = set(__import__("re").findall(r"\\(fact[A-Za-z]+)", template))
    assert used and all(rf"\newcommand{{\{u}}}" in facts for u in used)
    assert r"\supplementstart" not in (paper / "manuscript.tex").read_text()
    if shutil.which("latexmk"):
        pdf_text = {}
        for doc in results.DOCUMENTS:
            assert (paper / f"{doc}.pdf").stat().st_size > 0
            log = (paper / f"{doc}.log").read_text(errors="ignore")
            assert "Undefined control sequence" not in log and "There were undefined references" not in log, doc
            assert "multiply defined" not in log, doc
            pdf_text[doc] = subprocess.run(["pdftotext", str(paper / f"{doc}.pdf"), "-"], capture_output=True, text=True).stdout
            assert "??" not in pdf_text[doc], doc
        assert "Stand-in discussion" in pdf_text["manuscript"] and "Stand-in discussion" not in pdf_text["supplement"]
        # each document cites the other: the paper the tables of the calibration in the supplement, the
        # supplement the section of the paper on the calibration; each has its own references
        assert re.search(r"Tables\s+S1\s+and\s+S2", pdf_text["manuscript"])
        assert re.search(r"Section\s+3\.\d", pdf_text["supplement"])
        assert all("References" in t for t in pdf_text.values())
        # data sets are cited with their DOIs, which plainnat leaves out for @misc entries
        assert r"\doi{10.17605/OSF.IO/3JTZ8}" in (paper / "manuscript.bbl").read_text()
        # the other editions, and their sources as one file that pdflatex compiles alone: the anonymous one does not
        # identify the author, and a named build is not taken for an anonymous one
        src = script_module("52_sources.py")
        assert "Samuele Lo Piano" in pdf_text["manuscript"].split("Abstract")[0]
        with pytest.raises(ValueError, match="identifies the author"):
            src.check_anonymous(paper, latex.single(paper, "manuscript"))
        for edition, kind in [("anonymous", "paper"), ("preprint", "preprint")]:
            build = tmp_path / edition
            shutil.copytree(paper, build)
            results.write_edition(build, edition)
            results.compile_paper(build)
            zipped, pdf = src.sources(build, tmp_path / f"{edition}_sources", kind, "paper")
            with zipfile.ZipFile(zipped) as z:
                names = sorted(z.namelist())
            assert names[-1] == "paper.tex" and all(re.fullmatch(r"Fig\d+\.pdf", n) for n in names[:-1]), names
            made = pdf_words(pdf)
            assert "??" not in made and re.search(r"Tables\s+S1\s+and\s+S2", made)
            first = made.split("Abstract")[0]
            if edition == "anonymous":
                assert len(names) == 4 and made == pdf_words(build / "manuscript.pdf")
                assert "Lo Piano" not in first and "withheld for anonymous review" in made and "I thank" not in made
                assert src.identifying((build / "supplement.tex").read_text() + pdf_words(build / "supplement.pdf")) == []
            else:
                assert "Samuele Lo Piano" in first and "not peer reviewed" in first and "I thank" in made
                assert made.count("\nReferences\n") == 1 and "Supplementary Material" in made.split("\nReferences\n")[1]
    if shutil.which("latexmk") and shutil.which("latexdiff"):
        # track changes against a copy with one fact and one word changed (scripts/51_track_changes.py)
        new = tmp_path / "paper_new"
        shutil.copytree(paper, new)
        facts = (new / "facts.tex").read_text()
        m = re.search(r"\\newcommand\{\\factM\}\{(\d+)\}", facts)
        (new / "facts.tex").write_text(facts.replace(m.group(0), m.group(0).replace(m.group(1), str(int(m.group(1)) + 1))))
        (new / "text" / "results.tex").write_text((new / "text" / "results.tex").read_text() + "\nAn added sentence.\n")
        tc = script_module("51_track_changes.py")
        pdfs = tc.track_changes(paper, new, tmp_path / "diff")
        assert [p.name for p in pdfs] == ["manuscript_diff.pdf", "supplement_diff.pdf"]
        assert all(p.stat().st_size > 0 for p in pdfs)
        diff = {doc: (tmp_path / "diff" / f"{doc}_diff.tex").read_text() for doc in results.DOCUMENTS}
        assert "added sentence" in diff["manuscript"] and f"\\DIFadd{{{int(m.group(1)) + 1}}}" in diff["supplement"]
        log = (tmp_path / "diff" / "manuscript_diff.log").read_text(errors="ignore")
        assert "There were undefined references" not in log          # the supplement's labels resolve
        # a build from before the split, whose manuscript.tex held the supplement, is split where it starts
        old = tmp_path / "paper_old"
        shutil.copytree(paper, old)
        body = (old / "supplement.tex").read_text().split("\\begin{document}", 1)[1]
        (old / "manuscript.tex").write_text((old / "manuscript.tex").read_text().replace(
            "\\end{document}", body.replace("\\ifreview\\linenumbers\\fi\n", "", 1)))
        (old / "supplement.tex").unlink()
        parts = tc.flat_build(old)
        assert sorted(parts) == ["manuscript", "supplement"]
        assert "Stand-in discussion" in parts["manuscript"] and "Stand-in discussion" not in parts["supplement"]
        assert parts["supplement"].count("\\begin{document}") == 1 and "\\usepackage{xr-hyper}" in parts["supplement"]


def test_text_parts_must_be_known(tmp_path):
    text = tmp_path / "text"
    text.mkdir()
    (text / "results.tex").write_text("kept")
    assert results.copy_text(text, tmp_path / "paper") == ["results"]
    assert (tmp_path / "paper" / "text" / "results.tex").read_text() == "kept"
    (text / "result.tex").write_text("misnamed")
    with pytest.raises(ValueError, match="unknown parts"):
        results.copy_text(text, tmp_path / "paper2")


def test_rank_roles_break_ties_and_list_them():
    rk = pd.DataFrame({"country": list("ABCDE"), "published": [1, 2, 3, 4, 5],
                       "rank_median": [2, 1, 5, 6, 4], "rank_lo": [1, 1, 1, 2, 1], "rank_hi": [5, 3, 9, 9, 6]})
    roles = results.rank_roles(rk)
    assert roles["first"] == ("A", [])
    assert roles["rise"] == ("E", ["B"])              # both rise by one place: the larger published rank is named
    assert roles["fall"] == ("D", ["C"])
    assert roles["widest"] == ("C", [])


def test_phrases():
    assert results.span(2, 3) == "two or three" and results.span(2, 7) == "two to seven" and results.span(4, 4) == "four"
    assert results.and_list(["a", "b", "c"]) == "a, b and c"
    assert results.join_groups(["x of a and b", "y of c"]) == "x of a and b, and y of c"
    assert results.f(-0.1234, 3) == "$-$0.123" and results.f(np.nan) == "--"


def test_editions_differ_in_identity_and_layout_only(tmp_path):
    for edition in results.EDITIONS:
        (tmp_path / edition).mkdir()
        results.write_edition(tmp_path / edition, edition, date(2027, 1, 1))
    macros = {e: set(re.findall(r"\\newcommand\{(\\[A-Za-z]+)\}", (tmp_path / e / "identity.tex").read_text())) for e in results.EDITIONS}
    keys = {e: re.findall(r"@misc\{(\w+),", (tmp_path / e / "deposits.bib").read_text()) for e in results.EDITIONS}
    assert macros["named"] == macros["anonymous"] == macros["preprint"] and len(macros["named"]) == 9
    assert keys["named"] == keys["anonymous"] == keys["preprint"] == ["protocol2026", "registration2026", "code2026"]
    src = script_module("52_sources.py")
    for f in ("identity.tex", "deposits.bib"):
        assert src.identifying((tmp_path / "named" / f).read_text()) != []
        assert src.identifying((tmp_path / "anonymous" / f).read_text()) == []
    assert "\\reviewtrue" in (tmp_path / "anonymous" / "edition.tex").read_text()
    layout = (tmp_path / "preprint" / "edition.tex").read_text()
    assert "\\reviewfalse" in layout and "Preprint, 1 January 2027, not peer reviewed" in layout
    # outside these files the templates do not identify the author
    shared = "".join(f.read_text() for f in results.MANUSCRIPT if f.suffix == ".tex")
    assert src.identifying(shared) == []


def test_one_source_of_a_document():
    assert latex.strip_comments("a % b\n% c\n  % d\n5\\% e\nf%") == "a %\n5\\% e\nf%"
    aux = r"\gdef\newlabel#1#2{\newlabelxx{#1}#2}" + "\n" + r"\newlabel{tab:x}{{S3}{4}{A {nested} title}{table.S3}{}}"
    assert latex.labels(aux) == {"tab:x": "S3"}
    text = r"Tables~\ref{tab:x} and~\ref{tab:y}"
    assert latex.single_references(text, {"tab:y": "2"}, {"tab:x": "S3"}) == r"Tables~S3 and~\ref{tab:y}"
    with pytest.raises(KeyError):
        latex.single_references(r"\ref{tab:z}", {"tab:y": "2"}, {"tab:x": "S3"})
    shown, names = latex.rename_figures(r"\includegraphics[width=1cm]{figures/b.pdf} \includegraphics{figures/a.pdf}")
    assert shown == r"\includegraphics[width=1cm]{Fig1.pdf} \includegraphics{Fig2.pdf}"
    assert names == {"figures/b.pdf": "Fig1.pdf", "figures/a.pdf": "Fig2.pdf"}
