"""Tables, figures and facts of the paper and of its Supplementary Material,
read from the output folder of the confirmatory analysis (protocol, Sections
5-7).

Reporting only: nothing is estimated here. Every number comes from the files
that the steps wrote. The numbers quoted in the text are written to facts.tex
as LaTeX macros, so that the templates of the repository hold no result: the
paper (paper/manuscript.tex) and its Supplementary Material
(paper/supplement.tex), two documents with a shared preamble
(paper/preamble.tex) that cite each other's sections, tables and figures. The
text that states findings (abstract, Results, Discussion, Conclusions) is kept
with the results on the author's computer and copied into the paper folder,
under text/, when write() is given it.

write(out, paper, beyond, text, edition) writes paper/tables/*.tex,
paper/figures/*.pdf, paper/facts.tex, copies of the templates and of their
references, and paper/text/*.tex; compile_paper(paper) compiles both documents.
The editions (EDITIONS) differ in the identity that the paper carries and in
its layout, never in a result.
"""
import datetime
import json
import re
import shutil
import subprocess
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

from . import companion as cp, experiment as ex, hypotheses, pipeline, sensitivity as sa, whr
from .sensitivity import CRITERIA

# the templates of the paper and of its Supplementary Material, their shared preamble, their references
# and the style of the references (plainnat, with the DOIs of data sets and working papers printed too)
DOCUMENTS = ["manuscript", "supplement"]
TEMPLATES = Path(__file__).resolve().parents[1] / "paper"
MANUSCRIPT = [TEMPLATES / f for f in ("preamble.tex", *(d + ".tex" for d in DOCUMENTS), "references.bib", "plainnat-doi.bst")]
# the editions of the paper: what identifies the author (the templates identity_<...>.tex and deposits_<...>.bib) and
# whether the layout is that of a text under review (line numbers, wider line spacing)
EDITIONS = {"named": ("named", True), "anonymous": ("anonymous", True), "preprint": ("named", False)}
# the parts of the text that state findings, kept apart from the template
TEXT_PARTS = ["abstract", "results", "discussion", "conclusions"]

# the runs: label in tables, key, folder within the output folder
RUNS = [("Main experiment", "main", "experiment"),
        ("GFS wave 3", "GFS", "companion/GFS"),
        ("EVS/WVS", "EVS/WVS", "companion/EVS_WVS"),
        (r"ESS rounds 9--11", "ESS", "companion/ESS"),
        (r"GFS waves 1--3", "GFS waves 1-3", "companion/GFS_waves_1-3")]
RUN_PHRASE = {"GFS": "the GFS wave 3 run", "EVS/WVS": "the EVS/WVS run", "ESS": "the ESS run",
              "GFS waves 1-3": "the run on GFS waves 1--3"}
RUN_SHORT = {"GFS": "GFS wave 3", "EVS/WVS": "EVS/WVS", "ESS": "ESS", "GFS waves 1-3": "GFS waves 1--3"}
METRICS = ["S1", "ST", "delta", "ot"]
METRIC = {"S1": "$S_1$", "ST": "$S_T$", "delta": r"$\delta$", "ot": "OT"}
METRIC_PLURAL = {"S1": "first-order indices", "ST": "total-order indices", "delta": r"$\delta$",
                 "ot": "optimal-transport indices"}
METRIC_SINGULAR = {"S1": "first-order index", "ST": "total-order index", "delta": r"$\delta$",
                   "ot": "optimal-transport index"}
SEEDS = {name for name, kind, _ in ex.INPUTS if kind == "seed"}
WORDS = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven",
         "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty"]
# the outputs of the experiment as named in the text and in the table of uncertainty
DESC = {"Y1": "Finland's rank", "Y2": "Finland ranks first", "Y3": r"Kendall's $\tau_b$ with the published ranking",
        "Y4": "Countries entering or leaving the top ten", "Y6": "Share of GDP in the importance of the six factors",
        "Y7": "Published top 20 whose largest contribution is GDP",
        "Y8": "Kendall distance from the published order of importance",
        "Y9": "GDP is the most important factor", "Y10": "Anchor's predicted score (Dystopia)"}
OBJECT = {"Y1": "Finland's rank", "Y2": "Finland's first place", "Y3": "the agreement with the published ranking",
          "Y4": "the changes in the top ten", "Y5": "the ranks of the published top ten",
          "Y6": "the GDP share", "Y7": "the top-20 countries led by GDP", "Y8": "the order of importance",
          "Y9": "GDP's first place", "Y10": "the anchor's score"}
SHORT_INPUTS = ["X1 sampling", r"X2 calibration of $\tau$", r"X3 position of $\tau$", "X4 error structure",
                "X5 error realisation", "X6 interview mode", "X7 question", "X8 pooling window",
                "X9 anchor statistic", "X10 GDP data", "X11 coefficients", "X12 importance notion",
                "X13 imputed values", "X14 dummy"]
QUESTION = {"ladder": "ladder", "lifesat": "life satisfaction", "happy": "happiness"}
# digits of the class-mean shifts of each output
SHIFT_DIGITS = {"Y1": 2, "Y2": 3, "Y3": 3, "Y4": 2, "Y5": 2, "Y6": 3, "Y7": 2, "Y8": 2, "Y9": 3, "Y10": 2,
                "YC1": 3, "YC3": 3, "YC4": 1}

# figure style: the settings of the drafts of 15 December 2026
W = 6.3                                    # text width of the document, inches (A4, 2.4 cm margins)
STYLE = {"axes.labelsize": 9.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
         "axes.titlelocation": "left", "axes.titlesize": 9.0, "figure.dpi": 200.0, "font.size": 9.0,
         "legend.fontsize": 8.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42,
         "ps.fonttype": 42, "savefig.bbox": "tight", "savefig.dpi": 400.0, "xtick.labelsize": 7.0,
         "xtick.major.size": 3.0, "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0,
         "ytick.major.width": 0.6}
BAR, PUB, GREY = "#4C78A8", "#222222", "#6B6B6B"
# the runs in the figure of convergence: colour (Okabe and Ito), marker, line width and marker size
RUN_STYLE = {"main": (PUB, "o", 1.5, 4.0), "GFS": ("#0072B2", "s", 1.0, 3.4), "EVS/WVS": ("#E69F00", "^", 1.0, 3.8),
             "ESS": ("#009E73", "D", 1.0, 3.0), "GFS waves 1-3": ("#CC79A7", "v", 1.0, 3.8)}
CRIT_TITLE = {"widest": "Widest interval", "screening": "Screening statistic", "ranking": "Ranking statistic",
              "change": "Largest change from $N/2$ to $N$"}
# the three largest indices at the last N in the figures of convergence of the indices: colour and marker
TOP_STYLE = [("#1F3B63", "o"), ("#B5560B", "s"), ("#1B7A6E", "^")]
METRIC_NAME = {"S1": "First-order index $S_1$", "ST": "Total-order index $S_T$", "delta": r"Moment-independent $\delta$",
               "ot": "Optimal-transport index"}


# ------------------------------------------------------------- formatting
def f(x, d=2):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "--"
    return f"{x:.{d}f}".replace("-", "$-$") if isinstance(x, (float, np.floating)) else str(x)


def esc(s):
    return str(s).replace("&", r"\&").replace("%", r"\%").replace("_", r"\_")


def fz(x, d):
    """f() for signed shifts, without the sign of a value that rounds to zero."""
    if x is not None and not (isinstance(x, float) and np.isnan(x)) and round(float(x), d) == 0:
        x = 0.0
    return f(x, d)


def iv(lo, hi, d=2):
    return f"{f(lo, d)}--{f(hi, d)}"


def words(n):
    return WORDS[n] if 0 <= n < len(WORDS) else f"{n:,}"


def span(lo, hi):
    """'two', 'two or three', 'two to seven'."""
    if lo == hi:
        return words(lo)
    return f"{words(lo)} or {words(hi)}" if hi == lo + 1 else f"{words(lo)} to {words(hi)}"


def and_list(items):
    items = list(items)
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def join_groups(groups):
    """Join phrases that may contain 'and' themselves."""
    groups = list(groups)
    if len(groups) <= 1:
        return "".join(groups)
    if any(" and " in g for g in groups):
        return ", ".join(groups[:-1]) + ", and " + groups[-1]
    return and_list(groups)


def short(name):
    return name.split()[0]


def group(text, n):
    return rf"\multicolumn{{{n}}}{{l}}{{{text}}} \\"


def table(P, name, caption, label, header, rows, align, note=None, size=r"\small", head=None, colsep=None):
    lines = [r"\begin{table}[htbp]", r"\centering", rf"\caption{{{caption}}}\label{{{label}}}", size]
    if colsep:
        lines.append(rf"\setlength{{\tabcolsep}}{{{colsep}}}")
    lines += [rf"\begin{{tabular}}{{{align}}}", r"\toprule"] + (head if head else [" & ".join(header) + r" \\"])
    lines += [r"\midrule"] + _rows(rows) + [r"\bottomrule", r"\end{tabular}"]
    if note:
        lines += [r"\par\smallskip", rf"\parbox{{\linewidth}}{{\footnotesize {note}}}"]
    lines += [r"\end{table}"]
    (P / "tables" / f"{name}.tex").write_text("\n".join(lines) + "\n")


def longtable(P, name, caption, label, header, rows, align, note=None, size=r"\footnotesize", colsep=None,
              note_width=r"0.95\linewidth"):
    n = len(header)
    lines = [r"\begingroup" + size] + ([rf"\setlength{{\tabcolsep}}{{{colsep}}}"] if colsep else [])
    lines += [rf"\begin{{longtable}}{{{align}}}", rf"\caption{{{caption}}}\label{{{label}}}\\", r"\toprule",
              " & ".join(header) + r" \\", r"\midrule", r"\endfirsthead",
              rf"\multicolumn{{{n}}}{{l}}{{\footnotesize Table~\ref{{{label}}}, continued}}\\", r"\toprule",
              " & ".join(header) + r" \\", r"\midrule", r"\endhead", r"\bottomrule"]
    if note:
        lines += [rf"\multicolumn{{{n}}}{{p{{{note_width}}}}}{{\footnotesize {note}}}\\"]
    lines += [r"\endlastfoot"] + _rows(rows) + [r"\end{longtable}", r"\endgroup"]
    (P / "tables" / f"{name}.tex").write_text("\n".join(lines) + "\n")


def _rows(rows):
    out = []
    for r in rows:
        if r == "MID":
            out.append(r"\midrule")
        elif isinstance(r, str):
            out.append(r)
        else:
            out.append(" & ".join(r) + r" \\")
    return out


# ----------------------------------------------------------------- inputs
class Outputs:
    """The files of the output folder that the document reads."""

    def __init__(self, out):
        self.out = Path(out)
        self.E = self.out / "experiment"
        self.cal = json.loads((self.out / "calibration" / "calibration.json").read_text())
        self.hyp = json.loads((self.out / "hypotheses.json").read_text())
        cur = whr.current()
        self.names = dict(zip(cur.iso3, cur.country))
        self.N = int(json.loads((self.E / "run.json").read_text())["N"])
        self.runs = [(lab, key, self.out / sub) for lab, key, sub in RUNS if (self.out / sub / "indices.csv").exists()]
        self.companions = [r for r in self.runs if r[1] != "main"]

    def inputs(self, key, d):
        if key == "main":
            return [tuple(x) for x in ex.INPUTS]
        return [tuple(x) for x in json.loads((d / "setup.json").read_text())["inputs"]]

    def dummy(self, key):
        return "X14 dummy" if key == "main" else "C7 dummy"

    def outputs(self, key):
        return ex.OUTPUTS if key == "main" else cp.OUTPUTS

    def convergence(self, d):
        """Pairs not converged at the final N, with the input behind each criterion."""
        t = pd.read_csv(d / "convergence_final.csv")
        return t[~t.converged.astype(bool)]

    def half(self, d):
        p = d / "indices_half.csv"
        return pd.read_csv(p) if p.exists() else None


def degenerate(O):
    """'the GFS wave 3, EVS/WVS and GFS waves 1--3 runs': the companion runs in
    which YC3 is constant, so that it has no indices ('' if none)."""
    ks = [key for lab, key, d in O.companions if "YC3" not in set(pd.read_csv(d / "indices.csv").output)]
    if not ks:
        return ""
    return f"the {and_list(RUN_SHORT[k] for k in ks)} {'runs' if len(ks) > 1 else 'run'}"


def fails(r):
    return [c for c, v in CRITERIA.items() if (r[c] >= v if c == "ranking" else r[c] > v)]


def largest_change(full, half, o, m):
    """The input whose index moved most between N/2 and N."""
    a = full[(full.output == o) & (full.metric == m)].set_index("input")["index"]
    b = half[(half.output == o) & (half.metric == m)].set_index("input")["index"]
    d = (a - b.reindex(a.index)).abs().dropna()
    i = d.idxmax()
    return i, b[i], a[i]


# ----------------------------------------------------------------- tables
def tables(O, P):
    cal, E = O.cal, O.E
    # calibration of tau
    rows = [[esc(t["level_of_x2"]), str(t["k"]), f(t["Q"], 1), f(t["sigma2"], 3), f"{f(t['sigma2_lo'], 3)}--{f(t['sigma2_hi'], 3)}",
             f(t["tau"], 2), f"{f(t['tau_lo'], 2)}--{f(t['tau_hi'], 2)}", f(t["mu"], 2)] for t in cal["tau"]]
    table(P, "tab_tau", r"Calibration of the country-level design error (X2, X3): DerSimonian--Laird estimate of the between-country variance $\sigma^2$ of the survey-minus-WHR gaps, its 95\% Q-profile interval, and $\tau=\sigma/\sqrt{2}$ with the corresponding interval.",
          "tab:tau", ["Level of X2", "Countries", "$Q$", r"$\sigma^2$", r"95\% interval", r"$\tau$", r"95\% interval", r"Mean gap"], rows, "lrrrrrrr", colsep="4pt",
          note=r"Gaps are the survey mean minus the WHR 2026 mean of each country; their variance adds the survey's design-based variance (Rao--Wu bootstrap of PSUs within strata, 2,000 replicates) to the WHR's. The ESS level compares life satisfaction with the ladder, so it also holds the question effect.")
    # mode effects
    m = cal["mode"]
    rows = [["Share of telephone interviews", f(m["beta_tel"], 3), f(m["se"][0], 3)], ["Share of web interviews", f(m["beta_web"], 3), f(m["se"][1], 3)]]
    table(P, "tab_mode", r"Mode effects (X6): coefficients of the window shares of telephone and web interviews in the panel of three-year means of the WHR 2026 file, with country and region-by-edition effects.",
          "tab:mode", ["Regressor", "Coefficient", "SE (clustered by country)"], rows, "lrr",
          note=fr"{m['panel']['used']:,} country-editions of {m['countries']} countries ({m['panel']['no region']} rows without a WHR region and {m['panel']['no mode shares']} without known mode shares left out). Face-to-face interviews are the reference.")
    # question offsets
    off = pd.read_csv(O.out / "calibration" / "offsets.csv")
    g = off.dropna(subset=["offset"]).copy()
    g["name"] = g.iso3.map(O.names)
    g = g.sort_values("offset", ascending=False)
    rows = [[esc(r.name), esc(r.region), f(r.offset, 2)] for r in g.itertuples()]
    draw = off.groupby("region")[["draw_mean", "draw_sd"]].first()
    table(P, "tab_offsets", r"Question offsets (X7): mean over GFS waves 1--3 of the difference between the weighted life-satisfaction and ladder means of each GFS country.",
          "tab:offsets", ["Country", "WHR region", "Offset"], rows, "llr",
          note=f"Countries outside the GFS draw their offset from a normal distribution with the mean and standard deviation of the offsets of their region's GFS countries, or of all {len(g)} where a region has fewer than three: " +
          "; ".join(f"{esc(r)} {f(v.draw_mean, 2)} ({f(v.draw_sd, 2)})" for r, v in draw.iterrows()) + ".")
    # uncertainty analysis of the experiment
    ua = pd.read_csv(E / "uncertainty.csv").set_index("output")
    dig = {"Y1": 0, "Y4": 0, "Y7": 0, "Y8": 0, "Y3": 2, "Y6": 3, "Y10": 2}
    rows = []
    for o, lab in DESC.items():
        r0 = ua.loc[o]
        if o in ("Y2", "Y9"):
            rows.append([o, lab, f(r0.published, 0), f(r0.probability, 3), "--", iv(r0.p_lo, r0.p_hi, 3)])
        else:
            d0 = dig[o]
            pubv = f(r0.published, 3 if o in ("Y10", "Y6") else (2 if d0 else 0))
            rows.append([o, lab, pubv, f(r0["mean"], 2 if d0 < 3 else 3), f(r0.q50, d0), iv(r0["q2.5"], r0["q97.5"], d0)])
    table(P, "tab_ua", r"Uncertainty analysis of the outputs of the experiment: value in the published configuration, mean, median and 95\% interval (2.5th and 97.5th percentiles) over the runs. For the indicators Y2 and Y9 the mean is a probability and the interval its 95\% bootstrap interval over the base rows.",
          "tab:ua", ["", "Output", "Published", "Mean", "Median", r"95\% interval"], rows, r"l>{\raggedright\arraybackslash}p{6.2cm}rrrr",
          note=rf"{2 * O.N:,} runs (matrices A and B of the final sample, $N=2^{{{int(np.log2(O.N))}}}$). Y5, the ranks of the published top ten, is in Table~\ref{{tab:ranks_top}}. Y10 is {f(ua.loc['Y10'].published, 3)} in the published configuration, printed as {f(ua.loc['Y10'].published, 2)} by the WHR.")
    # ranks
    rk = pd.read_csv(E / "ranks.csv")

    def rank_rows(t):
        return [[esc(r.country), str(int(r.published)), f(r.rank_median, 0), f"{int(r.rank_lo)}--{int(r.rank_hi)}",
                 f(r.p_first, 3), f(r.p_top10, 2)] for r in t.itertuples()]
    hdr = ["Country", "Published rank", "Median", r"95\% interval", "P(first)", "P(top ten)"]
    table(P, "tab_ranks_top", r"Ranks of the published top 20 over the runs of the experiment: median, 95\% interval, probability of ranking first and of ranking in the top ten. The first ten rows are output Y5.",
          "tab:ranks_top", hdr, rank_rows(rk.sort_values("published").head(20)), "lrrrrr")
    # beside each rank, the range of ranks that the WHR publishes (an addition outside the protocol)
    rr = whr.rank_ranges().set_index("rank")
    srt = rk.sort_values("published")
    rows_all = [row[:2] + [f"{int(rr.range_lo[p])}--{int(rr.range_hi[p])}"] + row[2:]
                for row, p in zip(rank_rows(srt), srt.published.astype(int))]
    longtable(P, "tab_ranks_all", rf"Ranks of all {len(rk)} countries over the runs of the experiment, in published order. WHR range: the range of ranks that the WHR prints beside each rank in its Figure 2.1, a confidence interval for the rank that reflects sampling error alone.",
              "tab:ranks_all", hdr[:2] + ["WHR range"] + hdr[2:], rows_all, "lrrrrrr")
    tab_anchors(O, P)
    tab_hypotheses(O, P)
    tab_convergence(O, P)
    tab_dummy(O, P)
    tab_agreement(O, P)
    tab_companion(O, P)
    tab_indices(O, P)
    tab_shifts(O, P)


def tab_anchors(O, P):
    p = O.out / "anchors.csv"
    if not p.exists():
        return
    an = pd.read_csv(p)
    fac = {"gdp": ("Log GDP per head", "log points"), "ss": ("Social support", "share"), "hle": ("Healthy life expectancy", "years"),
           "free": ("Freedom to make life choices", "share"), "gen": ("Generosity", "residual units"), "corr": ("Perceptions of corruption", "share")}
    rows = []
    for k_, (lab, unit) in fac.items():
        if rows:
            rows.append("MID")
        rows.append(group(f"{lab} ({unit})", 6))
        for r in an[an.factor == k_].itertuples():
            rows.append([str(r.edition), esc(r.anchor), esc(r.next), f(r.beta, 3), f(r.gap_ladder, 3), f(r.gap_factor_units, 3)])
    table(P, "tab_anchors", r"Countries that set the anchor of each factor (Dystopia) in the WHR editions 2020--2026, the next country, and the distance between them in ladder points (using the coefficient of each edition's Table 2.1, column 1) and in the factor's own units.",
          "tab:anchors", ["Edition", "Anchor", "Next country", "Coefficient", "Gap (ladder)", "Gap (factor)"], rows, "lllrrr",
          note=r"Gap in ladder points: the next country's published contribution, since the anchor's is zero; gap in factor units: that contribution divided by the coefficient. For perceptions of corruption the anchor is the highest value and the coefficient negative. Countries: the decomposed countries of each edition.", size=r"\scriptsize")


def _holds(v):
    return ", ".join(f"{float(t):.2f}" for t in v["holds_at"]) if v["holds_at"] and v["holds_at"][0] is not None else "--"


def tab_hypotheses(O, P):
    HY = O.hyp
    grid = {h: ", ".join(f"{g:.2f}" for g in hypotheses.GRIDS[h]) for h in ["H1", "H2", "H3", "H4"]}
    rows = []
    for i, s in enumerate(HY["H1"]["statistics"]):
        lab = {"Spearman": r"Spearman's $\rho$", "Kendall tau-b": r"Kendall's $\tau_b$", "top-down": "Top-down correlation"}[s]
        rows.append(["H1" if i == 0 else "", lab, f(HY["H1"]["point"][i]), iv(HY["H1"]["lo"][i], HY["H1"]["hi"][i]),
                     grid["H1"] if i == 0 else "", ("all" if HY["H1"]["share"] == 1 else _holds(HY["H1"])) if i == 0 else "",
                     f(HY["H1"]["share"]) if i == 0 else ""])
    h2, h3, h4, h5 = HY["H2"], HY["H3"], HY["H4"], HY["H5"]
    ncross, npairs = sum(p["crossing"] for p in h2["pairs"]), len(h2["pairs"])
    rows.append(["H2", "Share of adjacent pairs that cross", f"{ncross}/{npairs} = {ncross / npairs:.2f}", "--", grid["H2"], _holds(h2), f(h2["share"])])
    rows.append(["H3", r"$\tau$ (ladder points)", f(h3["tau"]), iv(h3["tau_lo"], h3["tau_hi"]), grid["H3"], "all" if h3["share"] == 1 else _holds(h3), f(h3["share"])])
    rows.append(["H4", "P(Finland first)", f(h4["point"], 3), iv(h4["lo"], h4["hi"], 3), grid["H4"], "all" if h4["share"] == 1 else _holds(h4), f(h4["share"])])
    big = short(ex.INPUTS[h5["largest_input"]][0])
    rows.append(["H5", rf"$S_T$ of {big} minus $S_T$ of X1, Finland's rank", f(h5["point"]), iv(h5["lo"], h5["hi"]), "none",
                 "holds" if h5["share"] == 1 else "does not hold", "--"])
    table(P, "tab_hypotheses", r"Confirmatory hypotheses: estimates, 99\% intervals (Bonferroni over the five hypotheses), and the values of each threshold grid at which the hypothesis holds.",
          "tab:hypotheses", ["", "Statistic", "Estimate", r"99\% interval", "Grid of thresholds", "Holds at", "Share"], rows,
          r"l>{\raggedright\arraybackslash}p{3.5cm}rr>{\raggedright\arraybackslash}p{2.3cm}lr", size=r"\footnotesize",
          note=r"H1 holds at a threshold when the upper bounds of all three correlations lie below it, H2 when the share of crossing pairs exceeds it, H3 when the lower bound of the Q-profile interval of $\sigma^2$ exceeds twice its square, H4 when the upper bound lies below it, and H5 when the interval lies above zero. A pair crosses when the lower bounds of both one-sided maxima of the difference of the weighted distribution functions are positive. The intervals of H1 and H2 bootstrap PSUs within strata (2,000 replicates), that of H3 is the Q-profile interval of $\sigma^2$ expressed as $\tau=\sigma/\sqrt2$, that of H4 bootstraps the base rows of the experiment (2,000 replicates), and that of H5 uses the bootstrap replicates of the total-order indices of Finland's rank (1,000). " + rf"The largest total-order index among X2--X8 is that of {big}.")


def tab_convergence(O, P):
    rows = []
    for lab, key, d in O.runs:
        nc = O.convergence(d)
        if nc.empty:
            continue
        ind_, half = pd.read_csv(d / "indices.csv"), O.half(d)
        if rows:
            rows.append("MID")
        first = True
        for r in nc.to_dict("records"):
            s = ind_[(ind_.output == r["output"]) & (ind_.metric == r["metric"])].copy()
            s["w"] = s.hi - s.lo
            notes = []
            for c in fails(r):
                if c == "widest":
                    w = s.sort_values("w").iloc[-1]
                    notes.append(f"widest: {short(w.input)} {f(w['index'])} ({iv(w.lo, w.hi)})")
                elif c == "screening":
                    w = s[s["index"] < 0.05].sort_values("w").iloc[-1]
                    notes.append(f"screening: {short(w.input)} {f(w['index'])} ({iv(w.lo, w.hi)})")
                elif c == "change" and half is not None:
                    i, b, a = largest_change(ind_, half, r["output"], r["metric"])
                    notes.append(f"change: {short(i)} {f(b, 3)} to {f(a, 3)}")
            fl = fails(r)
            cellf = lambda c, v, dd=3: (r"\textbf{" + f(v, dd) + "}") if c in fl else f(v, dd)  # noqa: E731
            rows.append([lab if first else "", r["output"], METRIC[r["metric"]], cellf("widest", r["widest"]),
                         cellf("screening", r["screening"]), cellf("ranking", r["ranking"]), cellf("change", r["change"]), "; ".join(notes)])
            first = False
    note = (r"Criteria: widest interval among the inputs at most 0.05, screening (widest interval among the inputs with index below 0.05) at most 0.05, ranking statistic below 1, largest change of an index between $N/2$ and $N$ at most 0.02. Every other output and metric of each run met all four. ")
    if degenerate(O):
        note += f"YC3 is constant in {degenerate(O)}, so it has no indices and is left out of their stopping rule. "
    note += r"The point estimates at $N/2$ were recomputed on the same Sobol' points (scripts 21 and 31). The GFS waves 1--3 run is exploratory."
    table(P, "tab_convergence", r"Outputs and metrics that had not met the convergence criteria when the sample reached $N=2^{" + str(int(np.log2(O.N))) + r"}$: the four statistics of \citet{sarrazin2016} at the final $N$, with the criteria not met in bold, and the input behind each.",
          "tab:convergence", ["Run", "Output", "Metric", "Widest", "Screening", "Ranking", "Change", r"Input concerned: index (95\% interval), or change from $N/2$ to $N$"], rows,
          r"lllrrrr>{\raggedright\arraybackslash}p{4.4cm}", note=note, size=r"\scriptsize", colsep="4pt")


def tab_dummy(O, P):
    rows = []
    for lab, key, d in O.runs:
        ind_ = pd.read_csv(d / "indices.csv")
        ck = pd.read_csv(d / "indices_M_checks.csv")
        dum = O.dummy(key)
        if rows:
            rows.append("MID")
        first = True
        for o in ind_.output.unique():
            s = ind_[ind_.output == o]
            dd = s[(s.metric == "delta") & (s.input == dum)]
            if dd.empty:
                continue
            dd = dd.iloc[0]
            cm = ck[(ck.output == o) & (ck.metric == "delta") & (ck.input == dum)].set_index("M")["index"]
            ot = s[(s.metric == "ot") & (s.input == dum)].iloc[0]
            n_infl = [int(((s.metric == m) & (s.influential == True) & ~s.input.isin(SEEDS)).sum())  # noqa: E712
                      for m in METRICS]
            Ms = sorted(cm.index)
            rows.append([lab if first else "", o, f(cm[Ms[0]], 3), f(dd["index"], 3), f(cm[Ms[2]], 3), iv(dd.lo, dd.hi, 3),
                         f(ot["index"], 3)] + [str(n) for n in n_infl])
            first = False
    head = [r" & & \multicolumn{4}{c}{$\delta$ of the dummy} & OT of & \multicolumn{4}{c}{Influential under} \\",
            r"\cmidrule(lr){3-6}\cmidrule(lr){8-11}",
            r"Run & Output & $M/2$ & $M$ & $2M$ & 95\% interval, $M$ & the dummy & " + " & ".join(METRIC[m] for m in METRICS) + r" \\"]
    table(P, "tab_dummy", r"The dummy input and the screening of the inputs: the dummy's $\delta$ with $M/2$, $M$ and $2M$ classes ($M=" + str(_M(O.N)) + r"$ at the final $N$), its 95\% bootstrap interval with $M$ classes, its optimal-transport index, and the number of inputs other than the seeds found influential under each of the four indices.",
          "tab:dummy", None, rows, "ll" + "r" * 9, head=head,
          note=r"An input is influential when the lower bound of its interval exceeds the upper bound of the dummy's. The dummy does not enter the model, so its variance-based indices are exactly zero with intervals of zero width, and under $S_1$ and $S_T$ an input is influential when the lower bound of its interval is positive. Under $\delta$ the dummy measures the estimator's positive bias with $M$ classes. The given-data indices are not computed for the seeds X1 and X5, which are left out of every count. Y2, Y9 and YC3 are indicators.", size=r"\scriptsize")


def tab_agreement(O, P):
    pairs = [("S1", "ST"), ("S1", "delta"), ("S1", "ot"), ("ST", "delta"), ("ST", "ot"), ("delta", "ot")]
    rows = []
    for lab, key, d in O.runs:
        ag = pd.read_csv(d / "agreement_by_output.csv")
        if rows:
            rows.append("MID")
        first = True
        for o in ag.output.unique():
            m = ag[ag.output == o].set_index("metric")
            vals = [m.loc[a, b] for a, b in pairs]
            if all(pd.isna(vals)):
                continue
            rows.append([lab if first else "", o] + [f(v) for v in vals])
            first = False
    table(P, "tab_agreement", r"Agreement of the orders of importance of the inputs across metrics: top-down correlation of \citet{imanconover1987} between the indices of each pair of metrics, for each output, over the inputs other than the seeds.",
          "tab:agreement", ["Run", "Output"] + [f"{METRIC[a]}, {METRIC[b]}" for a, b in pairs], rows, "llrrrrrr",
          note=r"The correlation weights agreement on the most important inputs. Inputs with equal indices share their Savage scores, so a metric with ties agrees with itself at less than one: under $S_1$ and $S_T$ the decomposition inputs X9--X13 have indices of exactly zero for the ranking outputs Y1--Y5, and the self-agreement of $S_1$ for Y1 is " + f(_self_agreement(O), 2) + r". Agreement across outputs for each metric is in Table~\ref{tab:agreement_outputs}.", size=r"\scriptsize")
    agm = pd.read_csv(O.E / "agreement_by_metric.csv")
    rows = []
    for mtr in METRICS:
        if rows:
            rows.append("MID")
        m = agm[agm.metric == mtr].set_index("output")
        outs_ = list(m.index)
        for i, o in enumerate(outs_):
            rows.append([METRIC[mtr] if i == 0 else "", o] + [(f(m.loc[o, c]) if j < i else "") for j, c in enumerate(outs_)])
    table(P, "tab_agreement_outputs", r"Agreement of the orders of importance of the inputs across the outputs of the experiment: top-down correlation for each pair of outputs, for each metric, over the inputs other than the seeds.",
          "tab:agreement_outputs", ["Metric", "Output"] + outs_, rows, "ll" + "r" * len(outs_), size=r"\scriptsize")


def _self_agreement(O):
    ag = pd.read_csv(O.E / "agreement_by_output.csv")
    return float(ag[(ag.output == "Y1") & (ag.metric == "S1")]["S1"].iloc[0])


def _M(N):
    return sa.class_count(2 * N)


def _levels(key, name, n):
    spec = pipeline.COMPANION[key]
    if name == "C1 question":
        return [QUESTION.get(q, q) for q in spec["questions"]]
    if name == "C2 statistic":
        return list(cp.STATISTICS)
    if name == "C4 weights":
        return list(cp.WEIGHTS)
    if name == "C5 mode":
        return list(cp.MODES)[:n]
    if name == "C6 round":
        return [(f"round {r}" if key == "ESS" else f"wave {r}") for r in spec["rounds"]]
    return [str(i + 1) for i in range(n)]


def tab_companion(O, P):
    crow = []
    for lab, key, d in O.companions:
        u = pd.read_csv(d / "uncertainty.csv").set_index("output")
        r_ = pd.read_csv(d / "ranks.csv")
        n_ = len(r_)
        top = r_.sort_values("published").iloc[0]
        fq = r_.sort_values("p_first", ascending=False).iloc[0]
        y1, y3, y4 = u.loc["YC1"], u.loc["YC3"], u.loc["YC4"]
        crow.append([lab, str(n_), f"{f(y1.q50)} ({iv(y1['q2.5'], y1['q97.5'])})", esc(O.names[top.iso3]),
                     f"{int(top.rank_median)} ({int(top.rank_lo)}--{int(top.rank_hi)})", f(y3.probability, 3),
                     f"{esc(O.names[fq.iso3])} ({f(fq.p_first)})", f"{int(y4.q50)} ({int(y4['q2.5'])}--{int(y4['q97.5'])}) of {comb(n_, 2):,}"])
    k = len(O.inputs("GFS", O.companions[0][2])) if O.companions else 7
    Nc = int(json.loads((O.companions[0][2] / "run.json").read_text())["N"]) if O.companions else O.N
    table(P, "tab_companion_ua", r"Uncertainty analysis of the companion experiment: Kendall's $\tau_b$ with the WHR 2026 ranking of the same countries (YC1), rank of the country that the WHR ranks first within the set, probability that it ranks first (YC3), the country most often ranked first, and pairwise reversals relative to the dataset's reference ranking (YC4). Medians with 95\% intervals over the runs.",
          "tab:companion_ua", ["Dataset", "Countries", r"YC1, $\tau_b$", "WHR top", "Its rank", "YC3", "Most often first", "YC4, reversals"], crow, "lrllrrll", colsep="3pt",
          note=r"Reference rankings for YC4: the ladder mean of wave 3 for the GFS, the life-satisfaction mean of round 11 for the ESS and of the joint file for EVS/WVS. The run on GFS waves 1--3 is exploratory, since waves 1 and 2 were seen before registration. "
          + rf"Every run has {(k + 2) * Nc:,} model evaluations ($N=2^{{{int(np.log2(Nc))}}}$, {words(k + 2)} blocks), and the medians and intervals use the {2 * Nc:,} runs of A and B.", size=r"\scriptsize")
    srows = []
    for lab, key, d in O.companions:
        ind_ = pd.read_csv(d / "indices.csv")
        if srows:
            srows.append("MID")
        first = True
        for nmx, kind, nlev in O.inputs(key, d):
            if nlev == 1:                                   # a single level in this dataset
                continue
            row = [lab if first else "", nmx]
            for o in ["YC1", "YC4"]:
                for mtr in METRICS:
                    s_ = ind_[(ind_.output == o) & (ind_.metric == mtr) & (ind_.input == nmx)]
                    if s_.empty:
                        row.append("--")
                        continue
                    s_ = s_.iloc[0]
                    row.append(fz(float(s_["index"]), 2) + ("$^{*}$" if s_.influential == True else ""))  # noqa: E712
            srows.append(row)
            first = False
    head = [r" & & \multicolumn{4}{c}{YC1} & \multicolumn{4}{c}{YC4} \\",
            r"\cmidrule(lr){3-6}\cmidrule(lr){7-10}",
            "Dataset & Input & " + " & ".join([METRIC[m] for m in METRICS] * 2) + r" \\"]
    table(P, "tab_companion_sa", r"Sensitivity analysis of the companion experiment: the four indices of each input for Kendall's $\tau_b$ with the WHR ranking (YC1) and for the pairwise reversals (YC4), by dataset. An asterisk marks an influential input.",
          "tab:companion_sa", None, srows, "ll" + "r" * (2 * len(METRICS)), head=head, colsep="4pt",
          note=r"Inputs with a single level in a dataset are left out: C1, C5 and C6 in EVS/WVS, which asked only about life satisfaction, in one file and without a recorded mode, and C6 in GFS wave 3, a single wave. In the run on GFS waves 1--3, C6 is the wave. The dummy C7 does not enter the model, so its $S_1$ and $S_T$ are exactly zero, and its $\delta$ measures the bias of the estimator. All indices with their 95\% intervals are in Table~\ref{tab:indices_companion}.", size=r"\scriptsize")


def _cell(s):
    if s is None:
        return "--"
    return f"{f(s['index'], 3)} [{f(s.lo, 3)}, {f(s.hi, 3)}]" + ("$^{*}$" if s.influential == True else "")  # noqa: E712


def _index_rows(ind_, outputs, inputs_):
    rows = []
    for o in outputs:
        if rows:
            rows.append("MID")
        for i, nmx in enumerate(inputs_):
            row = [o if i == 0 else "", esc(nmx)]
            for mtr in METRICS:
                s = ind_[(ind_.output == o) & (ind_.metric == mtr) & (ind_.input == nmx)]
                row.append(_cell(None if s.empty else s.iloc[0]))
            rows.append(row)
    return rows


def tab_indices(O, P):
    ind_main = pd.read_csv(O.E / "indices.csv")
    hdr = ["Output", "Input", "$S_1$", "$S_T$", r"$\delta$", "OT"]
    longtable(P, "tab_indices_main", r"Sensitivity indices of every output of the experiment with their 95\% bootstrap intervals (1,000 replicates over the base rows). An asterisk marks an influential input.",
              "tab:indices_main", hdr, _index_rows(ind_main, ex.OUTPUTS, [x[0] for x in ex.INPUTS]), r"@{}ll@{\hspace{4pt}}llll@{}",
              note=r"$S_1$: first-order index, estimator of \citet{saltelli2010}; $S_T$: total-order index, estimator of \citet{jansen1999}; $\delta$: moment-independent index \citep{borgonovo2007}; OT: optimal-transport index with the Wasserstein-2 distance \citep{borgonovo2025ot}. A dash: not computed (the given-data indices of the seeds X1 and X5). For Y5 the variance-based indices are those of \citet{gamboa2014} and the others average the components' indices with weights proportional to their variances.", size=r"\tiny")
    rows = []
    for lab, key, d in O.companions:
        ind_ = pd.read_csv(d / "indices.csv")
        if rows:
            rows.append("MID")
        rows.append(group(lab, 6))
        rows += _index_rows(ind_, [o for o in cp.OUTPUTS if o in set(ind_.output)], [x[0] for x in O.inputs(key, d)])
    longtable(P, "tab_indices_companion", r"Sensitivity indices of the companion experiment by dataset, with their 95\% bootstrap intervals (1,000 replicates). An asterisk marks an influential input.",
              "tab:indices_companion", hdr, rows, r"@{}ll@{\hspace{4pt}}llll@{}",
              note=(f"YC3 is constant in {degenerate(O)} and has no indices there. " if degenerate(O) else "")
              + r"For YC2, the vector of ranks, the variance-based indices are those of \citet{gamboa2014}. Inputs with a single level in a dataset have indices of zero.", size=r"\tiny")
    rows = []
    for o in ["Y1", "Y3", "Y4", "Y6", "Y7", "Y8", "Y10"]:
        if rows:
            rows.append("MID")
        piv = ind_main[ind_main.output == o].pivot(index="input", columns="metric", values="index")
        for i, nmx in enumerate([x[0] for x in ex.INPUTS if x[1] != "seed" and x[0] != "X14 dummy"] + ["X14 dummy"]):
            rows.append([o if i == 0 else "", esc(nmx)] + [f(piv.loc[nmx, m], 3) for m in ["ot", "loc", "scale", "shape"]])
    longtable(P, "tab_ot_parts", r"Optimal-transport indices of the scalar outputs of the experiment split into location (shift of the mean), scale and shape parts (point estimates).",
              "tab:ot_parts", ["Output", "Input", "OT", "Location", "Scale", "Shape"], rows, "llrrrr", size=r"\scriptsize")


def tab_shifts(O, P):
    sh = pd.read_csv(O.E / "shifts.csv")
    rows = []
    for name, kind, n in ex.INPUTS:
        if kind != "categorical":
            continue
        rows.append(group(esc(name), 1 + len(ex.OUTPUTS)))
        for lev in ex.LEVEL_LABELS[name]:
            s = sh[(sh.input == name) & (sh["class"].astype(str) == lev)].set_index("output")["shift"]
            rows.append([r"\quad " + esc(lev)] + [fz(s.get(o, np.nan), SHIFT_DIGITS[o]) for o in ex.OUTPUTS])
    table(P, "tab_shifts_main", r"Conditional means of the outputs of the experiment at each level of its categorical inputs (first-order effects, protocol, Section 6): mean of each output over the runs at the level, in which every other input varies over its whole range, minus its overall mean.",
          "tab:shifts_main", ["Input and level"] + list(ex.OUTPUTS), rows, "l" + "r" * len(ex.OUTPUTS),
          note=rf"Over the {2 * O.N:,} runs of matrices A and B. Units: ranks (Y1, and for Y5 the mean rank of the published top ten), probability (Y2, Y9), Kendall's $\tau_b$ (Y3), countries (Y4, Y7), share of importance (Y6), Kendall distance (Y8) and ladder points (Y10). The inputs X9--X13 act on the decomposition only, so their shifts for Y1--Y5 are sampling noise.",
          size=r"\scriptsize", colsep="3pt")
    rows = []
    cols = ["YC1", "YC3", "YC4"]
    for lab, key, d in O.companions:
        s_ = pd.read_csv(d / "shifts.csv")
        if "YC3" not in set(pd.read_csv(d / "indices.csv").output):          # YC3 constant in the run
            s_ = s_[s_.output != "YC3"]
        rows.append(group(lab, 4))
        for name, kind, n in O.inputs(key, d):
            if kind != "categorical" or n == 1:
                continue
            rows.append(group(r"\quad " + name, 4))
            for c, lev in enumerate(_levels(key, name, n)):
                s = s_[(s_.input == name) & (s_["class"].astype(str) == str(c + 1))].set_index("output")["shift"]
                rows.append([r"\qquad " + esc(lev)] + [fz(s.get(o, np.nan), SHIFT_DIGITS[o]) for o in cols])
    longtable(P, "tab_shifts_companion", r"Conditional means of the outputs of the companion experiment at each level of its categorical inputs (first-order effects), by dataset: mean of each output over the runs at the level, in which every other input varies over its whole range, minus its overall mean.",
              "tab:shifts_companion", ["Input and level"] + cols, rows, "lrrr",
              note=r"Units: Kendall's $\tau_b$ (YC1), probability (YC3) and pairs of countries (YC4). A dash: YC3 is constant in the run. Inputs with a single level in a dataset are left out.",
              size=r"\scriptsize", note_width="8cm")


# ---------------------------------------------------------------- figures
def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcdefaults()
    plt.rcParams.update(STYLE)
    return plt


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, ha="left", va="bottom", fontsize=STYLE["font.size"] + 1,
            fontweight="bold", color="black")


def _save(fig, P, name, plt):
    fig.savefig(P / "figures" / name, metadata={"CreationDate": None})
    plt.close(fig)


def fig_distributions(O, P):
    plt = _style()
    AB = np.load(O.E / "outputs_AB.npz")
    pub = pd.read_csv(O.E / "uncertainty.csv").set_index("output")["published"]
    v = {o: AB[o].reshape(-1) for o in ["Y3", "Y4", "Y6", "Y10"]}

    def mark(ax, x, ha="right", dx=0):
        ax.axvline(x, color=PUB, ls="--", lw=1)
        ax.annotate("published", xy=(x, 1), xycoords=("data", "axes fraction"), xytext=(-3 + dx if ha == "right" else 3 + dx, -2),
                    textcoords="offset points", ha=ha, va="top", fontsize=8, color=PUB)

    def hist(ax, x, bins, hi=None):
        ax.hist(x, bins=bins, range=(x.min(), hi if hi is not None else x.max()), weights=np.full(x.size, 1 / x.size),
                color=BAR, edgecolor="white", linewidth=0.3)

    def side(x, p, what):
        below, above = (x < p).mean(), (x > p).mean()
        return f"{what} below published: {below:.0%} of runs" if below >= above else f"{what} above published: {above:.0%} of runs"
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.6))
    ax = axs[0, 0]
    hist(ax, v["Y3"], 60, hi=1.0)
    mark(ax, 1.0)
    ax.set_xlabel(r"Kendall's $\tau_b$ with the published ranking")
    ax.set_ylabel("Share of runs")
    ax.set_title(rf"Median $\tau_b$ with published order: {np.median(v['Y3']):.2f}")
    ax = axs[0, 1]
    pm = pd.Series(v["Y4"]).value_counts(normalize=True).sort_index()
    ax.bar(pm.index, pm.values, width=0.8, color=BAR)
    mark(ax, 0, ha="left", dx=4)
    ax.set_xlabel("Countries entering or leaving the top ten")
    ax.set_ylabel("Share of runs")
    ax.set_xticks(range(0, 11))
    ax.set_title(f"Median {np.median(v['Y4']):.0f} enter or leave the top ten")
    ax = axs[1, 0]
    hist(ax, v["Y6"], 60)
    mark(ax, pub["Y6"])
    ax.set_xlabel("Share of GDP in the importance of the factors")
    ax.set_ylabel("Share of runs")
    ax.set_title(side(v["Y6"], pub["Y6"], "GDP share"))
    ax = axs[1, 1]
    hist(ax, v["Y10"], 60)
    mark(ax, pub["Y10"], ha="left")
    ax.set_xlabel("Anchor's predicted score (ladder points)")
    ax.set_ylabel("Share of runs")
    ax.set_title(side(v["Y10"], pub["Y10"], "Dystopia"))
    for a, l in zip(axs.flat, "abcd"):
        panel_letter(a, l)
        a.margins(x=0.04)
    fig.tight_layout(h_pad=1.4, w_pad=2.2)
    _save(fig, P, "fig_distributions.pdf", plt)


def rank_roles(rk):
    """The countries named in the figure of ranks: the one published first,
    the largest rise and fall of the median rank and the widest interval.
    Ties go to the country with the larger published rank; the others are
    listed."""
    r = rk.assign(diff=rk.rank_median - rk.published, width=rk.rank_hi - rk.rank_lo)

    def pick(col, fn):
        best = fn(r[col])
        tied = r[r[col] == best].sort_values("published")
        return tied.iloc[-1].country, list(tied.iloc[:-1].country)
    return {"first": (r.sort_values("published").iloc[0].country, []), "rise": pick("diff", np.min),
            "fall": pick("diff", np.max), "widest": pick("width", np.max)}


def fig_ranks(O, P):
    plt = _style()
    rk = pd.read_csv(O.E / "ranks.csv")
    r = rk.sort_values("published")
    roles = rank_roles(rk)
    named = [c for c, _ in roles.values()]
    fig, ax = plt.subplots(figsize=(W, 3.9))
    n = len(r)
    ax.plot([1, n], [1, n], color="#9A9A9A", lw=0.8, zorder=1)
    o_, n_ = r[~r.country.isin(named)], r[r.country.isin(named)]
    ax.vlines(o_.published, o_.rank_lo, o_.rank_hi, color="#B7C7DD", lw=0.9, zorder=2)
    ax.scatter(o_.published, o_.rank_median, s=7, color="#7F9CC2", zorder=3, linewidths=0)
    ax.vlines(n_.published, n_.rank_lo, n_.rank_hi, color="#1F3B63", lw=1.5, zorder=4)
    ax.scatter(n_.published, n_.rank_median, s=14, color="#1F3B63", zorder=5, linewidths=0)
    pos = {"first": (14, 132), "fall": (40, 142), "widest": (82, 156), "rise": (128, 15)}     # places with room
    for role, (c, _) in roles.items():
        q = r[r.country == c].iloc[0]
        ax.annotate(c, xy=(q.published, q.rank_median), xytext=pos[role], fontsize=8, ha="center", va="center", zorder=6,
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"),
                    arrowprops=dict(arrowstyle="-", color="#333333", lw=0.6, shrinkA=0, shrinkB=2))
    ax.set_xlabel("Published rank (WHR 2026)")
    ax.set_ylabel("Rank over the runs (median, 95% interval)")
    ax.set_title(f"Median width of the 95% rank intervals: {np.median(r.rank_hi - r.rank_lo):.0f} ranks")
    ax.set_xlim(-2, n + 3)
    ax.set_ylim(-2, n + 16)
    fig.tight_layout()
    _save(fig, P, "fig_ranks.pdf", plt)


def fig_indices(O, P):
    plt = _style()
    from matplotlib.colors import Normalize
    ind_ = pd.read_csv(O.E / "indices.csv")
    inputs_full = [x[0] for x in ex.INPUTS]
    outs = list(ex.OUTPUTS)
    titles = {"S1": r"First-order index $S_1$", "ST": r"Total-order index $S_T$", "delta": r"Moment-independent index $\delta$",
              "ot": "Optimal-transport index"}
    cmap = plt.get_cmap("Blues")
    fig, axs = plt.subplots(2, 2, figsize=(W, 6.2), sharex=True, sharey=True)
    for ax, mtr, l in zip(axs.flat, METRICS, "abcd"):
        s = ind_[ind_.metric == mtr]
        V = s.pivot(index="input", columns="output", values="index").reindex(index=inputs_full, columns=outs)
        F = s.pivot(index="input", columns="output", values="influential").reindex(index=inputs_full, columns=outs)
        im_ = ax.imshow(100 * np.clip(V.fillna(0).to_numpy(float), 0, 1), cmap=cmap, norm=Normalize(0, 100), aspect="auto")
        for i in range(len(inputs_full)):
            for j in range(len(outs)):
                v = V.iat[i, j]
                if pd.isna(v):
                    ax.text(j, i, "–", ha="center", va="center", fontsize=7, color=GREY)
                    continue
                infl = F.iat[i, j] == True  # noqa: E712
                ax.text(j, i, f"{100 * max(v, 0):.0f}", ha="center", va="center", fontsize=7, fontweight="bold" if infl else "normal",
                        color=("white" if v > 0.55 else "black") if infl else GREY)
        ax.axhline(7.5, color="#333333", lw=0.6)
        ax.axhline(12.5, color="#333333", lw=0.6)
        ax.axvline(4.5, color="#333333", lw=0.6)
        ax.set_xticks(range(len(outs)))
        ax.set_xticklabels(outs)
        ax.set_yticks(range(len(inputs_full)))
        ax.set_yticklabels(SHORT_INPUTS)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(titles[mtr])
        panel_letter(ax, l, dx=-0.08 if l in "bd" else -0.62)
    fig.tight_layout(h_pad=1.0, w_pad=0.6, rect=(0, 0, 0.92, 1))
    cax = fig.add_axes([0.935, 0.25, 0.015, 0.5])
    cb = fig.colorbar(im_, cax=cax)
    cb.set_label("Index × 100")
    cb.set_ticks([0, 25, 50, 75, 100])
    cb.outline.set_visible(False)
    _save(fig, P, "fig_indices.pdf", plt)


def _shift_curve(sh, o, name):
    s = sh[(sh.output == o) & (sh.input == name)].copy()
    s["c"] = s["class"].astype(int)
    return s.sort_values("c")


INDICATORS = {"Y2", "Y9", "YC3"}                    # outputs that are 0 or 1: their class means are shares


def _class_bands(O, key, d, name, outputs):
    """For each output, over the runs of matrices A and B in each class of the
    continuous input name: the class mean and the 5th and 95th percentiles,
    minus the overall mean. The classes are those of the analysis, from the
    Sobol' points of the run rebuilt with its seed; the class means must
    equal the saved shifts (shifts.csv). A vector output is the mean of its
    components, as its shifts are."""
    inputs = O.inputs(key, d)
    k = len(inputs)
    i = [n for n, _, _ in inputs].index(name)
    N = int(json.loads((d / "run.json").read_text())["N"])
    seed = pipeline.SEED_MAIN if key == "main" else pipeline.SEED_COMPANION[key]
    base = sa.Design(k, seed).base(int(np.log2(N)))
    _, kind, levels = inputs[i]
    M = _M(N)
    cls = sa.classes_of(np.concatenate([base[:, i], base[:, k + i]]), kind, levels, M)
    AB = np.load(d / "outputs_AB.npz")
    sh = pd.read_csv(d / "shifts.csv")
    out = {}
    for o in outputs:
        y = np.asarray(AB[o], float)
        y = (y.mean(axis=-1) if y.ndim == 3 else y).reshape(-1)
        mu = y.mean()
        rows = [(c + 1, y[cls == c].mean() - mu, *(np.percentile(y[cls == c], [5, 95]) - mu)) for c in range(M)]
        t = pd.DataFrame(rows, columns=["c", "shift", "lo", "hi"])
        ref = _shift_curve(sh, o, name)["shift"].to_numpy()
        if len(ref) != M or not np.allclose(t["shift"].to_numpy(), ref, rtol=0, atol=1e-9):
            raise ValueError(f"the class means of {o} over {name} do not reproduce shifts.csv in {d}")
        t.attrs["u"] = np.concatenate([base[:, i], base[:, k + i]])     # the input's coordinate in each run
        t.attrs["y"] = y - mu                                            # the output minus its overall mean
        out[o] = t
    return out


def _cloud_panel(ax, t, dm, to_value, label, dummy, points=True):
    """One panel of conditional means drawn as a binned scatter plot: the runs
    (points, the output minus its overall mean against the input's value), the
    class means at the midpoints of the M equiprobable classes (line) and the
    dummy's class means at the same positions (dashed line). to_value maps the
    unit coordinate to the input's value. The vertical axis shows the central
    99% of the runs."""
    M = len(t)
    mid = to_value((t.c.to_numpy() - 0.5) / M)
    ax.axhline(0, color="#9A9A9A", lw=0.6)
    if points:
        y = t.attrs["y"]
        ax.scatter(to_value(t.attrs["u"]), y, s=0.4, color=GREY, alpha=0.05, lw=0, rasterized=True,
                   label="Runs of matrices A and B")
        lo, hi = np.percentile(y, [0.5, 99.5])
        pad = 0.04 * (hi - lo if hi > lo else 1.0)
        ax.set_ylim(min(lo, t["shift"].min()) - pad, max(hi, t["shift"].max()) + pad)
    ax.plot(to_value((dm.c.to_numpy() - 0.5) / len(dm)), dm["shift"], color=PUB, lw=0.8, ls=(0, (3, 2)),
            label=f"Class mean, {dummy}")
    ax.plot(mid, t["shift"], color=BAR, lw=1.3, label=f"Class mean, {label}")


def fig_shifts_main(O, P):
    plt = _style()
    sh = pd.read_csv(O.E / "shifts.csv")
    bands = _class_bands(O, "main", O.E, "X3 position of tau", ex.OUTPUTS)
    fig, axs = plt.subplots(2, 5, figsize=(W, 3.9), sharex=True, layout="constrained")
    for ax, o in zip(axs.flat, ex.OUTPUTS):
        # the runs of a 0-1 output lie at 0 and 1 and say nothing: its class means are shares
        _cloud_panel(ax, bands[o], _shift_curve(sh, o, "X14 dummy"), lambda u: u, r"X3 position of $\tau$",
                     "X14 dummy", points=o not in INDICATORS)
        ax.set_title(o)
        ax.set_xticks([0, 0.5, 1])
        ax.margins(x=0.02)
    h, lab = axs.flat[0].get_legend_handles_labels()
    order = [lab.index(x) for x in sorted(lab, key=lambda x: (not x.startswith("Runs"), "X14" in x))]
    leg = fig.legend([h[i] for i in order], [lab[i] for i in order], loc="outside upper center", ncol=3)
    for lh in leg.legend_handles:
        if hasattr(lh, "set_alpha") and lh.__class__.__name__ == "PathCollection":
            lh.set_alpha(0.6)
            lh.set_sizes([6])
    fig.supxlabel("X3, position of $\\tau$ within the 95% interval of its calibration (0 lower end, 1 upper end)",
                  fontsize=STYLE["axes.labelsize"])
    fig.supylabel("Output minus its overall mean", fontsize=STYLE["axes.labelsize"])
    _save(fig, P, "fig_shifts_main.pdf", plt)


def fig_shifts_companion(O, P):
    plt = _style()
    comps = O.companions
    fig, axs = plt.subplots(2, len(comps), figsize=(W, 3.7), sharex=True, squeeze=False, layout="constrained")
    for j, (lab, key, d) in enumerate(comps):
        sh = pd.read_csv(d / "shifts.csv")
        bands = _class_bands(O, key, d, "C3 transformation", ["YC1", "YC4"])
        for i, o in enumerate(["YC1", "YC4"]):
            ax = axs[i, j]
            _cloud_panel(ax, bands[o], _shift_curve(sh, o, "C7 dummy"), lambda u: -3.0 + 6.0 * u,
                         "C3 transformation", "C7 dummy")
            ax.set_xticks([-3, 0, 3])
            ax.margins(x=0.02)
            if i == 0:
                ax.set_title(lab.replace("--", "\u2013"))
            if j == 0:
                ax.set_ylabel(f"{o} minus\nits overall mean")
    h, lab = axs[0, 0].get_legend_handles_labels()
    order = [lab.index(x) for x in sorted(lab, key=lambda x: (not x.startswith("Runs"), "C7" in x))]
    leg = fig.legend([h[i] for i in order], [lab[i] for i in order], loc="outside upper center", ncol=3)
    for lh in leg.legend_handles:
        if lh.__class__.__name__ == "PathCollection":
            lh.set_alpha(0.6)
            lh.set_sizes([6])
    fig.supxlabel("C3, parameter $c$ of the transformation of the answers", fontsize=STYLE["axes.labelsize"])
    _save(fig, P, "fig_shifts_companion.pdf", plt)


def _index_history(d):
    """Every index with its 95% interval at every N of a run (the replay of
    scripts 22 and 32)."""
    return pd.read_csv(d / "convergence_history.csv")


def _apart(fr, gap=0.11, lo=0.04, hi=0.96):
    """Positions in axes fraction as close as possible to fr, at least gap apart."""
    order = np.argsort(fr)
    y = np.clip(np.asarray(fr, float)[order], lo, hi)
    for _ in range(50):
        for i in range(1, len(y)):
            if y[i] - y[i - 1] < gap:
                mid = (y[i] + y[i - 1]) / 2
                y[i - 1], y[i] = mid - gap / 2, mid + gap / 2
        y = np.clip(y, lo, hi)
        if len(y) < 2 or np.all(np.diff(y) >= gap - 1e-9):
            break
    out = np.empty_like(y)
    out[order] = y
    return out


def _conv_panel(ax, s, dummy, top=3):
    """The indices of one output and metric over N: the three largest at the
    last N with their 95% intervals, named at the right, the dummy's (dashed,
    with its interval) and the others in light grey."""
    import matplotlib.transforms as mtransforms
    if s.empty:
        ax.text(0.5, 0.5, "constant output", transform=ax.transAxes, ha="center", va="center", fontsize=7, color=GREY)
        ax.set_yticks([])
        return
    last = s[s.N == s.N.max()]
    tops = [n for n in last.sort_values("index", ascending=False).input if n != dummy][:top]
    for name, g in s.groupby("input"):
        if name not in tops and name != dummy:
            ax.plot(g.N, g["index"], color="#CFCFCF", lw=0.6, zorder=1)
    g = s[s.input == dummy].sort_values("N")
    if len(g):
        ax.fill_between(g.N, g.lo, g.hi, color="#9A9A9A", alpha=0.2, lw=0, zorder=2)
        ax.plot(g.N, g["index"], color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=3)
    ends = []
    for r, name in enumerate(tops):
        col, mk = TOP_STYLE[r]
        g = s[s.input == name].sort_values("N")
        ax.fill_between(g.N, g.lo, g.hi, color=col, alpha=0.16, lw=0, zorder=4)
        ax.plot(g.N, g["index"], color=col, lw=1.0, marker=mk, ms=2.2, mew=0, zorder=5)
        ends.append((g["index"].iloc[-1], short(name), col))
    ax.margins(x=0.04, y=0.06)
    y0, y1 = ax.get_ylim()
    fr = _apart([(v - y0) / (y1 - y0) for v, _, _ in ends])
    tr = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
    for (v, lab, col), f_ in zip(ends, fr):
        ax.text(s.N.max() * 1.25, f_, lab, transform=tr, ha="left", va="center", fontsize=7, color=col)


def _conv_axes(ax, Ns):
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(sorted({Ns[0], Ns[len(Ns) // 2], Ns[-1]})))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$2^{{{int(round(np.log2(v)))}}}$"))
    ax.set_xlim(Ns[0] / 1.25, Ns[-1] * 2.8)


def fig_conv_indices_main(O, P, metric):
    """Convergence of one family of indices of every output of the experiment."""
    plt = _style()
    h = _index_history(O.E)
    h = h[h.metric == metric]
    Ns = sorted(h.N.unique())
    fig, axs = plt.subplots(2, 5, figsize=(W, 3.7), sharex=True, layout="constrained")
    for ax, o in zip(axs.flat, ex.OUTPUTS):
        _conv_panel(ax, h[h.output == o], "X14 dummy")
        _conv_axes(ax, Ns)
        ax.set_title(o)
    fig.supxlabel("Base sample size $N$", fontsize=STYLE["axes.labelsize"])
    fig.supylabel(METRIC_NAME[metric], fontsize=STYLE["axes.labelsize"])
    _save(fig, P, f"fig_conv_{metric}.pdf", plt)


def fig_conv_indices_companion(O, P, output):
    """Convergence of every family of indices of one output in each companion run."""
    plt = _style()
    comps = O.companions
    fig, axs = plt.subplots(len(METRICS), len(comps), figsize=(W, 5.9), sharex=True, squeeze=False, layout="constrained")
    for j, (lab, key, d) in enumerate(comps):
        h = _index_history(d)
        Ns = sorted(h.N.unique())
        for i, m in enumerate(METRICS):
            ax = axs[i, j]
            _conv_panel(ax, h[(h.output == output) & (h.metric == m)], "C7 dummy")
            _conv_axes(ax, Ns)
            if i == 0:
                ax.set_title(lab.replace("--", "\u2013"))
            if j == 0:
                ax.set_ylabel(METRIC[m])
    fig.supxlabel("Base sample size $N$", fontsize=STYLE["axes.labelsize"])
    _save(fig, P, f"fig_conv_{output}.pdf", plt)


def _histories(O):
    """The statistics that each run logged at each sample size (convergence.csv):
    for each criterion, the largest value over the run's outputs and metrics."""
    return [(lab, key, pd.read_csv(d / "convergence.csv")) for lab, key, d in O.runs if (d / "convergence.csv").exists()]


def _log_ticks(ax, lo, hi):
    """Ticks at 1, 2 and 5 times the powers of ten over up to two decades, at
    the powers of ten alone over wider ranges, printed as decimals."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    subs = (1, 2, 5) if np.log10(hi / lo) <= 2.2 else (1,)
    ticks = [m * 10.0 ** e for e in range(int(np.floor(np.log10(lo))), int(np.ceil(np.log10(hi))) + 1) for m in subs]
    ax.yaxis.set_major_locator(FixedLocator([t for t in ticks if lo <= t <= hi]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def fig_convergence(O, P):
    """The four statistics of the stopping rule at each base sample size of
    every run, with the thresholds: a run stops at the first size at which all
    four are within their thresholds, or at the cap."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    plt = _style()
    H = _histories(O)
    Ns = sorted({int(n) for _, _, h in H for n in h.N})
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.4), sharex=True, layout="constrained")
    for ax, (c, thr), letter in zip(axs.flat, CRITERIA.items(), "abcd"):
        vals = [thr]
        for lab, key, h in H:
            col, mk, lw, ms = RUN_STYLE[key]
            s = h[["N", c]].dropna()
            s = s[s[c] > 0]                                  # a zero has no place on a logarithmic axis
            ax.plot(s.N, s[c], color=col, marker=mk, lw=lw, ms=ms, mec="white", mew=0.4,
                    label=lab.replace("--", "–"), zorder=4 if key == "main" else 3)
            vals += list(s[c])
        ax.axhline(thr, color=GREY, ls=(0, (4, 2.5)), lw=0.9, label="Threshold", zorder=2)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        lo, hi = min(vals) / 1.4, max(vals) * 1.4
        ax.set_ylim(lo, hi)
        _log_ticks(ax, lo, hi)
        ax.set_title(CRIT_TITLE[c])
        panel_letter(ax, letter, dx=-0.15)
    ax = axs.flat[0]
    ax.xaxis.set_major_locator(FixedLocator(Ns))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$2^{{{int(round(np.log2(v)))}}}$"))
    ax.set_xlim(Ns[0] / 1.3, Ns[-1] * 1.3)
    h, lab = axs.flat[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside upper center", ncol=3)
    fig.supxlabel("Base sample size $N$", fontsize=STYLE["axes.labelsize"])
    fig.supylabel("Largest value over the outputs and metrics of the run", fontsize=STYLE["axes.labelsize"])
    _save(fig, P, "fig_convergence.pdf", plt)


# ------------------------------------------------------------------ facts
def facts(O):
    """The numbers and result-dependent phrases quoted in the text."""
    F = {}
    N, M = O.N, _M(O.N)
    F["factDate"] = datetime.date.today().strftime("%-d %B %Y")
    F["factRunsAB"] = f"{2 * N:,}"
    F["factNexp"] = f"2^{{{int(np.log2(N))}}}"
    F["factBoot"] = "1,000"
    F["factM"] = str(M)
    F["factPerClassDummy"] = f"about {float(f'{2 * N / M:.2g}'):,.0f}"           # two significant figures
    lv = [n for _, kind, n in ex.INPUTS if kind == "categorical"]
    F["factLevels"] = span(min(lv), max(lv))
    F["factPerClassCat"] = f"{2 * N // max(lv):,} to {2 * N // min(lv):,}"
    off = pd.read_csv(O.out / "calibration" / "offsets.csv")
    F["factNGFS"] = str(int(off.offset.notna().sum()))
    rk = pd.read_csv(O.E / "ranks.csv")
    F["factNCountries"] = str(len(rk))
    # the countries of each companion dataset, the same set in every run of the dataset
    cname = {"GFS": "factCompCountriesGFS", "EVS/WVS": "factCompCountriesEVS", "ESS": "factCompCountriesESS",
             "GFS waves 1-3": "factCompCountriesGFSpooled"}
    for lab, key, d in O.runs:
        if key in cname and (d / "setup.json").exists():
            F[cname[key]] = str(len(json.loads((d / "setup.json").read_text())["countries"]))
    # the dummy and delta
    dum = {}
    for lab, key, d in O.runs:
        ind_ = pd.read_csv(d / "indices.csv")
        ck = pd.read_csv(d / "indices_M_checks.csv")
        for o in ind_.output.unique():
            s = ind_[(ind_.output == o) & (ind_.input == O.dummy(key))].set_index("metric")
            if "delta" not in s.index:
                continue
            c = ck[(ck.output == o) & (ck.metric == "delta") & (ck.input == O.dummy(key))].set_index("M")["index"]
            x3 = ck[(ck.output == o) & (ck.metric == "delta") & (ck.input == ("X3 position of tau" if key == "main" else "C3 transformation"))].set_index("M")["index"]
            dum[(key, o)] = {"delta": s.loc["delta", "index"], "lo": s.loc["delta", "lo"], "hi": s.loc["delta", "hi"],
                             "ot": s.loc["ot", "index"], "M": c, "X3": x3}
    main = {o: v for (k, o), v in dum.items() if k == "main"}
    comp = {(k, o): v for (k, o), v in dum.items() if k != "main"}
    F["factDummyDeltaMain"] = f"{min(v['delta'] for v in main.values()):.3f} to {max(v['delta'] for v in main.values()):.3f}"
    F["factDummyDeltaComp"] = (f"{min(v['delta'] for v in comp.values()):.3f} to {max(v['delta'] for v in comp.values()):.3f}" if comp else "--")
    grows = all(np.all(np.diff(v["M"].sort_index().to_numpy()) >= 0) for v in dum.values())
    o_big = max(main, key=lambda o: main[o]["delta"])
    cm = main[o_big]["M"].sort_index()
    F["factDummyGrowth"] = (f"It {'grows' if grows else 'mostly grows'} with the number of classes, for {o_big} from {cm.iloc[0]:.3f} "
                            f"with {cm.index[0]} classes to {cm.iloc[-1]:.3f} with {cm.index[-1]}.")
    above = [(k, o) for (k, o), v in dum.items() if v["lo"] > v["delta"]]
    if above:
        k0, o0 = above[0]
        v0 = dum[above[0]]
        F["factDummyBoot"] = (f"Its bootstrap interval lies above its point estimate for {len(above)} of the {len(dum)} outputs "
                              f"(for {o0}{'' if k0 == 'main' else ' in ' + RUN_PHRASE[k0]}, {v0['lo']:.3f}--{v0['hi']:.3f} against {v0['delta']:.3f}), "
                              "since resampling with replacement repeats runs within each class and adds to the bias.")
    else:
        F["factDummyBoot"] = ""
    same = [o for o, v in main.items() if len(v["X3"]) == len(v["M"])           # equal as printed, with three decimals
            and [f"{x:.3f}" for x in v["X3"].sort_index()] == [f"{x:.3f}" for x in v["M"].sort_index()]]
    if same:
        o = same[0]
        vals = main[o]["M"].sort_index()
        F["factXthree"] = (f"For {o} its $\\delta$ equals the dummy's with {and_list(str(m) for m in vals.index)} classes "
                           f"({and_list(f'{x:.3f}' for x in vals)}), so X3 has no detectable effect on {OBJECT[o]} under this metric.")
    else:
        F["factXthree"] = ""
    ind_main = pd.read_csv(O.E / "indices.csv")
    nonseed = ind_main[~ind_main.input.isin(SEEDS)]
    cnt = {m: [int(((nonseed.output == o) & (nonseed.metric == m) & (nonseed.influential == True)).sum()) for o in ex.OUTPUTS]  # noqa: E712
           for m in METRICS}
    F["factInflDelta"], F["factInflOT"], F["factInflST"], F["factInflSone"] = (span(min(cnt[m]), max(cnt[m]))
                                                                            for m in ["delta", "ot", "ST", "S1"])
    ccnt = {m: [] for m in METRICS}
    for lab, key, d in O.companions:
        ind_ = pd.read_csv(d / "indices.csv")
        for o in [o for o in cp.OUTPUTS if o in set(ind_.output)]:
            for m in METRICS:
                ccnt[m].append(int(((ind_.output == o) & (ind_.metric == m) & (ind_.influential == True)).sum()))  # noqa: E712
    if all(ccnt.values()):
        F["factCompFlags"] = (rf"$\delta$ declares {span(min(ccnt['delta']), max(ccnt['delta']))} inputs influential for each output, "
                              f"the optimal-transport index {span(min(ccnt['ot']), max(ccnt['ot']))}, "
                              rf"$S_1$ {span(min(ccnt['S1']), max(ccnt['S1']))} and $S_T$ {span(min(ccnt['ST']), max(ccnt['ST']))}")
    else:
        F["factCompFlags"] = "no output was screened"
    F["factDummyOTMain"] = f"{max(v['ot'] for v in main.values()):.3f}"
    F["factDummyOTComp"] = f"{max(v['ot'] for v in comp.values()):.3f}" if comp else "--"
    # the countries named in the figure of ranks
    roles = rank_roles(rk)

    def named(role, text):
        c, tied = roles[role]
        return f"{c}, {text}" + (f" (tied with {and_list(sorted(tied))})" if tied else "")
    F["factRankNamed"] = ("Named and drawn darker: " + named("first", "published first") + ", "
                          + named("rise", "with the largest rise of the median rank") + ", "
                          + named("fall", "with the largest fall") + ", and " + named("widest", "with the widest interval") + ".")
    F.update(_facts_hypotheses(O))
    F.update(_facts_convergence(O))
    F.update(_facts_convergence_figure(O))
    F.update(_facts_replay(O))
    return F


def _facts_replay(O):
    """How closely the replay of each run reproduced it (scripts 22 and 32)."""
    ds, skip = [], set()
    for lab, key, d in O.runs:
        c = json.loads((d / "replay_check.json").read_text())
        ds += [c.get("largest difference of the statistics at every N but those of the class count",
                     c.get("largest difference of the statistics at every N")),
               c["largest difference of the indices at the last N"]]
        skip |= set(c.get("sample sizes whose statistics the exact class count can change", []))
    if max(ds) == 0:
        how = "exactly"
    else:
        mant, exp = f"{max(ds):.1e}".split("e")
        how = f"to within ${mant}\\times 10^{{{int(exp)}}}$"
    if not skip:
        return {"factReplay": (f"Each replay reproduced the statistics that its run had logged at every sample size and the "
                               f"run's indices at the last one {how}.")}
    sizes = [f"$2^{{{int(np.log2(n))}}}$" for n in sorted(skip)]
    sizes = ", ".join(sizes[:-1]) + " and " + sizes[-1] if len(sizes) > 1 else sizes[0]
    return {"factReplay": (f"Each replay, with the number of classes computed exactly (Section~\\ref{{sec:deviations}}), "
                           f"reproduced the statistics that its run had logged at every sample size other than {sizes}, "
                           f"which the number of classes changes, and the run's indices at the last one {how}.")}


def _facts_convergence_figure(O):
    """What the figure of convergence shows at the last sample size of each
    run, and how fast the widest interval narrowed."""
    H = {key: h for lab, key, h in _histories(O)}
    note = f"YC3 is constant in {degenerate(O)} and is left out of their statistics. " if degenerate(O) else ""
    if any((h[list(CRITERIA)] == 0).any().any() for h in H.values()):
        note += "Values of zero are not drawn on the logarithmic axes. "
    F = {"factConvFigNote": note.strip()}
    if not H:
        F["factConvFigure"] = ""
        return F

    def who(ks):
        if len(ks) == len(H):
            return "every run"
        return and_list("the main experiment" if k == "main" else RUN_PHRASE[k] for k in ks)
    thr_w, thr_r = CRITERIA["widest"], CRITERIA["ranking"]
    wid = [k for k, h in H.items() if h.widest.iloc[-1] > thr_w]
    rank_ok = [k for k, h in H.items() if h.ranking.iloc[-1] < thr_r]
    since = {}
    for k in rank_ok:                                      # first size from which the ranking criterion held
        ok = (H[k].ranking < thr_r).to_numpy()
        i = len(ok) - 1
        while i > 0 and ok[i - 1]:
            i -= 1
        since[k] = int(H[k].N.iloc[i])
    parts = []
    if wid:
        parts.append(f"At its last sample size the widest interval was still above {thr_w:.2f} in {who(wid)}")
    if rank_ok:
        first = min(int(h.N.iloc[0]) for h in H.values())
        late = max(since.values())
        tail = "" if late == first else f" from $N=2^{{{int(round(np.log2(late)))}}}$ on"
        parts.append(("while the" if wid else "The") + f" ranking statistic was below 1 in {who(rank_ok)}{tail}")
    text = (", ".join(parts) + ".") if parts else ""
    ratios = np.concatenate([(h.widest.to_numpy()[1:] / h.widest.to_numpy()[:-1]) for h in H.values() if len(h) > 1]) \
        if any(len(h) > 1 for h in H.values()) else np.array([])
    ratios = ratios[np.isfinite(ratios) & (ratios > 0)]
    if ratios.size:
        lo, hi = f"{ratios.min():.2f}", f"{ratios.max():.2f}"
        rng = lo if lo == hi else f"{lo} to {hi}"
        text += f" The widest interval narrowed by a factor of {rng} at each doubling of $N$"
        text += (r", close to the factor $1/\sqrt{2}\approx0.71$ by which a bootstrap interval narrows when the sample doubles."
                 if 0.6 <= ratios.min() and ratios.max() <= 0.85 else ".")
    F["factConvFigure"] = text.strip()
    return F


def _facts_hypotheses(O):
    HY = O.hyp
    full = [h for h in ["H1", "H2", "H3", "H4", "H5"] if HY[h]["share"] == 1]
    parts = []
    if full:
        parts.append(f"{and_list(full)} {'hold' if len(full) > 1 else 'holds'} at every value of {'their grids' if len(full) > 1 else 'its grid'}")
    for h in [h for h in ["H1", "H2", "H3", "H4", "H5"] if h not in full]:
        at = _holds(HY[h])
        text = f"{h} holds at {and_list(at.split(', '))} only" if HY[h]["share"] > 0 else f"{h} holds at no value of its grid"
        if h == "H2":
            p = HY["H2"]["pairs"]
            text += f", with {sum(x['crossing'] for x in p)} of the {len(p)} adjacent pairs crossing"
        parts.append(text)
    return {"factHypotheses": join_groups(parts) + "."}


def _facts_convergence(O):
    F = {}
    allnc, half = [], {}
    for lab, key, d in O.runs:
        nc = O.convergence(d)
        h = O.half(d)
        ind_ = pd.read_csv(d / "indices.csv")
        for r in nc.to_dict("records"):
            r.update(key=key, d=d)
            s = ind_[(ind_.output == r["output"]) & (ind_.metric == r["metric"])].copy()
            s["w"] = s.hi - s.lo
            r["widest_input"] = s.sort_values("w").iloc[-1]
            r["largest_input"] = s.sort_values("index").iloc[-1].input
            if h is not None:
                i, b, a = largest_change(ind_, h, r["output"], r["metric"])
                r["change_input"], r["change_from"], r["change_to"] = i, b, a
                infl = s.set_index("input").influential.get(i)
                r["change_influential"] = bool(infl == True)  # noqa: E712
            allnc.append(r)
    main_nc = [r for r in allnc if r["key"] == "main"]
    comp_nc = [r for r in allnc if r["key"] != "main"]
    npairs = len(pd.read_csv(O.E / "convergence_final.csv"))
    ex_ = r"$N=" + f"2^{{{int(np.log2(O.N))}}}" + "$"
    if main_nc and comp_nc:
        F["factConvIntro"] = (f"Neither experiment met every convergence criterion by {ex_}, the largest sample size allowed by the protocol, "
                              "so each run stopped there and the outputs and metrics that had not converged are reported (protocol, Section 6). "
                              r"Table~\ref{tab:convergence} lists them with their statistics.")
    elif main_nc or comp_nc:
        who = "The main experiment" if main_nc else "The companion experiment"
        F["factConvIntro"] = (f"{who} did not meet every convergence criterion by {ex_}, the largest sample size allowed by the protocol, "
                              "so its runs stopped there and the outputs and metrics that had not converged are reported (protocol, Section 6). "
                              r"Table~\ref{tab:convergence} lists them with their statistics.")
    else:
        F["factConvIntro"] = f"Every run met the convergence criteria by {ex_}."

    def by_metric(rows):
        groups = []
        for m in METRICS:
            os_ = [r["output"] for r in rows if r["metric"] == m]
            if os_:
                groups.append(f"the {METRIC_PLURAL[m]} of {and_list(os_)}")
        return join_groups(groups)
    F["factConvMain"] = (f"In the main experiment {len(main_nc)} of the {npairs} pairs of output and metric had not converged: {by_metric(main_nc)}."
                         if main_nc else "In the main experiment every pair of output and metric converged.")
    keys = [key for lab, key, d in O.companions]
    if comp_nc:
        counts = [sum(1 for r in comp_nc if r["key"] == k) for k in keys]
        groups = []
        for m in METRICS:
            phr = []
            outs = [o for o in cp.OUTPUTS if any(r["output"] == o and r["metric"] == m for r in comp_nc)]
            for o in outs:
                ks = [k for k in keys if any(r["output"] == o and r["metric"] == m and r["key"] == k for r in comp_nc)]
                if len(ks) == len(keys):
                    phr.append(f"of {o} in every run")
                elif len(ks) == 1:
                    phr.append(f"of {o} in {RUN_PHRASE[ks[0]]}")
                else:
                    phr.append(f"of {o} in the {and_list(RUN_SHORT[k] for k in ks)} runs")
            if phr:
                groups.append(f"the {METRIC_PLURAL[m]} " + and_list(phr))
        F["factConvComp"] = (f"In the companion experiment {span(min(counts), max(counts))} pairs of each run had not converged: "
                             f"{join_groups(groups)}.")
    else:
        F["factConvComp"] = "In the companion experiment every pair converged."
    allnc_ = main_nc + comp_nc

    def where(r):
        return "" if r["key"] == "main" else f" in {RUN_PHRASE[r['key']]}"
    wid = [r for r in allnc_ if r["widest"] > CRITERIA["widest"]]
    if wid:
        ex_lo, ex_hi = min(r["widest"] for r in wid) - CRITERIA["widest"], max(r["widest"] for r in wid) - CRITERIA["widest"]
        same = [r for r in wid if r["widest_input"].input == r["largest_input"]]
        lows = [r["widest_input"].lo for r in same]
        text = (f"The widest interval exceeded {CRITERIA['widest']:.2f} in {words(len(wid))} {'pairs' if len(wid) > 1 else 'pair'}, "
                f"by {ex_lo:.3f}" + (f" to {ex_hi:.3f}." if len(wid) > 1 else "."))
        if len(same) == len(wid):
            text += (" In each of them it is the interval of the input with the largest index, whose influence is not in question, "
                     f"with lower bounds from {min(lows):.2f} to {max(lows):.2f}." if len(wid) > 1 else
                     f" It is the interval of the input with the largest index, whose lower bound is {lows[0]:.2f}.")
        elif same:
            text += f" In {words(len(same))} of them it is the interval of the input with the largest index."
        F["factConvWidest"] = text
    else:
        F["factConvWidest"] = ""
    scr = [r for r in allnc_ if r["screening"] > CRITERIA["screening"]]
    if scr:
        groups = []
        for m in METRICS:
            items = [f"of {r['output']}{where(r)} ({r['screening']:.3f})" for r in scr if r["metric"] == m]
            if items:
                groups.append(f"the {METRIC_PLURAL[m]} " + and_list(items))
        F["factConvScreening"] = (f"The screening statistic exceeded {CRITERIA['screening']:.2f} in {words(len(scr))} "
                                  f"{'pairs' if len(scr) > 1 else 'pair'}, {join_groups(groups)}.")
    else:
        F["factConvScreening"] = ""
    chg = [r for r in allnc_ if r["change"] > CRITERIA["change"] and "change_input" in r]
    if chg:
        text = (f"The largest change of an index between $N/2$ and $N$ exceeded {CRITERIA['change']:.2f} in {words(len(chg))} "
                f"{'pairs' if len(chg) > 1 else 'pair'}, by at most {max(r['change'] for r in chg) - CRITERIA['change']:.3f}.")
        dumc = [r for r in chg if r["change_input"] in ("X14 dummy", "C7 dummy")]
        other = [r for r in chg if r not in dumc]
        if dumc:
            mets = sorted({r["metric"] for r in dumc})
            declines = all(r["change_to"] < r["change_from"] for r in dumc)
            e = max(dumc, key=lambda r: abs(r["change_to"] - r["change_from"]))
            mm = " or ".join(METRIC_SINGULAR[m] for m in mets)
            if len(dumc) == len(chg):
                lead = f"In {'each of them' if len(chg) > 1 else 'it'} the index that moved is the dummy's {mm}"
            else:
                lead = f"In {words(len(dumc))} of them the index that moved is the dummy's {mm}"
            text += " " + lead + (f", whose bias declines as the number of runs per class grows (from {e['change_from']:.3f} to "
                                  f"{e['change_to']:.3f} for {e['output']}{where(e)})." if declines else ".")
        if other:
            ups = [r["change_to"] - r["change_from"] for r in other]
            verb = "rose" if all(u > 0 for u in ups) else ("fell" if all(u < 0 for u in ups) else "changed")
            mags = [abs(u) for u in ups]
            rng = f"{min(mags):.2f}" if f"{min(mags):.2f}" == f"{max(mags):.2f}" else f"{min(mags):.2f} to {max(mags):.2f}"
            who = "an influential input" if all(r["change_influential"] for r in other) else "an input"
            items = [f"{short(r['change_input'])} for the {METRIC_SINGULAR[r['metric']]} of {r['output']}{where(r)}" for r in other]
            lead = (f"In the other {words(len(other))}" if dumc else ("In each of them" if len(other) > 1 else "In it"))
            text += f" {lead} the index of {who} {verb} by {rng}: {and_list(items)}."
        F["factConvChange"] = text
    else:
        F["factConvChange"] = ""
    hit = [r for r in main_nc if r["output"] == "Y2" or (r["output"] == "Y1" and r["metric"] == "ST")]
    F["factConvHyp"] = ("No confirmatory hypothesis rests on these pairs, since H4 uses Y2 and H5 the total-order indices of Y1, both converged."
                        if not hit else "H4 or H5 rests on a pair that had not converged: " + and_list(f"the {METRIC_SINGULAR[r['metric']]} of {r['output']}" for r in hit) + ".")
    return F


# ------------------------------------------------------------ data facts
RUN_KEY = {"main": "main", "GFS": "GFS", "EVS/WVS": "EVS", "ESS": "ESS", "GFS waves 1-3": "GFSpooled"}
PAIR_KEY = [("S1", "ST"), ("S1", "delta"), ("S1", "ot"), ("ST", "delta"), ("ST", "ot"), ("delta", "ot")]


def _code(name):
    """'X3' for 'X3 position of tau', 'C1' for 'C1 question'."""
    return str(name).split()[0]


HUBER_LABEL = {"Y3": "Kendall's $\\tau_b$ with the published ranking (Y3)", "Y6": "the GDP share (Y6)",
               "Y10": "the anchor's predicted score (Y10)"}


def _huber_sentence(h):
    """The Huber fits that stopped at the iteration limit and what completing
    them would change, in words, from huber_check.json."""
    if h["stopped at the limit"] == 0:
        return f"none of the {h['huber fits']:,} fits stopped there."
    out = h["outputs"]
    whole = [o for o in out if ex.INTEGER[o]]
    moved = [o for o in out if not ex.INTEGER[o] and out[o]["runs changed"] > 0]
    s = (f"{h['stopped at the limit']:,} of the {h['huber fits']:,} fits "
         f"({f(100 * h['stopped at the limit'] / h['huber fits'], 2)}\\%) stopped there. Completed, they would change ")
    parts = []
    if all(out[o]["runs changed"] == 0 for o in whole):
        parts.append("no rank, count or indicator")
    else:
        parts += [f"{o} in {out[o]['runs changed']:,} runs" for o in whole if out[o]["runs changed"] > 0]
    for i, o in enumerate(moved):
        tail = f" of the {h['runs']:,} runs" if i == 0 else " runs"
        parts.append(f"{HUBER_LABEL.get(o, o)} of {out[o]['runs changed']:,}{tail} by at most "
                     f"{fz(float(out[o]['largest change']), 4)}")
    return s + (", ".join(parts[:-1]) + " and " + parts[-1] if len(parts) > 1 else parts[0]) + "."


def data_facts(O):
    """Values of the output folder that the text of the paper may quote, as
    {key: value formatted as in the tables}; the text reads them with
    \\fact{key}, and an unknown key stops the compilation. Keys hold letters,
    digits, colons, dots and hyphens only, with ISO3 codes for countries and
    the codes of inputs (X3, C1) and outputs (Y1, YC1):
      tau:{all,hi,ess}:{k,Q,s2,s2lo,s2hi,tau,taulo,tauhi,gap,ratio}   calibration of tau (X2, X3); ratio: tau over
                                                                   the median standard error of the published means
      mode:{tel,web,setel,seweb}, offset:{ISO3,n,min,max,median}  X6 and X7
      ua:Y:{pub,mean,median,lo,hi,below,above} or ua:Y:{p,plo,phi}   uncertainty of the experiment
      rank:ISO3:{name,pub,median,lo,hi,pfirst,ptop}, ranks:width:{min,q1,median,q3,max},
      whrrange:width:{q1,median,q3}, whrrange:inside   the WHR's published ranges of ranks
      hyp:H:...                                                    the five hypotheses
      comp:RUN:{n,yc1,yc1lo,yc1hi,top,toprank,toplo,tophi,yc3,first,pfirst,yc4,yc4lo,yc4hi,pairs}
      idx:RUN:OUTPUT:METRIC:INPUT[:lo|:hi|:3]                       indices (RUN: main, GFS, EVS, ESS, GFSpooled)
      otpart:OUTPUT:INPUT:{loc,scale,shape}                        parts of the OT index of the experiment
      shift:RUN:OUTPUT:INPUT:LEVEL                                 conditional means (levels numbered from 1; X3, C3: first, last)
      lmean:RUN:OUTPUT:INPUT:LEVEL                                 mean of the output at the level (overall mean plus shift)
      s1sum:RUN:OUTPUT, stsum:RUN:OUTPUT, inter:RUN:OUTPUT         sums of the first-order and total-order indices, and one
                                                                   minus the first, the share of the variance due to interactions
      agree:RUN:OUTPUT:{S1-ST,S1-delta,S1-ot,ST-delta,ST-ot,delta-ot}
      whr:{se,spacing}:{min,median,max}, whr:gap12, whr:score:ISO3     the published scores (public)
      huber:{runs,fits,stopped,share}, huber:Y:{runs,max}             Huber fits at the iteration limit (huber_check.json)"""
    D = {}
    cur = whr.current().sort_values("rank")
    sp = -np.diff(cur.ladder.to_numpy(dtype=float))
    for k, v in [("se", cur.se.to_numpy(dtype=float)), ("spacing", sp)]:
        D.update({f"whr:{k}:min": fz(float(np.min(v)), 3), f"whr:{k}:median": fz(float(np.median(v)), 3),
                  f"whr:{k}:max": fz(float(np.max(v)), 3)})
    D["whr:gap12"] = f(float(sp[0]), 3)
    D.update({f"whr:score:{r.iso3}": f(float(r.ladder), 3) for r in cur.itertuples()})
    for t in O.cal["tau"]:
        lv = t["level_of_x2"]
        k = "hi" if "high" in lv else ("ess" if "ESS" in lv else "all")
        D.update({f"tau:{k}:k": str(t["k"]), f"tau:{k}:Q": f(t["Q"], 1), f"tau:{k}:s2": f(t["sigma2"], 3),
                  f"tau:{k}:s2lo": f(t["sigma2_lo"], 3), f"tau:{k}:s2hi": f(t["sigma2_hi"], 3), f"tau:{k}:tau": f(t["tau"], 2),
                  f"tau:{k}:taulo": f(t["tau_lo"], 2), f"tau:{k}:tauhi": f(t["tau_hi"], 2), f"tau:{k}:gap": f(t["mu"], 2),
                  f"tau:{k}:ratio": f(float(t["tau"]) / float(np.median(cur.se.to_numpy(dtype=float))), 1)})
    m = O.cal["mode"]
    D.update({"mode:tel": f(m["beta_tel"], 3), "mode:web": f(m["beta_web"], 3), "mode:setel": f(m["se"][0], 3),
              "mode:seweb": f(m["se"][1], 3)})
    off = pd.read_csv(O.out / "calibration" / "offsets.csv").dropna(subset=["offset"])
    D.update({f"offset:{r.iso3}": f(r.offset, 2) for r in off.itertuples()})
    D.update({"offset:n": str(len(off)), "offset:min": f(off.offset.min(), 2), "offset:max": f(off.offset.max(), 2),
              "offset:median": f(float(off.offset.median()), 2)})
    # uncertainty of the experiment, with the share of runs below and above the published configuration (percent)
    ua = pd.read_csv(O.E / "uncertainty.csv").set_index("output")
    Z = np.load(O.E / "outputs_AB.npz")
    dig = {"Y1": 0, "Y4": 0, "Y7": 0, "Y8": 0, "Y3": 2, "Y6": 3, "Y10": 2}
    for o in ex.OUTPUTS:
        if o == "Y5":
            continue
        r0 = ua.loc[o]
        if o in ("Y2", "Y9"):
            D.update({f"ua:{o}:p": f(r0.probability, 3), f"ua:{o}:plo": f(r0.p_lo, 3), f"ua:{o}:phi": f(r0.p_hi, 3)})
            continue
        d0 = dig[o]
        y = np.asarray(Z[o], dtype=float).ravel()
        D.update({f"ua:{o}:pub": f(float(r0.published), 3 if o in ("Y10", "Y6") else (2 if d0 else 0)),
                  f"ua:{o}:mean": f(float(r0["mean"]), 2 if d0 < 3 else 3), f"ua:{o}:median": f(float(r0.q50), d0),
                  f"ua:{o}:lo": f(float(r0["q2.5"]), d0), f"ua:{o}:hi": f(float(r0["q97.5"]), d0),
                  f"ua:{o}:below": f(100 * float(np.mean(y < r0.published)), 1),
                  f"ua:{o}:above": f(100 * float(np.mean(y > r0.published)), 1)})
    rk = pd.read_csv(O.E / "ranks.csv")
    for r in rk.itertuples():
        D.update({f"rank:{r.iso3}:name": esc(r.country), f"rank:{r.iso3}:pub": str(int(r.published)),
                  f"rank:{r.iso3}:median": f(float(r.rank_median), 0), f"rank:{r.iso3}:lo": str(int(r.rank_lo)),
                  f"rank:{r.iso3}:hi": str(int(r.rank_hi)), f"rank:{r.iso3}:pfirst": f(float(r.p_first), 3),
                  f"rank:{r.iso3}:ptop": f(float(r.p_top10), 2)})
    w = rk.rank_hi.astype(int) - rk.rank_lo.astype(int)
    D.update({f"ranks:width:{k}": str(int(round(float(v)))) for k, v in
              [("min", w.min()), ("q1", w.quantile(0.25)), ("median", w.median()), ("q3", w.quantile(0.75)), ("max", w.max())]})
    # the ranges of ranks that the WHR publishes, beside the intervals over the runs (outside the protocol)
    rr = whr.rank_ranges().set_index("rank").reindex(rk.published.astype(int))
    wp = pd.Series(rr.range_hi.to_numpy() - rr.range_lo.to_numpy())
    inside = int(((rk.rank_lo.to_numpy() <= rr.range_lo.to_numpy()) & (rk.rank_hi.to_numpy() >= rr.range_hi.to_numpy())).sum())
    D.update({f"whrrange:width:{k}": str(round(float(v))) for k, v in
              [("q1", wp.quantile(0.25)), ("median", wp.median()), ("q3", wp.quantile(0.75))]})
    D["whrrange:inside"] = f"all {len(rk)}" if inside == len(rk) else f"{inside} of the {len(rk)}"
    # hypotheses
    H = O.hyp
    for i, st in enumerate(H["H1"]["statistics"]):
        k = {"Spearman": "rho", "Kendall tau-b": "kt", "top-down": "td"}[st]
        D.update({f"hyp:H1:{k}": f(H["H1"]["point"][i]), f"hyp:H1:{k}lo": f(H["H1"]["lo"][i]), f"hyp:H1:{k}hi": f(H["H1"]["hi"][i])})
    nc, npairs = sum(q["crossing"] for q in H["H2"]["pairs"]), len(H["H2"]["pairs"])
    D.update({"hyp:H2:cross": str(nc), "hyp:H2:pairs": str(npairs), "hyp:H2:share": f(nc / npairs)})
    D.update({"hyp:H3:tau": f(H["H3"]["tau"]), "hyp:H3:lo": f(H["H3"]["tau_lo"]), "hyp:H3:hi": f(H["H3"]["tau_hi"])})
    D.update({"hyp:H4:p": f(H["H4"]["point"], 3), "hyp:H4:lo": f(H["H4"]["lo"], 3), "hyp:H4:hi": f(H["H4"]["hi"], 3)})
    D.update({"hyp:H5:diff": f(H["H5"]["point"]), "hyp:H5:lo": f(H["H5"]["lo"]), "hyp:H5:hi": f(H["H5"]["hi"]),
              "hyp:H5:input": _code(ex.INPUTS[H["H5"]["largest_input"]][0])})
    D.update({f"hyp:{h}:gridshare": f(H[h]["share"]) for h in ["H1", "H2", "H3", "H4"]})
    # companion experiment
    for lab, key, d in O.companions:
        k = RUN_KEY[key]
        u = pd.read_csv(d / "uncertainty.csv").set_index("output")
        r_ = pd.read_csv(d / "ranks.csv")
        top = r_.sort_values("published").iloc[0]
        fq = r_.sort_values("p_first", ascending=False).iloc[0]
        y1, y3, y4 = u.loc["YC1"], u.loc["YC3"], u.loc["YC4"]
        D.update({f"comp:{k}:n": str(len(r_)), f"comp:{k}:yc1": f(float(y1.q50)), f"comp:{k}:yc1lo": f(float(y1["q2.5"])),
                  f"comp:{k}:yc1hi": f(float(y1["q97.5"])), f"comp:{k}:top": esc(O.names[top.iso3]),
                  f"comp:{k}:toprank": str(int(top.rank_median)), f"comp:{k}:toplo": str(int(top.rank_lo)),
                  f"comp:{k}:tophi": str(int(top.rank_hi)), f"comp:{k}:yc3": f(float(y3.probability), 3),
                  f"comp:{k}:first": esc(O.names[fq.iso3]), f"comp:{k}:pfirst": f(float(fq.p_first)),
                  f"comp:{k}:yc4": str(int(y4.q50)), f"comp:{k}:yc4lo": str(int(y4["q2.5"])),
                  f"comp:{k}:yc4hi": str(int(y4["q97.5"])), f"comp:{k}:pairs": f"{comb(len(r_), 2):,}"})
    # indices, parts of the OT index, conditional means and agreement of every run
    for lab, key, d in O.runs:
        k = RUN_KEY[key]
        for r in pd.read_csv(d / "indices.csv").to_dict("records"):
            if r["metric"] in ("loc", "scale", "shape"):
                if key == "main":
                    D[f"otpart:{r['output']}:{_code(r['input'])}:{r['metric']}"] = f(float(r["index"]), 3)
                continue
            b = f"idx:{k}:{r['output']}:{r['metric']}:{_code(r['input'])}"
            D.update({b: f(float(r["index"]), 2), b + ":3": f(float(r["index"]), 3), b + ":lo": f(float(r["lo"]), 2),
                      b + ":hi": f(float(r["hi"]), 2)})
        ix = pd.read_csv(d / "indices.csv")
        for o in ix.output.unique():
            s1 = float(ix[(ix.output == o) & (ix.metric == "S1")]["index"].sum())
            st = float(ix[(ix.output == o) & (ix.metric == "ST")]["index"].sum())
            D.update({f"s1sum:{k}:{o}": fz(s1, 2), f"stsum:{k}:{o}": fz(st, 2), f"inter:{k}:{o}": fz(1 - s1, 2)})
        sh = pd.read_csv(d / "shifts.csv")
        sh["class"] = sh["class"].astype(str)
        um = pd.read_csv(d / "uncertainty.csv").set_index("output")
        for (o, name), g in sh.groupby(["output", "input"]):
            dg = SHIFT_DIGITS.get(o, 3)
            # the mean of the output at the level: its overall mean (a probability for indicators) plus the shift
            mu = np.nan
            if o in um.index:
                mu = float(um.loc[o, "probability"]) if not pd.isna(um.loc[o, "probability"]) else float(um.loc[o, "mean"])
            kind = {x[0]: x[1] for x in O.inputs(key, d)}.get(name)
            if kind == "continuous":
                g = g.assign(c=g["class"].astype(int)).sort_values("c")
                for pos, j in [("first", 0), ("last", -1)]:
                    D[f"shift:{k}:{o}:{_code(name)}:{pos}"] = fz(float(g["shift"].iloc[j]), dg)
                    D[f"lmean:{k}:{o}:{_code(name)}:{pos}"] = fz(mu + float(g["shift"].iloc[j]), dg)
                continue
            labels = ex.LEVEL_LABELS.get(name) if key == "main" else None
            for c, v in zip(g["class"], g["shift"]):
                lev = labels.index(c) + 1 if labels and c in labels else c
                D[f"shift:{k}:{o}:{_code(name)}:{lev}"] = fz(float(v), dg)
                D[f"lmean:{k}:{o}:{_code(name)}:{lev}"] = fz(mu + float(v), dg)
        ag = pd.read_csv(d / "agreement_by_output.csv")
        for o in ag.output.unique():
            mm = ag[ag.output == o].set_index("metric")
            for a_, b_ in PAIR_KEY:
                v = mm.loc[a_, b_] if a_ in mm.index and b_ in mm.columns else np.nan
                if not pd.isna(v):
                    D[f"agree:{k}:{o}:{a_}-{b_}"] = f(float(v))
    hc = O.E / "huber_check.json"
    if hc.exists():
        h = json.loads(hc.read_text())
        D.update({"huber:runs": f"{h['runs']:,}", "huber:fits": f"{h['huber fits']:,}",
                  "huber:stopped": f"{h['stopped at the limit']:,}",
                  "huber:share": f(100 * h["stopped at the limit"] / h["huber fits"], 2)})
        for o, v in h["outputs"].items():
            D[f"huber:{o}:runs"] = f"{v['runs changed']:,}"
            D[f"huber:{o}:max"] = fz(float(v["largest change"]), 4)
        D["huber:sentence"] = _huber_sentence(h)
    bad = [k for k in D if not re.fullmatch(r"[A-Za-z0-9:.\-]+", k)]
    if bad:
        raise ValueError(f"keys of data facts outside the allowed characters: {bad[:5]}")
    return D


def write_facts(F, P, beyond=False, D=None):
    lines = ["% Numbers and result-dependent phrases quoted in the text, written by scripts/50_results.py"]
    # \fact{key}: a value of the output folder (data_facts); an unknown key stops the compilation
    lines += [r"\makeatletter", r"\newcommand{\factdef}[2]{\@namedef{fact@#1}{#2}}",
              r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\PackageError{facts}{Unknown fact #1}{The key is not in facts.tex}}{\@nameuse{fact@#1}}}",
              r"\makeatother"]
    lines += [rf"\factdef{{{k}}}{{{v}}}" for k, v in (D or {}).items()]
    lines += [r"\newif\ifbeyond"] + ([r"\beyondtrue"] if beyond else [])      # the exploratory section beyond the cap
    lines += [rf"\newcommand{{\{k}}}{{{v}}}" for k, v in F.items()]
    (P / "facts.tex").write_text("\n".join(lines) + "\n")


# ------------------------------------------------------- beyond the cap (exploratory)
def _beyond_runs(O, B):
    """The runs carried beyond the cap (scripts/60_beyond_the_cap.py): label,
    key, confirmatory folder and continuation folder."""
    if B is None:
        return []
    B = Path(B)
    return [(lab, key, d, B / d.relative_to(O.out)) for lab, key, d in O.runs if (B / d.relative_to(O.out) / "run.json").exists()]


def _pow2(n):
    return f"2^{{{int(round(np.log2(n)))}}}"


def _run_name(key, lab=None):
    return "the main experiment" if key == "main" else RUN_PHRASE[key]


def _pair(o, m):
    return f"the {METRIC_SINGULAR[m]} of {o}"


def _beyond_steps(d, b):
    """Statistics of every output and metric at every N, the replay of the
    confirmatory run (convergence_steps.csv) followed by its continuation."""
    return pd.concat([pd.read_csv(d / "convergence_steps.csv"), pd.read_csv(b / "convergence_steps.csv")], ignore_index=True)


def _beyond_history(d, b):
    return pd.concat([pd.read_csv(d / "convergence_history.csv"), pd.read_csv(b / "convergence_history.csv")], ignore_index=True)


def tab_beyond(O, P, R):
    rows = []
    for lab, key, d, b in R:
        run = json.loads((b / "run.json").read_text())
        last = pd.read_csv(b / "convergence.csv").iloc[-1]
        st = pd.read_csv(b / "convergence_steps.csv")
        st = st[st.N == run["N"]]
        fl = fails(last)
        cellf = lambda c, v: (r"\textbf{" + f(v, 3) + "}") if c in fl else f(v, 3)  # noqa: E731
        left = [f"{r.output} {METRIC[r.metric]} ({', '.join(CRIT_SHORT[c] for c in fails(r._asdict()))})"
                for r in st[~st.converged.astype(bool)].itertuples()]
        rows.append([lab, f"${_pow2(run['N'])}$", f"at ${_pow2(run['N'])}$" if run["converged"] else "no",
                     cellf("widest", last.widest), cellf("screening", last.screening), cellf("ranking", last.ranking),
                     cellf("change", last.change), ("; ".join(left) if len(left) <= 6 else f"{len(left)} of {len(st)}") if left else "none"])
    note = (r"Exploratory, not part of the preregistered analysis (DEVIATIONS.md): each run was carried past the cap of the protocol with the same Sobol' points, seeds, bootstrap counts and stopping rule, up to $N=2^{19}$, and stopped at the first $N$ at which every output and metric met the four criteria (widest interval at most 0.05, screening at most 0.05, ranking statistic below 1, largest change between $N/2$ and $N$ at most 0.02). Statistics above their thresholds in bold. ")
    if degenerate(O):
        note += f"YC3 is constant in {degenerate(O)} and is left out of their statistics. "
    note += "The GFS waves 1--3 run is exploratory in the protocol too."
    table(P, "tab_beyond", r"Exploratory continuation beyond the cap of the protocol: for each run, the last base sample size $N$ reached, whether all four criteria of \citet{sarrazin2016} were met there, the largest value of each statistic over the outputs and metrics at that size, and the pairs left with the criteria they missed.",
          "tab:beyond", ["Run", "Last $N$", "Criteria met", "Widest", "Screening", "Ranking", "Change", "Pairs left (criterion missed)"], rows,
          r"lllrrrr>{\raggedright\arraybackslash}p{3.6cm}", note=note, size=r"\scriptsize", colsep="4pt")


CRIT_SHORT = {"widest": "width", "screening": "screening", "ranking": "ranking", "change": "change"}
STAT_NAME = {"widest": "widest interval", "screening": "screening statistic", "ranking": "ranking statistic",
             "change": "largest change between $N/2$ and $N$"}


def fig_convergence_beyond(O, P, R):
    """Figure of convergence of every run (fig_convergence) carried on beyond
    the cap: the continuation dashed with open markers, the cap dotted."""
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    plt = _style()
    H = [(lab, key, pd.read_csv(d / "convergence.csv"), pd.read_csv(b / "convergence.csv"),
          int(json.loads((d / "run.json").read_text())["N"])) for lab, key, d, b in R]
    Ns = sorted({int(n) for *_, h, g, cap in H for n in list(h.N) + list(g.N)})
    cap = max(c for *_, c in H)
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.6), sharex=True, layout="constrained")
    for ax, (c, thr), letter in zip(axs.flat, CRITERIA.items(), "abcd"):
        vals = [thr]
        for lab, key, h, g, _ in H:
            col, mk, lw, ms = RUN_STYLE[key]
            z = 4 if key == "main" else 3
            s = h[["N", c]].dropna()
            s = s[s[c] > 0]
            ax.plot(s.N, s[c], color=col, marker=mk, lw=lw, ms=ms, mec="white", mew=0.4, zorder=z)
            t = pd.concat([h[["N", c]].tail(1), g[["N", c]]]).dropna()
            t = t[t[c] > 0]
            ax.plot(t.N, t[c], color=col, lw=lw, ls=(0, (3, 2)), zorder=z)
            u = g[["N", c]].dropna()
            u = u[u[c] > 0]
            ax.plot(u.N, u[c], color=col, marker=mk, ms=ms, mfc="white", mec=col, mew=0.9, ls="none", zorder=z + 1)
            vals += list(s[c]) + list(t[c])
        ax.axhline(thr, color=GREY, ls=(0, (4, 2.5)), lw=0.9, zorder=2)
        ax.axvline(cap, color="#9A9A9A", lw=0.8, ls=":", zorder=1)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        lo, hi = min(vals) / 1.4, max(vals) * 1.4
        ax.set_ylim(lo, hi)
        _log_ticks(ax, lo, hi)
        ax.set_title(CRIT_TITLE[c])
        panel_letter(ax, letter, dx=-0.15)
    ax = axs.flat[0]
    ax.xaxis.set_major_locator(FixedLocator(Ns))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$2^{{{int(round(np.log2(v)))}}}$"))
    ax.set_xlim(Ns[0] / 1.3, Ns[-1] * 1.3)
    handles = [Line2D([], [], color=RUN_STYLE[key][0], marker=RUN_STYLE[key][1], lw=RUN_STYLE[key][2], ms=RUN_STYLE[key][3],
                      mec="white", mew=0.4, label=lab.replace("--", "\u2013")) for lab, key, *_ in H]
    handles += [Line2D([], [], color=GREY, ls=(0, (4, 2.5)), lw=0.9, label="Threshold"),
                Line2D([], [], color="#555555", ls=(0, (3, 2)), marker="o", mfc="white", mec="#555555", ms=3.6,
                       label="Beyond the cap (exploratory)"),
                Line2D([], [], color="#9A9A9A", lw=0.8, ls=":", label="Cap of the protocol")]
    fig.legend(handles=handles, loc="outside upper center", ncol=4)
    fig.supxlabel("Base sample size $N$", fontsize=STYLE["axes.labelsize"])
    fig.supylabel("Largest value over the outputs and metrics of the run", fontsize=STYLE["axes.labelsize"])
    _save(fig, P, "fig_beyond.pdf", plt)


def _facts_beyond(O, R):
    """The numbers and phrases of the exploratory section beyond the cap."""
    F = {}
    if not R:
        return F
    ds = [json.loads((b / "continuation_check.json").read_text())["largest difference of its point estimates from the saved ones"] for *_, b in R]
    F["factBeyondCheck"] = ("Each continuation reproduced the point estimates of its confirmatory run at the cap "
                            + ("exactly" if max(ds) == 0 else f"to within {max(ds):.0e}") + " before going on.")
    runs = {key: json.loads((b / "run.json").read_text()) for lab, key, d, b in R}
    met = {}
    for lab, key, d, b in R:
        if runs[key]["converged"]:
            met.setdefault(int(runs[key]["N"]), []).append(_run_name(key))
    groups = sorted(met.items(), reverse=True)
    phrases = [f"{and_list(v)} met all four criteria at $N={_pow2(n)}$" if i == 0 else f"{and_list(v)} at ${_pow2(n)}$"
               for i, (n, v) in enumerate(groups)]
    notmet = [lab_key for lab_key in R if not runs[lab_key[1]]["converged"]]
    top = max(int(r["N"]) for r in runs.values())
    s_ = and_list(phrases)
    if notmet:
        names = and_list(_run_name(k) for _, k, _, _ in notmet)
        s_ = (s_ + f", whereas {names} had not met them at $N={_pow2(top)}$") if s_ else \
            f"{'None of the runs' if len(notmet) > 1 else names} had met all four criteria at $N={_pow2(top)}$"
    F["factBeyondMet"] = s_[0].upper() + s_[1:] + "."
    # the pairs of the main experiment that had missed the criteria at the cap
    main = [r for r in R if r[1] == "main"]
    txt = ""
    if main:
        lab, key, d, b = main[0]
        missed = json.loads((d / "run.json").read_text())["not converged"]
        st = _beyond_steps(d, b)
        cap = int(json.loads((d / "run.json").read_text())["N"])
        when = {}
        for pr in missed:
            o, m = pr.split()
            q = st[(st.output == o) & (st.metric == m) & (st.N > cap)].sort_values("N")
            ok = q.converged.astype(bool).to_numpy()
            if ok.size and ok[-1]:
                i = len(ok) - 1
                while i > 0 and ok[i - 1]:
                    i -= 1
                when.setdefault(int(q.N.iloc[i]), []).append(_pair(o, m))
        if when:
            txt = ("In the main experiment, the pairs that had missed the criteria at the cap met them from "
                   + and_list(f"${_pow2(n)}$ ({and_list(v)})" for n, v in sorted(when.items())) + ".")
    F["factBeyondPairs"] = txt
    # the pairs left, the rate of the widest interval and the drift of delta
    left, ratios, deltas, proj = [], [], [], []
    for lab, key, d, b in R:
        h = pd.concat([pd.read_csv(d / "convergence.csv").tail(1), pd.read_csv(b / "convergence.csv")])
        w = h.widest.to_numpy(float)
        ratios += list(w[1:] / w[:-1])
        if runs[key]["converged"]:
            continue
        n = int(runs[key]["N"])
        st = _beyond_steps(d, b)
        q = st[(st.N == n) & ~st.converged.astype(bool)]
        items = []
        for r in q.itertuples():
            cs = fails(r._asdict())
            items.append(_pair(r.output, r.metric) + f" missed the criterion{'s' if len(cs) > 1 else ''} on " + and_list(
                f"the {STAT_NAME[c]} ({f(getattr(r, c), 3)})" for c in cs))
            if r.metric == "delta" and "change" in cs:
                deltas.append((key, d, b, r.output, n))
            if "widest" in cs:
                w_ = st[(st.output == r.output) & (st.metric == r.metric)].sort_values("N").widest.to_numpy(float)
                if len(w_) > 1 and w_[-2] > 0:
                    proj.append((key, r.output, r.metric, w_[-1], w_[-1] ** 2 / w_[-2], 2 * n))
        if len(items) > 4:
            left.append(f"In {_run_name(key)} {words(len(items))} pairs were left at $N={_pow2(n)}$ (Table~\\ref{{tab:beyond}}).")
        elif items:
            left.append(f"In {_run_name(key)} {words(len(items))} pair{'s' if len(items) > 1 else ''} "
                        f"{'were' if len(items) > 1 else 'was'} left at $N={_pow2(n)}$: "
                        + (", and ".join(items) if len(items) == 2 else and_list(items)) + ".")
    F["factBeyondLeft"] = " ".join(left)
    ratios = np.array([x for x in ratios if np.isfinite(x) and x > 0])
    rate = (f"Past the cap, the widest interval kept narrowing by a factor of {f(ratios.min(), 2)} to {f(ratios.max(), 2)} at each doubling of $N$, "
            r"against the factor $1/\sqrt{2}\approx0.71$ by which a bootstrap interval narrows when the sample doubles." if ratios.size else "")
    for key, o, m, w, wp, n2 in proj[:2]:
        rate += (f" At the rate of its last doubling, the widest interval of {_pair(o, m)} in {_run_name(key)} ({f(w, 3)}) "
                 f"would be about {f(wp, 3)} at $N={_pow2(n2)}$.")
    F["factBeyondRate"] = rate
    dtxt = []
    for key, d, b, o, n in deltas:
        st = _beyond_steps(d, b)
        cap = int(json.loads((d / "run.json").read_text())["N"])
        seq = st[(st.output == o) & (st.metric == "delta") & (st.N >= cap)].sort_values("N")
        h = _beyond_history(d, b)
        x = h[(h.output == o) & (h.N.isin([n // 2, n]))].pivot_table(index=["metric", "input"], columns="N", values="index")
        ch = (x[n] - x[n // 2]).abs()
        top = ch.loc["delta"].sort_values(ascending=False)
        who = top.index[0]
        ot = ch.loc["ot"].max() if "ot" in ch.index.get_level_values(0) else np.nan
        dum = O.dummy(key)
        if len(deltas) > 3:
            continue
        nxt = top.index[1] if len(top) > 1 else None
        dtxt.append(f"From the cap to $N={_pow2(n)}$, the largest change of the $\\delta$ of {o} between $N/2$ and $N$ was {and_list(f(v, 3) for v in seq.change)} at successive doublings. "
                    + f"At the last size it was that of {('the dummy ' + short(who) + ' itself') if who == dum else short(who)} ({f(top.iloc[0], 3)})"
                    + (f", followed by {short(nxt)} ({f(top.iloc[1], 3)})" if nxt is not None else "")
                    + f", whereas the largest change of an optimal-transport index of {o} between the same sizes was "
                    + ("below 0.001." if ot < 0.0005 else f"{f(ot, 3)}."))
    for lab, key, d, b in R:
        if key != "main":
            continue
        cap = int(json.loads((d / "run.json").read_text())["N"])
        st = _beyond_steps(d, b)
        h = _beyond_history(d, b)
        n = int(runs[key]["N"])
        for pr in json.loads((d / "run.json").read_text())["not converged"]:
            o, m = pr.split()
            if m != "delta":
                continue
            q = st[(st.output == o) & (st.metric == "delta") & (st.N >= cap)].sort_values("N")
            if not q.converged.astype(bool).iloc[-1]:
                continue
            x = h[(h.output == o) & (h.metric == "delta")].pivot_table(index="input", columns="N", values="index")
            who = (x[n] - x[n // 2]).abs().sort_values(ascending=False).index[0]
            dtxt.append(f"In the main experiment the $\\delta$ of {o} met the change criterion as its largest change between $N/2$ and $N$ shrank from "
                        f"{f(q.change.iloc[0], 3)} at the cap to {f(q.change.iloc[-1], 3)} at $N={_pow2(n)}$, although the index of {short(who)}, which changed most at the last size, "
                        f"{'rose' if x.loc[who, n] > x.loc[who, cap] else 'fell'} from {f(x.loc[who, cap], 3)} to {f(x.loc[who, n], 3)} over the same sizes.")
    F["factBeyondDelta"] = " ".join(dtxt)
    return F

# ------------------------------------------------------------------ write
def write(out, paper, beyond=None, text=None, edition="named"):
    """Write the tables, figures and facts of the paper and copy its template;
    beyond, if given, is the folder of the exploratory runs beyond the cap
    (scripts/60_beyond_the_cap.py), reported in a section of its own, text the
    folder of the parts of the text that state findings (TEXT_PARTS, as .tex
    files), which the template reads from paper/text/, and edition one of
    EDITIONS."""
    O = Outputs(out)
    P = Path(paper)
    (P / "tables").mkdir(parents=True, exist_ok=True)
    (P / "figures").mkdir(parents=True, exist_ok=True)
    tables(O, P)
    fig_distributions(O, P)
    fig_ranks(O, P)
    fig_indices(O, P)
    fig_shifts_main(O, P)
    if O.companions:
        fig_shifts_companion(O, P)
    fig_convergence(O, P)
    for m in METRICS:
        fig_conv_indices_main(O, P, m)
    if O.companions:
        for o in ["YC1", "YC4"]:
            fig_conv_indices_companion(O, P, o)
    R = _beyond_runs(O, beyond)
    F = facts(O)
    if R:
        tab_beyond(O, P, R)
        fig_convergence_beyond(O, P, R)
        F.update(_facts_beyond(O, R))
    write_facts(F, P, beyond=bool(R), D=data_facts(O))
    for f in MANUSCRIPT:
        shutil.copyfile(f, P / f.name)
    write_edition(P, edition)
    if text is not None:
        copy_text(text, P)
    return sorted(str(p.relative_to(P)) for p in P.rglob("*") if p.is_file())


def write_edition(paper, edition, date=None):
    """Give the paper folder the identity and the layout of an edition:
    identity.tex and deposits.bib, copies of the templates of that identity,
    and edition.tex. The preprint carries its date (today unless given) and
    says that it has not been peer reviewed."""
    identity, review = EDITIONS[edition]
    P = Path(paper)
    shutil.copyfile(TEMPLATES / f"identity_{identity}.tex", P / "identity.tex")
    shutil.copyfile(TEMPLATES / f"deposits_{identity}.bib", P / "deposits.bib")
    date = date or datetime.datetime.now().astimezone().date()
    line = "" if review else f"Preprint, {date.day} {date:%B %Y}, not peer reviewed"
    (P / "edition.tex").write_text(
        f"% layout of the edition, written by scripts/50_results.py (--edition {edition})\n"
        f"\\newif\\ifreview\\review{'true' if review else 'false'}\n"
        f"\\newcommand{{\\paperdate}}{{{line}}}\n"
        f"\\newcommand{{\\thisjournal}}{{{'this journal' if review else 'Social Indicators Research'}}}\n")


def copy_text(text, paper):
    """Copy the parts of the text that state findings (TEXT_PARTS, as .tex
    files of the folder text) into paper/text/, refusing any other file name."""
    parts = sorted(Path(text).glob("*.tex"))
    unknown = [p.stem for p in parts if p.stem not in TEXT_PARTS]
    if unknown:
        raise ValueError(f"unknown parts of the text in {text}: {unknown}; expected some of {TEXT_PARTS}")
    (Path(paper) / "text").mkdir(parents=True, exist_ok=True)
    for p in parts:
        shutil.copyfile(p, Path(paper) / "text" / p.name)
    return [p.stem for p in parts]


def compile_paper(paper, latexmk="latexmk"):
    """Compile the paper and its Supplementary Material in the paper folder.
    Each reads the labels of the other from its .aux file (xr-hyper), so the
    supplement is compiled first, whose own labels do not depend on the paper,
    then the paper, then the supplement again with the paper's labels. Returns
    the two PDF files."""
    P = Path(paper)
    for doc, force in [("supplement", False), ("manuscript", False), ("supplement", True), ("manuscript", True)]:
        subprocess.run([latexmk, "-pdf", "-interaction=nonstopmode", "-halt-on-error", *(["-g"] if force else []),
                        f"{doc}.tex"], cwd=P, check=True, stdout=subprocess.DEVNULL)
    return [P / f"{d}.pdf" for d in DOCUMENTS]


def placement(paper):
    """The generated tables and figures that the templates and the text of the
    paper folder do not read, and those they read more than once."""
    P = Path(paper)
    src = "".join((P / f"{d}.tex").read_text() for d in DOCUMENTS) + "".join(p.read_text() for p in sorted((P / "text").glob("*.tex")))
    src = "\n".join(re.sub(r"(?<!\\)%.*", "", line) for line in src.splitlines())     # comments do not count
    used = re.findall(r"\\input\{tables/(\w+)\}", src) + re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{figures/(\w+)\.pdf\}", src)
    made = {p.stem for p in (P / "tables").glob("*.tex")} | {p.stem for p in (P / "figures").glob("*.pdf")}
    missing = sorted(made - set(used))
    twice = sorted({u for u in used if used.count(u) > 1})
    return missing, twice
