"""Tables of the uncertainty and sensitivity analyses (protocol, Sections 5.1,
5.3 and 6), and LaTeX output.

Uncertainty analysis, on the 2N points of A and B: probabilities of the
indicator outputs with percentile bootstrap intervals over the base rows,
and the mean, standard deviation and 2.5%, 50% and 97.5% quantiles of the
other outputs (each component of a vector output), with the value of the
published configuration.

Sensitivity analysis: every index with its 95% percentile bootstrap
interval; an input is influential for an output and metric when the lower
bound of its interval exceeds the upper bound of the dummy's. The orders of
importance of the inputs other than the seeds are compared across metrics for
each output, and across outputs for each metric, by the top-down correlation.
"""
import numpy as np
import pandas as pd

from . import sensitivity
from .hypotheses import top_down

METRICS = ["S1", "ST", "delta", "ot"]
OT_PARTS = ["loc", "scale", "shape"]


def index_table(res, inputs, dummy):
    names = [n for n, _, _ in inputs]
    di = names.index(dummy)
    rows = []
    for o, fams in res.items():
        for f, (point, reps) in fams.items():
            ok = ~np.isnan(point)
            lo = np.full(len(names), np.nan)
            hi = np.full(len(names), np.nan)
            lo[ok] = np.percentile(reps[:, ok], 2.5, axis=0)
            hi[ok] = np.percentile(reps[:, ok], 97.5, axis=0)
            for i, n in enumerate(names):
                if not ok[i]:
                    continue
                infl = bool(lo[i] > hi[di]) if (f in METRICS and i != di and ok[di]) else None
                rows.append({"output": o, "metric": f, "input": n, "index": point[i], "lo": lo[i], "hi": hi[i],
                             "influential": infl})
    return pd.DataFrame(rows)


def agreement(res, inputs, metrics=METRICS):
    """Top-down correlations of the importance orders: dict output -> metric
    by metric matrix, and dict metric -> output by output matrix."""
    keep = [i for i, (_, kind, _) in enumerate(inputs) if kind != "seed"]
    outs = list(res)
    by_output = {}
    for o in outs:
        m = pd.DataFrame(np.nan, index=metrics, columns=metrics)
        for a in metrics:
            for b in metrics:
                x, y = res[o][a][0][keep], res[o][b][0][keep]
                if np.isfinite(x).all() and np.isfinite(y).all():
                    m.loc[a, b] = top_down(x, y)
        by_output[o] = m
    by_metric = {}
    for f in metrics:
        m = pd.DataFrame(np.nan, index=outs, columns=outs)
        for a in outs:
            for b in outs:
                x, y = res[a][f][0][keep], res[b][f][0][keep]
                if np.isfinite(x).all() and np.isfinite(y).all():
                    m.loc[a, b] = top_down(x, y)
        by_metric[f] = m
    return by_output, by_metric


def shifts_table(shifts, inputs, level_labels=None):
    """Signed class-mean shifts (class mean minus overall mean) by output,
    input and class."""
    rows = []
    for o, per_input in shifts.items():
        for i, (name, kind, _) in enumerate(inputs):
            sh = np.atleast_1d(per_input[i])
            if kind == "seed" or np.isnan(sh).all():
                continue
            labels = (level_labels or {}).get(name)
            for c, v in enumerate(sh):
                rows.append({"output": o, "input": name, "class": labels[c] if labels and kind == "categorical"
                             else c + 1, "shift": v})
    return pd.DataFrame(rows)


def ua_table(Y, published=None, indicators=(), R=1000, seed=20261218):
    """Uncertainty analysis of the outputs Y (dict output -> (k + 2, N) or
    (k + 2, N, d) arrays, blocks A and B used)."""
    rows = []
    for o, y in Y.items():
        y = np.asarray(y, float)
        A, B = y[0], y[1]
        N = A.shape[0]
        comps = [None] if A.ndim == 1 else range(A.shape[1])
        for c in comps:
            a = A if c is None else A[:, c]
            b = B if c is None else B[:, c]
            v = np.concatenate([a, b])
            pub = None
            if published is not None and o in published:
                pub = float(np.atleast_1d(published[o])[0 if c is None else c])
            r = {"output": o if c is None else f"{o}[{c + 1}]", "mean": v.mean(), "sd": v.std(),
                 "q2.5": np.percentile(v, 2.5), "q50": np.percentile(v, 50), "q97.5": np.percentile(v, 97.5),
                 "published": pub}
            if o in indicators:
                reps = np.concatenate([blk @ (a + b) / (2 * N) for blk in sensitivity.bootstrap_rows(N, R, seed)])
                r.update({"probability": v.mean(), "p_lo": np.percentile(reps, 2.5),
                          "p_hi": np.percentile(reps, 97.5)})
            rows.append(r)
    return pd.DataFrame(rows)


def rank_table(ranks, iso3, names=None):
    """Rank intervals of every country from ranks (runs, countries)."""
    q = np.percentile(ranks, [2.5, 50, 97.5], axis=0)
    return pd.DataFrame({"iso3": iso3, "country": names if names is not None else iso3,
                         "published": np.arange(1, len(iso3) + 1), "rank_lo": q[0], "rank_median": q[1],
                         "rank_hi": q[2], "p_first": (ranks == 1).mean(axis=0),
                         "p_top10": (ranks <= 10).mean(axis=0)})


def history_table(history):
    return pd.DataFrame([{k: (", ".join(v) if isinstance(v, list) else v) for k, v in h.items()} for h in history])


# --------------------------------------------------------------------- LaTeX
def _fmt(v, digits):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (int, np.integer)):
        return str(v)
    if isinstance(v, (float, np.floating)):
        return f"{v:.{digits}f}"
    return str(v).replace("&", r"\&").replace("%", r"\%").replace("_", r"\_")


def latex(df, caption, label, digits=3, columns=None):
    """A booktabs table with the caption on top."""
    cols = list(df.columns) if columns is None else columns
    align = "".join("l" if df[c].dtype == object else "r" for c in cols)
    head = " & ".join(_fmt(c, digits) for c in cols) + r" \\"
    body = [" & ".join(_fmt(v, digits) for v in row) + r" \\" for row in df[cols].itertuples(index=False)]
    return "\n".join([r"\begin{table}[htbp]", r"\centering", rf"\caption{{{caption}}}\label{{{label}}}",
                      r"\small", rf"\begin{{tabular}}{{{align}}}", r"\toprule", head, r"\midrule", *body,
                      r"\bottomrule", r"\end{tabular}", r"\end{table}"]) + "\n"
