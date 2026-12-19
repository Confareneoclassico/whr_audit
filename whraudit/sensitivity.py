"""Sensitivity analysis of the experiments (protocol, Section 6).

Design. A scrambled Sobol' sequence of dimension 2k (scipy: LMS scrambling and
digital shift) gives the base matrices A and B; the scheme of Saltelli (2010)
adds A_B^(i), A with column i taken from B, for each input i, so that
(k + 2) N runs are made. N = 2^m doubles by taking the next points of the
same sequence, so the runs already made are kept.

Variance-based indices: first order by the estimator of Saltelli et al.
(2010), total order by that of Jansen (1999). For a vector output, the
aggregated indices of Gamboa et al. (2014): numerators and variances are
summed over the components.

Given-data indices, on the 2N points of A and B. Each input is split into
classes: one per level for a categorical input, M classes of equal probability
for a continuous one, M = floor((2N)^(1/3)) computed exactly (M/2 and 2M as
checks). The seeds
get no given-data index. Delta (Borgonovo 2007) uses probability mass
functions for integer-valued outputs and Gaussian kernel densities otherwise.
The optimal-transport index of Borgonovo, Figalli, Plischke and Savare
(2025) is iota_i = sum_m p_m W2^2(P_Y, P_Y|m) / (2 Var Y), with W2 exact (the
integral of the squared difference of the two quantile functions), split into
location (squared mean shift), scale (squared change of standard deviation)
and shape (the rest). Signed shifts of the class means give the direction.
For a vector output, delta and OT are averages over the components weighted
by their variances.

Uncertainty. Percentile bootstrap over the base sample: replicate r draws N
base rows with replacement, as multinomial counts, and the same counts weight
A_j, B_j and every A_B^(i)_j, so that all index families share the replicates.

Convergence (Sarrazin, Pianosi and Wagener 2016): widest 95% interval of the
indices, widest interval among inputs below the screening threshold, the 95th
percentile of the adjusted rank difference between replicates, and the
largest change of an index between N/2 and N.
"""
import numpy as np
from scipy.stats import qmc

FAMILIES = ["S1", "ST", "delta", "ot"]


# -------------------------------------------------------------------- design
class Design:
    def __init__(self, k, seed):
        self.k, self.seed = k, seed

    def base(self, m):
        """The first 2^m points of the sequence, shape (2^m, 2k)."""
        return qmc.Sobol(d=2 * self.k, scramble=True, seed=self.seed).random_base2(m)

    def blocks(self, base):
        """[A, B, A_B^(1), ..., A_B^(k)], each of shape (n, k)."""
        k = self.k
        A, B = base[:, :k], base[:, k:]
        out = [A, B]
        for i in range(k):
            ABi = A.copy()
            ABi[:, i] = B[:, i]
            out.append(ABi)
        return out


# ----------------------------------------------------------- variance-based
def sobol_indices(fA, fB, fAB, W):
    """First-order (Saltelli 2010) and total-order (Jansen 1999) indices.

    fA, fB: (N, d) outputs on A and B; fAB: (k, N, d) on A_B^(i); W: (R, N)
    weights of the base rows (a row of ones gives the point estimate).
    Returns S1, ST of shape (R, k). Components of a vector output are
    aggregated (Gamboa et al. 2014)."""
    n = W.sum(axis=1)[:, None]
    mean = (W @ fA + W @ fB) / (2 * n)
    var = (W @ fA ** 2 + W @ fB ** 2) / (2 * n) - mean ** 2
    vt = var.sum(axis=1)
    k = fAB.shape[0]
    S1 = np.empty((W.shape[0], k))
    ST = np.empty((W.shape[0], k))
    vt = np.where(vt > 0, vt, np.nan)          # a constant output has no indices
    for i in range(k):
        S1[:, i] = (W @ (fB * (fAB[i] - fA))).sum(axis=1) / n[:, 0] / vt
        ST[:, i] = (W @ (fA - fAB[i]) ** 2).sum(axis=1) / (2 * n[:, 0]) / vt
    return S1, ST


# ------------------------------------------------------------------- W2 exact
def w2sq(x, y, wx=None, wy=None):
    """Exact squared Wasserstein-2 distance between two (weighted) empirical
    distributions on the line: the integral over (0, 1) of the squared
    difference of their quantile functions, on the merged grid of their
    cumulative weights."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    wx = np.ones(len(x)) if wx is None else np.asarray(wx, float)
    wy = np.ones(len(y)) if wy is None else np.asarray(wy, float)
    ox, oy = np.argsort(x, kind="stable"), np.argsort(y, kind="stable")
    x, wx, y, wy = x[ox], wx[ox], y[oy], wy[oy]
    cx = np.cumsum(wx) / wx.sum()
    cy = np.cumsum(wy) / wy.sum()
    grid = np.union1d(cx, cy)
    grid = grid[grid > 0]
    lo = np.concatenate([[0.0], grid[:-1]])
    mid = (lo + grid) / 2
    qx = x[np.minimum(np.searchsorted(cx, mid), len(x) - 1)]
    qy = y[np.minimum(np.searchsorted(cy, mid), len(y) - 1)]
    return float(np.sum((grid - lo) * (qx - qy) ** 2))


# --------------------------------------------------------------- given-data
class GivenData:
    """Given-data indices of one scalar output for several partitions of the
    same points, with bootstrap weights.

    y: (n,) output on the points; parts: list of (n,) integer class labels,
    one per input; integer: whether y takes integer values (pmf for delta)."""

    def __init__(self, y, parts, integer, grid=256):
        self.y = np.asarray(y, float)
        self.n = len(self.y)
        self.integer = integer
        self.parts = [np.asarray(p, np.int64) for p in parts]
        self.ncls = [int(p.max()) + 1 for p in self.parts]
        # OT: points sorted by (class, value) for each partition
        self.order_y = np.argsort(self.y, kind="stable")
        self.orders = [np.lexsort((self.y, p)) for p in self.parts]
        # delta: value codes (integer outputs) or grid bins (continuous outputs)
        if integer:
            self.values, self.code = np.unique(self.y, return_inverse=True)
            self.nbin = len(self.values)
        else:
            sd = self.y.std()
            span = (self.y.max() - self.y.min()) or 1.0
            h0 = max(sd, span / 100) * self.n ** -0.2
            lo, hi = self.y.min() - 4 * h0, self.y.max() + 4 * h0
            self.edges = np.linspace(lo, hi, grid + 1)
            self.centres = (self.edges[:-1] + self.edges[1:]) / 2
            self.step = self.edges[1] - self.edges[0]
            self.code = np.clip(np.searchsorted(self.edges, self.y, side="right") - 1, 0, grid - 1)
            self.nbin = grid
            # Scott's rule bandwidth of each sample (whole and classes), fixed across replicates
            self.h_all = max(sd, span / 100) * self.n ** -0.2
            self.h_cls = []
            for p, m in zip(self.parts, self.ncls):
                h = np.empty(m)
                for c in range(m):
                    yc = self.y[p == c]
                    s = yc.std() if len(yc) > 1 else 0.0
                    h[c] = max(s, span / 100) * max(len(yc), 2) ** -0.2
                self.h_cls.append(h)

    def _smooth(self, hist, h):
        """Gaussian kernel smoothing of binned masses (rows of hist) into densities."""
        d = (self.centres[:, None] - self.centres[None, :]) / np.atleast_1d(h)[:, None, None]
        kern = np.exp(-0.5 * d ** 2)
        kern /= kern.sum(axis=2, keepdims=True)
        dens = np.einsum("cg,cgj->cj", hist, kern)
        return dens / self.step

    def indices(self, w):
        """Indices for the point weights w (shape (n,)): dicts keyed by
        family, each an array over the partitions; shifts is a list of arrays
        (class mean minus overall mean, by class)."""
        y = self.y
        W = w.sum()
        mu = (w * y).sum() / W
        v = y - mu
        var = (w * v ** 2).sum() / W
        # unconditional quantile function and its prefix integral
        o = self.order_y
        cu = np.concatenate([[0.0], np.cumsum(w[o]) / W])
        gu = np.concatenate([[0.0], np.cumsum(w[o] * v[o]) / W])
        if self.integer:
            p_all = np.bincount(self.code, weights=w, minlength=self.nbin) / W
        else:
            h_all = np.bincount(self.code, weights=w, minlength=self.nbin) / W
            f_all = self._smooth(h_all[None, :], self.h_all)[0]
        res = {f: np.empty(len(self.parts)) for f in ["delta", "ot", "loc", "scale", "shape"]}
        shifts = []
        for j, (p, m, oc) in enumerate(zip(self.parts, self.ncls, self.orders)):
            wc = w[oc]
            pc = p[oc]
            Wm = np.bincount(pc, weights=wc, minlength=m)
            ok = Wm > 0
            start = np.concatenate([[0], np.cumsum(np.bincount(pc, minlength=m))[:-1]])
            cum = np.cumsum(wc)
            before = np.concatenate([[0.0], cum])[start]          # weight before each class
            c_hi = (cum - before[pc]) / np.where(Wm[pc] > 0, Wm[pc], 1)
            c_lo = c_hi - wc / np.where(Wm[pc] > 0, Wm[pc], 1)
            vc = v[oc]
            cross = np.bincount(pc, weights=vc * (np.interp(c_hi, cu, gu) - np.interp(c_lo, cu, gu)),
                                minlength=m)
            mean_m = np.bincount(pc, weights=wc * vc, minlength=m) / np.where(ok, Wm, 1)
            e2_m = np.bincount(pc, weights=wc * vc ** 2, minlength=m) / np.where(ok, Wm, 1)
            w2 = np.maximum(var + e2_m - 2 * cross, 0.0)
            sd_m = np.sqrt(np.maximum(e2_m - mean_m ** 2, 0.0))
            loc = mean_m ** 2
            scale = (np.sqrt(var) - sd_m) ** 2
            pm = Wm / W
            denom = 2 * var if var > 0 else np.nan
            res["ot"][j] = (pm * w2)[ok].sum() / denom
            res["loc"][j] = (pm * loc)[ok].sum() / denom
            res["scale"][j] = (pm * scale)[ok].sum() / denom
            res["shape"][j] = res["ot"][j] - res["loc"][j] - res["scale"][j]
            shifts.append(np.where(ok, mean_m, np.nan))
            # delta
            hist = np.bincount(p * self.nbin + self.code, weights=w,
                               minlength=m * self.nbin).reshape(m, self.nbin)
            if self.integer:
                pmf = hist / np.where(ok, Wm, 1)[:, None]
                l1 = np.abs(pmf - p_all[None, :]).sum(axis=1)
            else:
                dens = self._smooth(hist / np.where(ok, Wm, 1)[:, None], self.h_cls[j])
                l1 = np.abs(dens - f_all[None, :]).sum(axis=1) * self.step
            res["delta"][j] = 0.5 * (pm * l1)[ok].sum()
        return res, shifts


# ------------------------------------------------------------------ analysis
def classes_of(u, kind, levels, M):
    """Class labels of an input's coordinates u: its level for a categorical
    input, M equal-probability classes otherwise."""
    if kind == "categorical":
        return np.minimum((u * levels).astype(np.int64), levels - 1)
    return np.minimum((u * M).astype(np.int64), M - 1)


def bootstrap_rows(N, R, seed, chunk=100):
    """Bootstrap counts of the N base rows, R replicates in chunks, the same
    for a given (N, R, seed) whoever generates them."""
    rng = np.random.default_rng(seed)
    p = np.full(N, 1.0 / N)
    for start in range(0, R, chunk):
        yield rng.multinomial(N, p, size=min(chunk, R - start)).astype(np.float64)


def _given_data_job(args):
    """Given-data indices of one component of one output, point estimate and
    replicates. Returns (output, variance-weighted sums (R + 1, n_gd) by
    family, variances (R + 1,), shifts of the point estimate)."""
    name, y2, parts, integer, N, R, seed = args
    gd = GivenData(y2, parts, integer)
    fams = ["delta", "ot", "loc", "scale", "shape"]
    acc = {f: np.zeros((R + 1, len(parts))) for f in fams}
    vs = np.zeros(R + 1)

    def one(r, w2):
        mu = np.average(y2, weights=w2)
        var = np.average((y2 - mu) ** 2, weights=w2)
        ind, sh = gd.indices(w2)
        if var > 0:                       # a constant component weighs nothing
            for f in fams:
                acc[f][r] = var * ind[f]
        vs[r] = var
        return sh

    shifts = one(0, np.ones(2 * N))
    r = 1
    for block in bootstrap_rows(N, R, seed):
        for w in block:
            one(r, np.concatenate([w, w]))
            r += 1
    return name, acc, vs, shifts


def class_count(n_points):
    """M, the number of equiprobable classes of a continuous input in the
    given-data indices: the integer part of the cube root of the number of
    points (protocol, Section 6: 16 at 4,096 points), computed exactly. The
    floor of the floating-point cube root falls one short when the number of
    points is a perfect cube (15.999... at 4,096), as in the code deposited
    on 15 December 2026 (DEVIATIONS.md)."""
    m = round(n_points ** (1 / 3))
    while m ** 3 > n_points:
        m -= 1
    while (m + 1) ** 3 <= n_points:
        m += 1
    return m


def analyse(blocks_X, blocks_Y, inputs, integer, R=1000, boot_seed=20261215, M=None, workers=None):
    """All indices of all outputs, with their bootstrap replicates.

    blocks_X: the k + 2 design blocks [A, B, A_B^(i)], each (N, k).
    blocks_Y: dict output -> array (k + 2, N) or (k + 2, N, d).
    inputs: list of (name, kind, levels), as experiment.INPUTS.
    integer: dict output -> whether its values are integers.
    workers: processes for the given-data indices (None: one process).
    Returns dict output -> dict family -> (point (k,), replicates (R, k)),
    with NaN where an index is not computed, and dict output -> class-mean
    shifts by input (point estimate)."""
    k = len(inputs)
    N = blocks_X[0].shape[0]
    M = class_count(2 * N) if M is None else M
    pts = np.vstack([blocks_X[0], blocks_X[1]])               # the 2N given-data points
    gd_inputs = [i for i, (_, kind, _) in enumerate(inputs) if kind != "seed"]
    parts = [classes_of(pts[:, i], inputs[i][1], inputs[i][2], M) for i in gd_inputs]
    out, jobs = {}, []
    for name, Y in blocks_Y.items():
        Y = np.asarray(Y, float)
        Y = Y[:, :, None] if Y.ndim == 2 else Y
        fA, fB, fAB = Y[0], Y[1], Y[2:]
        S1 = [sobol_indices(fA, fB, fAB, np.ones((1, N)))]
        ST = [S1[0][1]]
        S1 = [S1[0][0]]
        for block in bootstrap_rows(N, R, boot_seed):
            a, b = sobol_indices(fA, fB, fAB, block)
            S1.append(a)
            ST.append(b)
        S1, ST = np.vstack(S1), np.vstack(ST)
        out[name] = {"S1": (S1[0], S1[1:]), "ST": (ST[0], ST[1:])}
        y2 = np.vstack([fA, fB])
        for c in range(y2.shape[1]):
            jobs.append((name, y2[:, c], parts, integer[name], N, R, boot_seed))
    if workers and workers > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_given_data_job, jobs))
    else:
        results = [_given_data_job(j) for j in jobs]
    shifts_out = {}
    for name in blocks_Y:
        mine = [r for r in results if r[0] == name]
        vs = sum(r[2] for r in mine)
        for f in ["delta", "ot", "loc", "scale", "shape"]:
            full = np.full((R + 1, k), np.nan)
            full[:, gd_inputs] = sum(r[1][f] for r in mine) / np.where(vs > 0, vs, np.nan)[:, None]
            out[name][f] = (full[0], full[1:])
        sh = [np.full(1, np.nan) for _ in range(k)]
        for j, i in enumerate(gd_inputs):
            sh[i] = np.mean([r[3][j] for r in mine], axis=0)
        shifts_out[name] = sh
    return out, shifts_out


# --------------------------------------------------------------- convergence
def adjusted_rank_difference(Sa, Sb):
    """rho_s of Sarrazin et al. (2016) between two vectors of indices."""
    ra = np.argsort(np.argsort(-Sa)) + 1
    rb = np.argsort(np.argsort(-Sb)) + 1
    mx = np.maximum(Sa, Sb) ** 2
    total = np.sum(mx)
    return float(np.sum(np.abs(ra - rb) * mx) / total) if total > 0 else 0.0


def convergence(point, reps, previous=None, screen=0.05, pairs=2000, seed=1):
    """Convergence statistics of one index family of one output.

    point: (k,) estimates at N; reps: (R, k) bootstrap replicates; previous:
    (k,) estimates at N/2. Inputs with NaN (no index) are ignored; a family
    with no index at all gets NaN statistics."""
    ok = ~np.isnan(point)
    if not ok.any():
        return {c: np.nan for c in CRITERIA}
    p, r = point[ok], reps[:, ok]
    lo, hi = np.percentile(r, 2.5, axis=0), np.percentile(r, 97.5, axis=0)
    width = hi - lo
    low = p < screen
    rng = np.random.default_rng(seed)
    a, b = rng.integers(0, len(r), pairs), rng.integers(0, len(r), pairs)
    rho = [adjusted_rank_difference(r[i], r[j]) for i, j in zip(a, b) if i != j]
    return {"widest": float(width.max()),
            "screening": float(width[low].max()) if low.any() else 0.0,
            "ranking": float(np.percentile(rho, 95)),
            "change": float(np.nanmax(np.abs(p - previous[ok]))) if previous is not None else np.nan}


CRITERIA = {"widest": 0.05, "screening": 0.05, "ranking": 1.0, "change": 0.02}


def converged(stats):
    """All four criteria met; the change needs a previous N, so the first
    stage never converges."""
    return (stats["widest"] <= CRITERIA["widest"] and stats["screening"] <= CRITERIA["screening"]
            and stats["ranking"] < CRITERIA["ranking"] and stats["change"] <= CRITERIA["change"])


def sequential(model, inputs, integer, seed, m0=10, m_max=16, R=1000, boot_seed=20261215,
               workers=None, log=print):
    """Run the experiment from N = 2^m0, doubling N (and keeping the runs
    made) until the convergence criteria hold for every output and index
    family, or N = 2^m_max.

    model: function from runs (n, k) to dict output -> (n,) or (n, d).
    An output whose variance is zero at some N has undefined indices; it is
    reported as degenerate and left out of the stopping rule at that N."""
    k = len(inputs)
    design = Design(k, seed)
    Y, prev, history = None, None, []
    for m in range(m0, m_max + 1):
        N = 2 ** m
        base = design.base(m)
        done = 0 if Y is None else next(iter(Y.values())).shape[1]
        new = design.blocks(base[done:])
        n_new = new[0].shape[0]
        raw = model(np.vstack(new))
        part = {o: np.asarray(v, float).reshape((k + 2, n_new) + np.shape(v)[1:]) for o, v in raw.items()}
        Y = part if Y is None else {o: np.concatenate([Y[o], part[o]], axis=1) for o in Y}
        res, shifts = analyse(design.blocks(base), Y, inputs, integer, R, boot_seed, workers=workers)
        stats, degenerate = {}, []
        for o in Y:
            if np.var(np.concatenate([Y[o][0], Y[o][1]])) == 0:
                degenerate.append(o)
                continue
            for f in FAMILIES:
                point, reps = res[o][f]
                if np.isnan(point).all():         # no index of this family for this output
                    continue
                stats[(o, f)] = convergence(point, reps, None if prev is None else prev[o][f])
        ok = bool(stats) and all(converged(v) for v in stats.values())
        worst = {c: max(v[c] for v in stats.values()) for c in CRITERIA} if stats else {}
        history.append({"N": N, "runs": (k + 2) * N, "converged": ok, "degenerate": degenerate, **worst})
        log(f"N = {N:>6}: {'converged' if ok else 'not converged'}; worst " +
            ", ".join(f"{c} {v:.3f}" for c, v in worst.items()))
        if ok:
            break
        prev = {o: {f: res[o][f][0] for f in FAMILIES} for o in res}
    return {"N": N, "indices": res, "shifts": shifts, "stats": stats, "history": history,
            "converged": ok, "Y": Y, "base": base}
