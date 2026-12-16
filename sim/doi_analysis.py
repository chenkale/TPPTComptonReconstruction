"""
doi_analysis.py
DOI ("depth of interaction") information from inter-crystal scatter (ICS) kinematics.
Stand-alone: imports ics_kinematics.py but does not modify it.

Units: energies in MeV, lengths in mm, z = depth from the entry face (0..15 mm).

Pipeline
--------
prepare(truth)            clean ICS events -> table with low/high-energy hit roles, depths, offsets
select(df, ...)           energy window + neighbour-class filter
separability(df)          overlap of z_first / z_second distributions, mean dz
DOIEstimator              conditional z tables -> (z_mean, z_sigma) per hit, given ordering (known / soft / none)
crossval(df, k)           out-of-sample predictions of the three variants (a: known order, b: soft order, c: no order)
helpfulness_table(cv, g)  H = 1 - MSE(z | info) / Var(z | energy bin, no order info), with bootstrap errors

Helpfulness definition
----------------------
For each hit (low-energy and high-energy crystal) and each variant v in {a, b, c}:
    H_v = 1 - <(z_true - z_hat_v)^2> / Var_c
where Var_c is the mean squared error of the no-ordering estimate (z_hat_c = bin mean, i.e. the spread of z
you would have knowing only the energies and crystal offset). So H_c = 0 by construction, H = 1 would be
perfect DOI and H_a >= H_b is the gain from knowing / guessing the order. sigma_mm (RMSE) is reported too. Hfirst_* is the same score for the depth of the FIRST interaction only (the\nentry point a LOR needs). std_pair_dz is the spread of z_hi - z_lo (how tightly the two hits constrain each other).
"""
import numpy as np
import pandas as pd
from ics_kinematics import KinematicsModel, EmpiricalLikelihood

DEPTH = 15.0
SIGMA_UNIFORM = DEPTH / np.sqrt(12)        # 4.33 mm, DOI sigma with no information at all
E_EDGES = np.linspace(0.10, 0.34, 13)      # 20 keV bins of the lower-energy hit


# ------------------------------------------------------------------------------------------ preparation
def offset_class(dx, dy):
    """edge neighbour / diagonal neighbour / farther."""
    dx, dy = np.abs(np.asarray(dx)), np.abs(np.asarray(dy))
    return np.where(dx + dy == 1, "edge", np.where((dx == 1) & (dy == 1), "diag", "far"))


def prepare(truth: pd.DataFrame) -> pd.DataFrame:
    """Clean events only (one Compton in X, photoabsorption in Y). Adds role columns (lo/hi energy hit)."""
    t = truth[truth["clean"]].copy().reset_index(drop=True)
    lo_first = (t.E_first < t.E_second).to_numpy()
    t["lo_first"] = lo_first
    t["E_lo"] = np.where(lo_first, t.E_first, t.E_second)
    t["E_hi"] = np.where(lo_first, t.E_second, t.E_first)
    t["z_lo"] = np.where(lo_first, t.z_first, t.z_second)
    t["z_hi"] = np.where(lo_first, t.z_second, t.z_first)
    lx = np.where(lo_first, t.ax, t.bx); ly = np.where(lo_first, t.ay, t.by)
    hx = np.where(lo_first, t.bx, t.ax); hy = np.where(lo_first, t.by, t.ay)
    t["dx"], t["dy"] = hx - lx, hy - ly
    t["offclass"] = offset_class(t.dx, t.dy)
    t["cos_theta"] = KinematicsModel.cos_theta(t.E_first.to_numpy())
    t["dz"] = t.z_second - t.z_first
    t["ebin"] = np.digitize(t.E_lo, E_EDGES) - 1       # -1 or len-1 -> outside the study range
    return t


def select(df, E_lo=None, E_hi=None, tol=0.010, offclass=None):
    """Energy window(s) of +/- tol around E_lo / E_hi (MeV) and optional neighbour class."""
    m = np.ones(len(df), bool)
    if E_lo is not None: m &= np.abs(df.E_lo - E_lo) <= tol
    if E_hi is not None: m &= np.abs(df.E_hi - E_hi) <= tol
    if offclass is not None: m &= (df.offclass == offclass).to_numpy()
    return df[m]


def separability(df, bins=15):
    """How different are the depth distributions of the first and second interaction?
    Bhattacharyya coefficient (1 = identical, 0 = disjoint), mean dz = <z_second - z_first>."""
    h1, _ = np.histogram(df.z_first, bins=bins, range=(0, DEPTH))
    h2, _ = np.histogram(df.z_second, bins=bins, range=(0, DEPTH))
    p1, p2 = h1 / h1.sum(), h2 / h2.sum()
    return dict(n=len(df), bhattacharyya=float(np.sqrt(p1 * p2).sum()),
                mean_dz=float(df.dz.mean()), std_dz=float(df.dz.std()),
                std_z_first=float(df.z_first.std()), std_z_second=float(df.z_second.std()))


# ------------------------------------------------------------------------------------------ estimator
class DOIEstimator:
    """Conditional depth statistics from simulation truth.
    Table key: (ebin, offclass, order) with order in {True: low-energy hit first, False: high first, None: unknown}.
    Falls back to (ebin, any class) when a cell has fewer than min_n events."""

    def __init__(self, min_n=20):
        self.min_n = min_n
        self.tab = {}

    def fit(self, df):
        for role in ("lo", "hi"):
            z = f"z_{role}"
            for order, sub_o in [(True, df[df.lo_first]), (False, df[~df.lo_first]), (None, df)]:
                for cls_key in (None, *["edge", "diag", "far"]):
                    sub = sub_o if cls_key is None else sub_o[sub_o.offclass == cls_key]
                    for eb, g in sub.groupby("ebin"):
                        if len(g):
                            self.tab[(role, eb, cls_key, order)] = (g[z].mean(), g[z].std(ddof=0), len(g))
        return self

    def _lookup(self, role, eb, cls, order):
        for c in (cls, None):
            v = self.tab.get((role, eb, c, order))
            if v is not None and v[2] >= self.min_n:
                return v[0], v[1]
        v = self.tab.get((role, eb, None, order)) or (DEPTH / 2, SIGMA_UNIFORM, 0)
        return v[0], v[1]

    def predict(self, df, p_lo_first=None, order=None):
        """Per-event (z_mean, z_sigma) for the low- and high-energy hit.
        order: bool array (known order) -> conditional stats.
        p_lo_first: array of P(low-energy hit first) -> mixture moments.
        neither: no ordering information."""
        out = np.zeros((len(df), 4))
        for i, (eb, cls) in enumerate(zip(df.ebin.to_numpy(), df.offclass.to_numpy())):
            for j, role in enumerate(("lo", "hi")):
                if order is not None:
                    m, s = self._lookup(role, eb, cls, bool(order[i]))
                elif p_lo_first is not None:
                    p = float(p_lo_first[i])
                    m1, s1 = self._lookup(role, eb, cls, True)
                    m2, s2 = self._lookup(role, eb, cls, False)
                    m = p * m1 + (1 - p) * m2
                    var = p * (s1**2 + m1**2) + (1 - p) * (s2**2 + m2**2) - m**2
                    s = np.sqrt(max(var, 1e-12))
                else:
                    m, s = self._lookup(role, eb, cls, None)
                out[i, 2 * j], out[i, 2 * j + 1] = m, s
        return pd.DataFrame(out, columns=["zlo_mean", "zlo_sig", "zhi_mean", "zhi_sig"], index=df.index)


def crossval(df, k=5, seed=0, in_range_only=True):
    """k-fold out-of-sample predictions. Returns df (rows with E_lo inside E_EDGES) with columns
    p (P(low hit first) from EmpiricalLikelihood), and {a,b,c}_{zlo,zhi}_{mean,sig}."""
    d = df[(df.ebin >= 0) & (df.ebin < len(E_EDGES) - 1)].copy() if in_range_only else df.copy()
    rng = np.random.default_rng(seed)
    fold = rng.integers(0, k, len(d))
    parts = []
    for f in range(k):
        tr, te = d[fold != f], d[fold == f].copy()
        est = DOIEstimator().fit(tr)
        emp = EmpiricalLikelihood().fit(tr.assign(clean=True))
        te["p"] = [emp.p_lo_first(e, dx, dy) for e, dx, dy in zip(te.E_lo, te.dx, te.dy)]
        for name, kw in (("a", dict(order=te.lo_first.to_numpy())),
                         ("b", dict(p_lo_first=te.p.to_numpy())), ("c", {})):
            pr = est.predict(te, **kw)
            for col in pr.columns:
                te[f"{name}_{col}"] = pr[col]
        # DOI of the FIRST interaction (the entry point, what a LOR needs): a known order, b soft, c prior order
        pbar = tr.groupby("ebin").lo_first.mean()
        zf = {k: np.zeros(len(te)) for k in "abc"}
        for i, (eb, cls, p, lf) in enumerate(zip(te.ebin, te.offclass, te.p, te.lo_first)):
            m_lo_T = est._lookup("lo", eb, cls, True)[0]; m_hi_F = est._lookup("hi", eb, cls, False)[0]
            zf["a"][i] = m_lo_T if lf else m_hi_F
            zf["b"][i] = p * m_lo_T + (1 - p) * m_hi_F
            pb = pbar.get(eb, 0.5); zf["c"][i] = pb * m_lo_T + (1 - pb) * m_hi_F
        for v in "abc": te[f"{v}_zfirst_mean"] = zf[v]
        parts.append(te)
    return pd.concat(parts).sort_index()


# ------------------------------------------------------------------------------------------ helpfulness
def helpfulness_table(cv, group, n_boot=300, seed=0, min_n=30):
    """H and RMSE per group label (Series aligned with cv). Rows: (group, role-averaged) per variant a/b.
    Bootstrap CI over events. Groups with n < min_n are returned with NaN."""
    rng = np.random.default_rng(seed)
    rows = []
    for g, sub in cv.groupby(group):
        n = len(sub)
        se = {}
        sef = {}
        for v in "abc":
            se[v] = np.stack([(sub.z_lo - sub[f"{v}_zlo_mean"]) ** 2, (sub.z_hi - sub[f"{v}_zhi_mean"]) ** 2], 1)  # (n,2)
            sef[v] = ((sub.z_first - sub[f"{v}_zfirst_mean"]) ** 2).to_numpy()
        row = dict(group=g, n=n, p_acc=float(((sub.p > .5) == sub.lo_first).mean()),
                   cover1s=float(np.mean([(np.abs(sub.z_lo - sub.b_zlo_mean) < sub.b_zlo_sig).mean(),
                                          (np.abs(sub.z_hi - sub.b_zhi_mean) < sub.b_zhi_sig).mean()])))
        if n < min_n:
            rows.append({**row, **{k: np.nan for k in ("H_a", "H_b", "H_a_err", "H_b_err", "rmse_a", "rmse_b", "rmse_c", "Hfirst_a", "Hfirst_b", "Hfirst_a_err", "Hfirst_b_err", "rmse_first_b", "std_pair_dz", "std_z")}})
            continue
        idx = rng.integers(0, n, (n_boot, n))
        for v in "ab":
            Hs = 1 - se[v][idx].mean(axis=(1, 2)) / se["c"][idx].mean(axis=(1, 2))
            row[f"H_{v}"] = float(1 - se[v].mean() / se["c"].mean()); row[f"H_{v}_err"] = float(Hs.std())
        for v in "abc":
            row[f"rmse_{v}"] = float(np.sqrt(se[v].mean()))
        for v in "ab":     # helpfulness for the entry-point (first interaction) depth only
            row[f"Hfirst_{v}"] = float(1 - sef[v].mean() / sef["c"].mean())
            row[f"Hfirst_{v}_err"] = float((1 - sef[v][idx].mean(1) / sef["c"][idx].mean(1)).std())
        row["rmse_first_b"] = float(np.sqrt(sef["b"].mean()))
        d = (sub.z_hi - sub.z_lo)
        row["std_pair_dz"] = float(d.std()); row["std_z"] = float(np.sqrt(np.mean([sub.z_lo.var(), sub.z_hi.var()])))
        rows.append(row)
    return pd.DataFrame(rows).set_index("group")


def angle_deg(E_dep, E_in=0.511):
    return np.degrees(np.arccos(KinematicsModel.cos_theta(E_dep, E_in)))
