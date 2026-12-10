"""Split-sample closure of the 2D (pT_ave, eta_CM) unfolding (plan section J1 of review/Claude_closure_revisit_plan.md).

The producer splits every MC event with one Bernoulli(0.6) flag (processForestSimple.C, sampleSplitGenerator) into a
controlled (60 %) and a studied (40 %) sample: for the nominal JER family, and since the 2026-12-10 productions also for
the JerDefExtra family (same events in both splits). The responses, the
background terms, the data-like row weights and the fit shares are built from the controlled sample; the studied
sample gives the pseudo-data and the true values. Both samples are scaled to the full cross-section scale with the
exact Bernoulli fractions (``FRACTION``; critique J item 6): the realized fraction differs between components and is
dominated by a few heavy events.

Uncertainty of the residual r = U_c(y_s) - t_s (critique J item 1). y_s and t_s come from the same studied events, so
the residual is NOT spread like U(y_s) alone. Each pair redraws

* a controlled response replica (independent model; the nominal row scales of the joint fit are kept), and
* a studied replica built from the same redrawn response/miss/fake cells, so that its reco rows and its truth stay
  correlated as in the real sample (``mc_closure.replica_family``, ``closure_region.replica``),

and the covariance of r* = U_c*(y_s*) - t_s* over the pairs is the covariance of the closure residual.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from hist_analysis.python import closure_joint as J
from hist_analysis.python import closure_region as CR
from hist_analysis.python import closure_step3 as S3
from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

FRACTION = {"controlled": 0.6, "studied": 0.4}          # producer Bernoulli probability (processForestSimple.C)
# region-family key suffixes per (JER kind, partition); "" / "JerDefExtra" are the full samples
REGION_SUFFIX = {("nominal", "controlled"): "ControlledSample", ("nominal", "studied"): "StudiedSample",
                 ("nominal", "full"): "", ("jer_def_extra", "full"): "JerDefExtra",
                 ("jer_def_extra", "controlled"): "JerDefExtraControlledSample",
                 ("jer_def_extra", "studied"): "JerDefExtraStudiedSample"}


# --------------------------------------------------------------------------------------------------
# Loading and scaling

def _scale_sparse(s: RB.Sparse, f):
    return RB.Sparse(s.coords, s.w * f, s.w2 * f * f, s.edges)


def scale_family(fam: RB.Family, f) -> RB.Family:
    """Extended family with every content multiplied by f (Sumw2 by f^2)."""
    d2 = lambda d: RB.Dense2(d.w * f, d.w2 * f * f, d.xedges, d.yedges)
    return replace(fam, response=_scale_sparse(fam.response, f), truth=_scale_sparse(fam.truth, f),
                   miss=_scale_sparse(fam.miss, f), measured=d2(fam.measured), fake=d2(fam.fake),
                   matched_truth=_scale_sparse(fam.matched_truth, f), matched_measured=d2(fam.matched_measured))


def scale_region_family(fam: CR.RegionFamily, f) -> CR.RegionFamily:
    d3 = lambda d: CR.Dense3(d.w * f, d.w2 * f * f, d.edges)
    return CR.RegionFamily(_scale_sparse(fam.response, f), _scale_sparse(fam.truth, f), _scale_sparse(fam.miss, f),
                           d3(fam.measured), d3(fam.fake), fam.source)


def load_partition(path, part: str, with_region=True, kind="nominal"):
    """(extended family, region family or None) of one producer partition at the full cross-section scale.
    ``kind``: JER family, "nominal" or "jer_def_extra" (split copies of the latter from 2026-12-10 productions)."""
    f = 1.0 / FRACTION[part]
    fam = scale_family(RB.load_family(path, kind, part), f)
    rf = scale_region_family(CR.load_region_family(path, REGION_SUFFIX[kind, part]), f) if with_region else None
    return fam, rf


def partition_check(path, with_region=True, rtol=1e-9, kind="nominal"):
    """max relative |controlled + studied - full| of the contents of one JER family (0 up to rounding)."""
    out = {}
    full = RB.load_family(path, kind, "full")
    c, s = RB.load_family(path, kind, "controlled"), RB.load_family(path, kind, "studied")
    for name in ("response", "truth", "miss"):
        a = getattr(full, name)
        tot = {}
        for part in (c, s):
            p = getattr(part, name)
            for k, w in zip(map(tuple, p.coords), p.w):
                tot[k] = tot.get(k, 0.0) + w
        ref = dict(zip(map(tuple, a.coords), a.w))
        keys = set(ref) | set(tot)
        out[f"extended_{name}"] = max(abs(tot.get(k, 0) - ref.get(k, 0)) for k in keys) / max(abs(a.w).max(), 1e-300)
    out["extended_measured"] = float(np.max(np.abs(c.measured.w + s.measured.w - full.measured.w))
                                     / np.max(full.measured.w))
    if with_region:
        rf = CR.load_region_family(path, REGION_SUFFIX[kind, "full"])
        rc = CR.load_region_family(path, REGION_SUFFIX[kind, "controlled"])
        rs = CR.load_region_family(path, REGION_SUFFIX[kind, "studied"])
        out["region_measured"] = float(np.max(np.abs(rc.measured.w + rs.measured.w - rf.measured.w))
                                       / np.max(rf.measured.w))
        out["region_truth_sum"] = float(abs(rc.truth.w.sum() + rs.truth.w.sum() - rf.truth.w.sum()) / rf.truth.w.sum())
    return out


# --------------------------------------------------------------------------------------------------
# Studied pseudo-data on a controlled model

@dataclass
class Studied:
    y: np.ndarray       # measured rows of the controlled model (MC scale)
    t: np.ndarray       # true values of the kept reported cells (model.kept order)


def studied_on(model, name, fam_s: RB.Family, rf_s, edges, cr_select=None) -> Studied:
    """Pseudo-data (rows of ``model``) and truth (kept reported cells) of a studied family."""
    if name == "B_CR":
        lay = CR.region_flatten(rf_s, edges, cr_select=cr_select)
    else:
        lay = RB.extended_flatten(fam_s, edges)
    return Studied(lay.measured[0][model.rows], lay.truth[0][model.kept])


def zero_prediction_rows(model, y):
    """Rows where the controlled model predicts nothing but the studied pseudo-data has entries (critique J item 5a):
    D'Agostini cannot use them."""
    pred = model.kernel.sum(axis=1) + model.background
    return np.flatnonzero((pred <= 0) & (np.asarray(y) > 0))


# --------------------------------------------------------------------------------------------------
# Covariance of the closure residual

def split_spread(jm: J.JointModel, make_ctrl: dict, make_studied: dict, n, seed_ctrl, seed_studied,
                 k_grid=S3.K_GRID, fake_model="fixed"):
    """Residual samples r* = U_c*(y_s*) - t_s* of shape (n, len(k_grid), n_kept).

    ``make_ctrl[d](rng)`` -> (model, rmap) of a controlled response replica of orientation d;
    ``make_studied[d](rng)`` -> ``Studied`` of a studied replica on the nominal controlled model of d.
    Independent generators per orientation (seed + index in ``closure_joint.SEED_ORDER``).
    """
    rc = {d: np.random.default_rng(seed_ctrl + J.SEED_ORDER.index(d)) for d in jm.orientations}
    rs = {d: np.random.default_rng(seed_studied + J.SEED_ORDER.index(d)) for d in jm.orientations}
    out, dropped = [], 0
    for _ in range(n):
        reps = {d: make_ctrl[d](rc[d]) for d in jm.orientations}
        rj = J.stack({d: r[0] for d, r in reps.items()}, jm.weights, {d: r[1] for d, r in reps.items()},
                     weighting=jm.weighting, scales=jm.row_scale)
        st = {d: make_studied[d](rs[d]) for d in jm.orientations}
        y = J.stack_y(jm, {d: s.y for d, s in st.items()})
        # a row that a controlled replica predicts as empty (its few cells fluctuated to zero) cannot enter the EM
        # update; its pseudo-data are dropped for this pair and counted (``split_spread.dropped_rows``)
        dead = (rj.model.kernel.sum(axis=1) + rj.model.background <= 0) & (y > 0)
        dropped += int(dead.sum())
        y = np.where(dead, 0.0, y)
        t = J.joint_truth(jm, {d: s.t for d, s in st.items()})
        out.append(J.unfold_reported(rj, y, k_grid, fake_model=fake_model) - t[None, :])
    split_spread.dropped_rows = dropped
    return np.array(out)


# --------------------------------------------------------------------------------------------------
# Metrics

def _hartlap(n, p):
    return (n - p - 2) / (n - 1)


def interval_metrics(u, t, samples, cells):
    """Closure metrics of one pT_ave interval at one k.

    ``u``, ``t``: unfolded and true kept cells; ``samples``: (n, n_kept) residual samples r*.
    Returns shape chi2/ndf (normalised eta shape, Hartlap-corrected inverse covariance), its ndf, the yield pull, and
    the mean and rms of the per-cell pulls (residual / sample standard deviation)."""
    r = np.asarray(u, float)[cells] - np.asarray(t, float)[cells]
    rs = samples[:, cells]
    # normalised-shape residual: shape(u) - shape(t), with the samples shifted around t
    tt = np.asarray(t, float)[cells]
    sh = lambda x: x / x.sum(axis=-1, keepdims=True)
    d = sh(tt + r) - sh(tt)
    ds = sh(tt[None, :] + rs) - sh(tt)[None, :]
    ds = ds[:, :-1]                    # drop one cell: the shape sums to one
    cov = np.cov(ds, rowvar=False)
    p = ds.shape[1]
    n = ds.shape[0]
    chi2 = float(d[:-1] @ np.linalg.solve(cov, d[:-1]) * _hartlap(n, p)) if n > p + 2 else np.nan
    ys = rs.sum(axis=1)
    sd = rs.std(axis=0, ddof=1)
    pulls = np.divide(r, sd, out=np.zeros_like(r), where=sd > 0)
    return dict(chi2_ndf=chi2 / p if p else np.nan, ndf=p, yield_pull=float(r.sum() / ys.std(ddof=1)),
                yield_rel=float(r.sum() / tt.sum()), pull_mean=float(pulls.mean()),
                pull_rms=float(np.sqrt(np.mean(pulls ** 2))), mean_sample_residual=float(rs.mean()))


def make_controlled_replica(name, fam_c, rf_c, edges, keep, cr_select, build):
    """Factory of controlled response replicas for ``split_spread`` (B_CR from the region family, others from the
    extended family). ``build(name, lay=..., rlay=...)`` returns (model, rmap)."""
    if name == "B_CR":
        return lambda rng: build(name, rlay=CR.region_flatten(CR.replica(rf_c, rng), edges, cr_select=cr_select))
    return lambda rng: build(name, lay=RB.extended_flatten(MC.replica_family(fam_c, rng), edges))


def make_studied_replica(name, model, fam_s, rf_s, edges, cr_select):
    """Factory of studied replicas: one redraw of the studied cells gives correlated pseudo-data and truth."""
    if name == "B_CR":
        return lambda rng: studied_on(model, name, None, CR.replica(rf_s, rng), edges, cr_select)
    return lambda rng: studied_on(model, name, MC.replica_family(fam_s, rng), None, edges)
