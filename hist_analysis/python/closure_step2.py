"""Step 2 of the unfolding-closure revisit: free low-pT truth columns and the fake model on physical pseudo-data.

Plan, critiques and user decisions: ``review/Claude_closure_revisit_plan.md`` (sections F2-F4).

User decisions (2026-12-09):
- the nominal response is ``jer_def_extra`` (iScale 7); ``nominal`` (iScale 4) is a cross-check;
- gen pT_ave 40-50 GeV is the first unfolding bin and gen 0-40 GeV a free underflow, to trace the migrations.

Layout (on top of ``response_binning.extended_flatten``; rows unchanged: reco 45-50 GeV block x 38 eta + kept
reported reco cells). Free truth columns:
- kept reported cells (fiducial, interval x eta, as in Step 04);
- gen 40-50 GeV selected (fiducial, category 2) in ``eta_groups`` contiguous eta groups (1 = Step 04 column);
- gen 40-50 GeV failing the gen selection (category 1), eta integrated (``free_fail``);
- gen < 40 GeV (category 1 only, a selected gen pair has pT_ave >= 45), one column (``free_underflow``).
Every other truth column (masked cells, failing pairs with gen >= 50 GeV, gen >= last edge, flow) and the fakes
(zero on the grid) form the MC-fixed background. ``eta_groups=1, free_fail=False, free_underflow=False`` is the
Step 04 layout used by ``mc_closure.build_model(low_eta_binned=False)``.

A free column that merges several layout columns (an eta group, the underflow) has the MC-averaged response of its
members: if the pseudo-data change the composition inside the column, the kernel no longer describes them exactly.
That is a real model bias, and the stress tests below are designed to expose it.

Fake/background models compared on the same pseudo-data (each closes exactly only for its own assumption):
- ``fixed``      : y = K u + b_MC (closure-notebook model; D'Agostini with a fixed additive background);
- ``purity``     : unfold P y with b = 0, P = 1 - b_MC / y_MC per row (basics' factorised method on this layout);
- ``fake_bin``   : one extra column with the MC background shape and an iterated normalisation, efficiency 1
                   (RooUnfold ``handle_fakes``).

Statistical scale. Biases are quoted relative to a data-like statistical uncertainty of the unfolded result: the
Poisson variance of the pseudo-data rows with the per-stream weights of ``mc_closure.stream_weights`` (MC expected
yield / data count per trigger stream), propagated with the exact D'Agostini Jacobian of ``mc_closure.unfold`` at the
nominal (unreweighted) pseudo-data. Response (MC) statistics are not included here: Step 2 asks whether the model is
biased, not whether a toy ensemble covers it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

FAKE_MODELS = ("fixed", "purity", "fake_bin")
LOW_FID_PREFIX = "gen 40-50 eta"                 # fiducial gen 40-50 (pT_ave 45-50) columns, one per eta bin
FAIL_4050_LABEL = "out-of-selection gen 40-50"   # category 1 with gen pT_ave 40-50
UNDERFLOW_LABEL = "out-of-selection gen <40"     # category 1 with gen pT_ave < 40 (everything below 40 merged)


# --------------------------------------------------------------------------------------------------
# Layout and model


@dataclass
class Step2Model:
    """Free-column model on one extended layout.

    ``groups[c]`` lists the layout truth columns merged into free column c; ``kind[c]`` is one of 'reported',
    'fid4050', 'fail4050', 'underflow'. Kernel columns are migration sums / truth sums of their members, so
    kernel @ prior + background reproduces the measured rows exactly (bookkeeping identity).
    """

    kernel: np.ndarray
    background: np.ndarray
    prior: np.ndarray
    measured: np.ndarray
    measured_sumw2: np.ndarray
    rows: np.ndarray
    groups: list
    kind: np.ndarray
    labels: list
    kept: np.ndarray
    n_eta: int
    fixed_columns: list = field(repr=False, default=None)

    @property
    def efficiency(self):
        return self.kernel.sum(0)


def column_groups(lay: RB.ExtendedLayout, keep, *, eta_groups=4, free_fail=True, free_underflow=True):
    """Free-column definition: list of (kind, label, [layout truth column indices])."""
    lab = lay.column_labels
    n = lay.n_eta
    kept = np.nonzero(np.asarray(keep, bool))[0]
    out = [("reported", lab[j], [int(j)]) for j in kept]
    fid = [j for j, c in enumerate(lab) if c.startswith(LOW_FID_PREFIX)]
    if len(fid) != n:
        raise ValueError(f"expected {n} fiducial gen 40-50 columns, found {len(fid)}")
    if not 1 <= eta_groups <= n:
        raise ValueError(f"eta_groups must be in 1..{n}")
    for g, members in enumerate(np.array_split(np.array(fid), eta_groups)):
        lo, hi = RB.FIDUCIAL_ETA[0] + 0.1 * (members[0] - fid[0]), RB.FIDUCIAL_ETA[0] + 0.1 * (members[-1] - fid[0] + 1)
        out.append(("fid4050", f"gen 40-50 selected, eta [{lo:.2f},{hi:.2f}]", [int(j) for j in members]))
    if free_fail:
        out.append(("fail4050", "gen 40-50 failing selection", [lab.index(FAIL_4050_LABEL)]))
    if free_underflow:
        out.append(("underflow", "gen <40 (underflow)", [lab.index(UNDERFLOW_LABEL)]))
    return out


def build_model(lay: RB.ExtendedLayout, keep, groups) -> Step2Model:
    """Kernel, MC-fixed background and prior of the free columns ``groups`` (from ``column_groups``)."""
    n = lay.n_eta
    kept = np.nonzero(np.asarray(keep, bool))[0]
    rows = np.concatenate([np.arange(n), n + kept])          # reco 45-50 block + kept reported reco cells
    mig, t = lay.migration[0], lay.truth[0]
    free_cols = [j for _, _, js in groups for j in js]
    if len(set(free_cols)) != len(free_cols):
        raise ValueError("a layout column is used by two free columns")
    fixed = [j for j in range(mig.shape[1]) if j not in set(free_cols)]
    kernel = np.zeros((len(rows), len(groups)))
    prior = np.zeros(len(groups))
    for c, (_, _, js) in enumerate(groups):
        prior[c] = t[js].sum()
        if prior[c] > 0:
            kernel[:, c] = mig[np.ix_(rows, js)].sum(1) / prior[c]
    background = mig[np.ix_(rows, fixed)].sum(1) + lay.fake[0][rows]
    return Step2Model(kernel, background, prior, lay.measured[0][rows], lay.measured[1][rows], rows,
                      groups, np.array([k for k, _, _ in groups]), [l for _, l, _ in groups], kept, n, fixed)


def project(model: Step2Model, lay: RB.ExtendedLayout):
    """(measured rows, free-column truth) of another layout (e.g. reweighted pseudo-data) on ``model``'s columns."""
    t = lay.truth[0]
    return lay.measured[0][model.rows], np.array([t[js].sum() for _, _, js in model.groups])


def bookkeeping(model: Step2Model):
    """max |K prior + b - measured| / max measured (0 up to rounding by construction)."""
    return float(np.max(np.abs(model.kernel @ model.prior + model.background - model.measured))
                 / np.max(model.measured))


def rank_and_condition(model: Step2Model):
    """Numerical rank, number of free columns and condition number of the column-normalised kernel."""
    k = model.kernel[model.kernel.sum(1) > 0]
    norm = np.linalg.norm(k, axis=0)
    s = np.linalg.svd(k / np.where(norm > 0, norm, 1), compute_uv=False)
    rank = int((s > s[0] * max(k.shape) * np.finfo(float).eps).sum())
    return dict(rows=int(k.shape[0]), columns=int(k.shape[1]), rank=rank,
                condition=float(s[0] / s[rank - 1]), smallest_sv=float(s[rank - 1]))


# --------------------------------------------------------------------------------------------------
# Fake models


def unfold(model: Step2Model, y, iterations, fake_model="fixed", *, prior=None, jacobian_at=()):
    """D'Agostini estimates (k = 1..iterations) of the free columns for one fake model.

    Returns (estimates [k-1, free columns], refolded [k-1, rows], jacobians {k: d u / d y}). The refold is each
    model's own prediction of y: K u + b (fixed), (K u) / P (purity; rows with P = 0 keep K u + b),
    K u + f_k s (fake_bin, f_k the iterated fake normalisation, s the MC background shape).
    """
    k, b = model.kernel, model.background
    x0 = model.prior if prior is None else np.asarray(prior, float)
    y = np.asarray(y, float)
    if fake_model == "fixed":
        est, jac = MC.unfold(k, y, b, x0, iterations, jacobian_at=jacobian_at)
        return est, est @ k.T + b, jac
    if fake_model == "purity":
        p = np.divide(model.measured - b, model.measured, out=np.zeros_like(b), where=model.measured > 0)
        # A row with no free-column content (e.g. a low-statistics response replica whose migrations all fluctuated
        # to zero) has measured = background, so p is 0 up to rounding; force it to 0 so the row carries no signal.
        p = np.where(k.sum(axis=1) > 0, p, 0.0)
        est, jac = MC.unfold(k, y * p, np.zeros_like(b), x0, iterations, jacobian_at=jacobian_at)
        jac = {it: j * p[None, :] for it, j in jac.items()}                 # chain rule d(Py)/dy = diag(P)
        ku = est @ k.T
        ref = np.where(p > 0, np.divide(ku, p, out=np.zeros_like(ku), where=p > 0), ku + b)
        return est, ref, jac
    if fake_model == "fake_bin":
        total = b.sum()
        k_ext = np.column_stack([k, b / total])                             # efficiency 1, MC background shape
        est, jac = MC.unfold(k_ext, y, np.zeros_like(b), np.append(x0, total), iterations, jacobian_at=jacobian_at)
        jac = {it: j[:-1] for it, j in jac.items()}
        return est[:, :-1], est @ k_ext.T, jac
    raise ValueError(f"unknown fake model {fake_model!r}")


# --------------------------------------------------------------------------------------------------
# Data-like statistical scale


def row_stream_weights(model: Step2Model, edges, expected, data_counts):
    """Per-row weight = stream MC expected yield / stream data count (``mc_closure.TRIGGER_STREAMS``).

    Same rule as ``mc_closure.stream_weights``; the reco 45-50 GeV block belongs to MinimumBias.
    """
    n = model.n_eta
    row_pt = np.concatenate([np.full(n, 45.0), np.repeat(np.asarray(edges[:-1], float), n)])[model.rows]
    w = np.zeros(len(model.rows))
    for s, lo, hi in MC.TRIGGER_STREAMS:
        sel = (row_pt >= lo) & (row_pt < hi)
        if sel.any():
            w[sel] = expected[sel].sum() / data_counts[s]
    if np.any(w <= 0):
        raise ValueError("a reco row has no trigger stream")
    return w


def statistical_sigma(model, y, weights, ks, fake_model, cells_by_interval):
    """Per k: (sigma per free column, sigma per reported-interval integral) from J V_y J^T, V_y = diag(w y)."""
    _, _, jac = unfold(model, y, max(ks), fake_model, jacobian_at=tuple(ks))
    v = weights * y
    out = {}
    for k in ks:
        j = jac[k]
        cell = np.sqrt(np.einsum("ij,j,ij->i", j, v, j))
        interval = {name: float(np.sqrt((j[idx].sum(0) ** 2 * v).sum())) for name, idx in cells_by_interval.items()}
        out[k] = (cell, interval)
    return out


def reported_intervals(model: Step2Model, edges):
    """{'a-b': free-column indices of the kept reported cells in that interval}."""
    iv = list(zip(edges[:-1], edges[1:]))
    rep = np.nonzero(model.kind == "reported")[0]
    which = model.kept // model.n_eta
    return {f"{a:g}-{b:g}": rep[which == i] for i, (a, b) in enumerate(iv)}


# --------------------------------------------------------------------------------------------------
# Physical pseudo-data: reweighting of whole MC pairs (gen pT_ave bin centre, gen eta, truth category)


def stress_set(cp5_fn=None, d=0.2, a=0.3, c=0.3):
    """Weight functions w(gen pT_ave centre, gen eta, category) -> (function, renormalise).

    Gen pT_ave centres of the 10 GeV native bins: 35 (30-40), 45 (40-50), ... (``mc_closure._centres``).
    The first block repeats Step 1's shapes for every category; the second block targets the new low columns with
    changes that the free normalisations cannot absorb by construction (plan F3).
    """
    low = lambda pt: pt < 50
    s = {
        "identity": (lambda pt, eta, cat: np.ones_like(pt, dtype=float), False),
        "eta_tilt": (lambda pt, eta, cat: 1 + a * eta, False),
        "pt_slope": (lambda pt, eta, cat: (np.maximum(pt, 5.0) / 100.0) ** (-c), False),
        # opposite shifts of the underflow (<40) and the 40-50 GeV gen region
        "under_up_4050_down": (lambda pt, eta, cat: np.where(pt < 40, 1 + d, np.where(low(pt), 1 - d, 1.0)), False),
        "under_down_4050_up": (lambda pt, eta, cat: np.where(pt < 40, 1 - d, np.where(low(pt), 1 + d, 1.0)), False),
        # failing / selected ratio inside 40-50 GeV, with an eta dependence (not absorbable by one fail column)
        "fail4050_eta_tilt": (lambda pt, eta, cat: np.where(low(pt) & (pt >= 40) & (cat == 1), 1 + d * eta / 1.9, 1.0),
                              False),
        "fail4050_up": (lambda pt, eta, cat: np.where(low(pt) & (pt >= 40) & (cat == 1), 1 + d, 1.0), False),
        # eta tilt only below 50 GeV (all categories)
        "low_eta_tilt": (lambda pt, eta, cat: np.where(low(pt), 1 + a * eta, 1.0), False),
        # composition inside the underflow: 30-40 vs below 30
        "under_30_40_up": (lambda pt, eta, cat: np.where((pt >= 30) & (pt < 40), 1 + d,
                                                         np.where(pt < 30, 1 - d, 1.0)), False),
        # failing pairs with gen >= 50 GeV stay MC-fixed in every layout
        "out_of_selection_ge50_up": (lambda pt, eta, cat: np.where((cat == 1) & (pt >= 50), 1 + d, 1.0), False),
        "out_of_selection_ge50_down": (lambda pt, eta, cat: np.where((cat == 1) & (pt >= 50), 1 - d, 1.0), False),
    }
    if cp5_fn is not None:
        s["cp5_shape"] = (cp5_fn, True)
    return s


def pseudo_layout(fam: RB.Family, edges, weight_fn, renormalise):
    """Extended layout of the MC family reweighted pair by pair (``mc_closure.reweight_family``)."""
    return RB.extended_flatten(MC.reweight_family(fam, weight_fn, renormalise=renormalise), edges)


# --------------------------------------------------------------------------------------------------
# Grid mapping for the Step 1 benchmark plots and ROOT output


def to_grid(model: Step2Model, edges, free_values, row_values=None):
    """Map free-column values (and row values) on the ``technical_closure`` grid (45-50 block + intervals) x eta.

    Reported cells go to their cell; fiducial 40-50 groups are spread uniformly over their eta bins (group average
    per bin, for display: the unfolding does not resolve eta inside a group); fail and underflow columns are not on
    the grid. Rows map one to one. Missing cells are NaN.
    """
    n = model.n_eta
    ng = len(edges) * n                            # 45-50 block + (len(edges) - 1) intervals, each x n eta bins
    g = np.full(ng, np.nan)
    rep = np.nonzero(model.kind == "reported")[0]
    g[n + model.kept] = np.asarray(free_values)[rep]
    # fiducial 40-50 groups: contiguous eta bins in eta order (``column_groups``), spread as a group average
    start = 0
    for c in np.nonzero(model.kind == "fid4050")[0]:
        m = len(model.groups[c][2])
        g[start:start + m] = free_values[c] / m
        start += m
    r = None
    if row_values is not None:
        r = np.full(ng, np.nan)
        r[:n] = row_values[:n]
        r[n + model.kept] = row_values[n:]
    return g, r
