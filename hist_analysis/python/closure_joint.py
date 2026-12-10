"""Joint unfolding of both beam orientations (plan section I/I2 of review/Claude_closure_revisit_plan.md).

One D'Agostini system with one set of free truth columns shared by the orientations and one block of reco rows per
orientation, each block with its own response (its own MC). The orientations are combined at the level of the
likelihood, not by adding histograms:

* every orientation's rows are scaled to effective counts, y'_d = s_d y_d, K'_d = s_d K_d, b'_d = s_d b_d, with
  s = 1 / (w + V/M) from the data AND MC statistics of the row (``row_scale``, 'data+mc'); w_d is the row's data-like weight (MC expected yield / data count of its trigger stream, the rule of
  ``mc_closure.stream_weights``; MC labels are paired with the data run of the orientation contract,
  ``histogram_io.DATA_DIRECTION_FOR_MC``). The D'Agostini (Poisson EM) update then weights every row by its data and
  MC statistics (critique B2, validation H1); 'data' (s = 1/w) and 'none' (s = 1) are references.
* the free truth u stays at the MC cross-section scale, common to both MCs (p/Pb truth ratio 0.998, plan I).
* a single orientation is the same construction with one block, so separate and joint results use one convention.

The column sum of the stacked kernel is sum_d sum_rows s K (a statistics-weighted efficiency), not a per-orientation
efficiency (critique N5): do not read ``JointModel.model.efficiency`` as one.

The true value of a closure test is the combination of the per-orientation truths with the weights each orientation
carries in the fit, sum_rows s K per free column (critique N1); in a physical scenario the two truths differ only by
MC statistics and, for data-driven weights, by the per-orientation data/MC ratios.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from hist_analysis.python import closure_step2 as S2
from hist_analysis.python import closure_step3 as S3


@dataclass
class JointModel:
    model: S2.Step2Model          # stacked model in effective-count units s * (MC scale) (rows of all orientations)
    orientations: tuple           # MC orientation labels, in row-block order
    slices: dict                  # orientation -> slice of the stacked rows
    weights: dict                 # orientation -> row data-like weights w_d (MC expected / data count)
    column_weight: dict           # orientation -> share of the fit per free column (sum_rows s K, normalised)
    rmap: tuple                   # (column, fraction) of every kept reported cell in the joint model
    row_scale: dict               # orientation -> factor applied to that orientation's MC-scale rows (see stack)
    weighting: str = "data+mc"    # 'data+mc' (nominal), 'data' or 'none'


def _check_columns(models: dict):
    """The free columns must be the same physics bins in every orientation: same kinds, labels and kept cells
    (critique N3). Layout indices may differ (e.g. CR rows), labels may not."""
    ref_name = next(iter(models))
    ref = models[ref_name]
    for d, m in models.items():
        if list(m.kind) != list(ref.kind) or m.labels != ref.labels:
            diff = [(a, b) for a, b in zip(m.labels, ref.labels) if a != b][:3]
            raise ValueError(f"free columns of {d} differ from {ref_name} ({len(m.labels)} vs {len(ref.labels)}; "
                             f"first differences {diff})")
        if not np.array_equal(m.kept, ref.kept) or m.n_eta != ref.n_eta:
            raise ValueError(f"kept reported cells of {d} differ from {ref_name}")


WEIGHTINGS = ("data+mc", "data", "none")


def row_scale(model: S2.Step2Model, w, weighting: str):
    """Factor turning one orientation's MC-scale rows into the units the D'Agostini (Poisson EM) fit weights by.

    * 'data+mc' (nominal; user request 2026-12-09, validation H1 of review/Claude_step3_joint_validation.md): effective
      counts. A row with expected data count N = M / w and MC measured M with Sumw2 V has relative variance
      1 / N + V / M^2; scaling it to n_eff = 1 / (1/N + V/M^2) counts makes the Poisson EM weight it by its data AND MC
      statistics: s = n_eff / M = 1 / (w + V / M). Rows with no MC content use 1 / w.
    * 'data': data counts only, s = 1 / w (rows weighted by data statistics, MC statistics ignored in the weighting).
    * 'none': s = 1, rows at the MC scale (reference without statistical weights).
    """
    w = np.asarray(w, float)
    if weighting == "data+mc":
        m, v = np.asarray(model.measured, float), np.asarray(model.measured_sumw2, float)
        extra = np.divide(v, m, out=np.zeros_like(m), where=m > 0)
        return 1.0 / (w + extra)
    if weighting == "data":
        return 1.0 / w
    if weighting == "none":
        return np.ones_like(w)
    raise ValueError(f"weighting must be one of {WEIGHTINGS}")


def stack(models: dict, weights: dict, rmaps: dict, *, weighting: str = "data+mc", scales: dict = None) -> JointModel:
    """Stack per-orientation models (``closure_step2.Step2Model``, same free columns) into one system.

    ``weights[d]``: per-row data-like weights of ``models[d]``; ``rmaps[d]``: ``closure_step3.reported_map`` of
    ``models[d]``. Works for one orientation as well.

    ``weighting`` (``row_scale``): 'data+mc' nominal, 'data' and 'none' are references for comparisons (user request
    2026-12-09). Toys are always drawn with each row's own data statistics. ``scales`` overrides the row scales (used
    for response replicas, which keep the nominal model's scales so that only the response fluctuates).
    """
    _check_columns(models)
    ds = tuple(models)
    k, b, m, s2, rows, sl = [], [], [], [], [], {}
    start = 0
    scale = {}
    for d in ds:
        md, w = models[d], np.asarray(weights[d], float)
        if w.shape != md.background.shape or np.any(w <= 0):
            raise ValueError(f"weights of {d} must be positive, one per row")
        scale[d] = np.asarray(scales[d], float) if scales is not None else row_scale(md, w, weighting)
        k.append(md.kernel * scale[d][:, None])
        b.append(md.background * scale[d])
        m.append(md.measured * scale[d])
        s2.append(md.measured_sumw2 * scale[d] ** 2)
        rows.append(md.rows)
        sl[d] = slice(start, start + len(w))
        start += len(w)
    colw = {d: (models[d].kernel * scale[d][:, None]).sum(0) for d in ds}
    total = sum(colw.values())
    share = {d: np.divide(colw[d], total, out=np.full_like(total, 1.0 / len(ds)), where=total > 0) for d in ds}
    # prior: fit-weighted mean of the per-orientation MC truths of the free columns (MC cross-section scale)
    prior = sum(share[d] * models[d].prior for d in ds)
    ref = models[ds[0]]
    joint = S2.Step2Model(np.vstack(k), np.concatenate(b), prior, np.concatenate(m), np.concatenate(s2),
                          np.concatenate(rows), ref.groups, ref.kind, ref.labels, ref.kept, ref.n_eta,
                          ref.fixed_columns)
    # reported-cell map: same columns everywhere; a 'tied' column's split fraction is the fit-weighted mean
    col = rmaps[ds[0]][0]
    for d in ds:
        if not np.array_equal(rmaps[d][0], col):
            raise ValueError(f"reported-cell columns of {d} differ")
    frac = sum(share[d][col] * rmaps[d][1] for d in ds)
    return JointModel(joint, ds, sl, {d: np.asarray(weights[d], float) for d in ds}, share, (col, frac), scale,
                      weighting)


def stack_y(jm: JointModel, ys: dict):
    """Stacked pseudo-data in the stacked units (s times the MC scale) from per-orientation MC-scale rows."""
    return np.concatenate([np.asarray(ys[d], float) * jm.row_scale[d] for d in jm.orientations])


def joint_truth(jm: JointModel, truths: dict):
    """True kept reported cells: per-orientation truths (kept-cell order) combined with the fit shares (N1)."""
    col = jm.rmap[0]
    return sum(jm.column_weight[d][col] * np.asarray(truths[d], float) for d in jm.orientations)


def unfold_reported(jm: JointModel, y, k_grid=S3.K_GRID, prior=None, fake_model="fixed"):
    """Kept reported cells (len(k_grid), n_kept) at the MC scale."""
    return S3.reported_values(jm.model, jm.rmap, S3.unfold_grid(jm.model, y, fake_model, k_grid, prior=prior))


def _counts_per_unit(jm: JointModel):
    """Data counts per stacked unit, per row: (1 / w) / row_scale."""
    return np.concatenate([1.0 / (jm.weights[d] * jm.row_scale[d]) for d in jm.orientations])


def toy(y, rng, jm: JointModel = None):
    """Data toy of the stacked expectation y: Poisson in data counts, returned in the stacked units."""
    c = 1.0 if jm is None else _counts_per_unit(jm)
    return rng.poisson(np.maximum(np.asarray(y, float), 0.0) * c) / c


def refold_residuals(jm: JointModel, y, k, fake_model="fixed"):
    """Per-orientation refold chi2/ndof at iteration k: sum over that orientation's rows of (y - refold)^2 / var in
    data counts, var = y (data, Poisson) + V / w^2 (MC Sumw2 of the row; validation 2 M2), divided by the number of
    populated rows. A direction-compatibility diagnostic
    (critique B1); not a goodness-of-fit test with exact ndf, since the free columns are fitted."""
    _, ref, _ = S2.unfold(jm.model, y, k, fake_model)
    c = _counts_per_unit(jm)
    r = ref[k - 1] * c
    yc = np.asarray(y, float) * c
    out = {}
    for d in jm.orientations:
        s = jm.slices[d]
        yy, rr = yc[s], r[s]
        var = yy + jm.model.measured_sumw2[s] * c[s] ** 2       # data + MC variance in data counts
        ok = yy > 0
        out[d] = float(((yy[ok] - rr[ok]) ** 2 / var[ok]).sum() / max(ok.sum(), 1))
    return out


SEED_ORDER = ("Pbgoing", "pgoing")        # fixed replica seed offset per MC orientation (validation L4)


def paired_spread(jm: JointModel, make_replica: dict, n, seed_replicas, seed_toys, k_grid=S3.K_GRID,
                  fake_model="fixed", y=None):
    """Paired spread of the kept reported cells, as ``closure_step3.paired_spread``.

    ``make_replica[d](rng)`` returns (model, rmap) of one response-statistics replica of orientation d. Each
    orientation draws from its own generator (seed_replicas + its index in ``SEED_ORDER``), so its replicas are
    independent of the other orientation's (critique N8) and identical between the joint and the separate fits. The data-like weights stay those of the nominal model (luminosity ratios).
    Toys are Poisson draws of the nominal stacked expectation ``y`` (default: the nominal measured rows).
    """
    y0 = jm.model.measured if y is None else np.asarray(y, float)
    rngs = {d: np.random.default_rng(seed_replicas + SEED_ORDER.index(d)) for d in jm.orientations}
    rng_t = np.random.default_rng(seed_toys)
    tot, resp, dat = [], [], []
    for _ in range(n):
        reps = {d: make_replica[d](rngs[d]) for d in jm.orientations}
        rj = stack({d: r[0] for d, r in reps.items()}, jm.weights, {d: r[1] for d, r in reps.items()},
                   weighting=jm.weighting, scales=jm.row_scale)
        yt = toy(y0, rng_t, jm)
        tot.append(unfold_reported(rj, yt, k_grid, fake_model=fake_model))
        resp.append(unfold_reported(rj, y0, k_grid, fake_model=fake_model))
        dat.append(unfold_reported(jm, yt, k_grid, fake_model=fake_model))
    return S3.Spread(np.array(tot), np.array(resp), np.array(dat))
