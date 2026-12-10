"""Closure gallery: reco, forward-folded reco, unfolded and gen distributions for every unfolding case and closure step.

User request (2026-12-10): "For each case show closures for each step, technical, technical for split samples,
regularization. This request is about reco vs reco unfolded vs gen, forward-folded distributions, response matrices".
Plan and critique: review/Claude_closure_gallery_plan.md.

Cases
-----
* extended ``B_CR`` / ``B_G4``: free-column models on the extended layout (``closure_step2.Step2Model``): kernel K,
  MC-fixed background b, prior; rows = reco 40-50 block (n_eta rows), kept reported reco cells (``model.kept``
  order), then control-region rows (B_CR only) -- ``closure_step2.build_model`` / ``closure_region.build_model``.
  Forward folding: K u + b (u = free-column estimate at the chosen k).
* ``fiducial``: ``fiducial_unfolding.FiducialModel`` on the kept reported cells; unfolding = purity x y -> D'Agostini
  on the column-normalised matched kernel K_m -> / efficiency. Forward folding to inclusive reco:
  (K_m (eff * u)) / purity, i.e. the matched reco implied by u divided by the nominal purity.

All values are in MC cross-section units per cell (not divided by the bin width unless a figure says so).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from hist_analysis.python import closure_step3 as S3
from hist_analysis.python import fiducial_unfolding as F
from hist_analysis.python import unfold_engine as UE

CASES = ("B_CR", "B_G4", "fiducial")
STEPS = ("technical", "split", "regularization", "regularization_pairwise")
STEP_TITLE = {"technical": "technical closure (same sample)",
              "split": "split-sample closure (controlled response, studied pseudo-data)",
              "regularization": "regularization closure (CP5 truth, model form)",
              "regularization_pairwise": "regularization closure (CP5 truth, pair-by-pair reweighted MC)"}
K_SCAN = (1, 2, 3, 4, 5, 6, 7, 8, 10, 15, 20, 30, 50, 100)


@dataclass
class StepResult:
    """One case x orientation x step at one k.

    ``y`` / ``folded`` / ``row_kind``: model rows ('low' = reco 40-50 block, 'reported', 'cr').
    ``u`` / ``t`` / ``t_err``: kept reported cells (model.kept order); ``reco`` = y on the same cells.
    ``free``: extended only, list of (label, kind, unfolded, true) for the non-reported free columns."""

    case: str
    orientation: str
    step: str
    k: int
    y: np.ndarray
    folded: np.ndarray
    row_kind: np.ndarray
    u: np.ndarray
    t: np.ndarray
    t_err: np.ndarray
    reco: np.ndarray
    reco_err: np.ndarray
    kept: np.ndarray
    n_eta: int
    free: list = field(default_factory=list)
    dropped_rows: int = 0
    scan_k: tuple = ()
    scan_u: np.ndarray = None          # (len(scan_k), n_kept) unfolded at every k of the scan
    scan_folded: np.ndarray = None     # (len(scan_k), n_rows)
    prior: np.ndarray = None           # D'Agostini starting truth on the kept cells (training gen of the response sample)
    engine: str = "numpy"
    u_numpy: np.ndarray = None         # numpy-engine result at k (engine cross-check when engine = 'roounfold')
    scan_u_err: np.ndarray = None      # (len(scan_k), n_kept) RooUnfold propagated error (data-like measured errors)
    scan_folded_err: np.ndarray = None # (len(scan_k), n_rows) error of the forward-folded rows, same covariance

    def at(self, k):
        """(unfolded, its error or None, folded, its error or None) at a scanned k."""
        i = list(self.scan_k).index(int(k))
        pick = lambda a: None if a is None else a[i]
        return self.scan_u[i], pick(self.scan_u_err), self.scan_folded[i], pick(self.scan_folded_err)

    @property
    def u_err(self):
        return self.at(self.k)[1]

    @property
    def folded_err(self):
        return self.at(self.k)[3]

    def low_block(self):
        """(y, folded) of the reco 40-50 rows (extended cases), else None."""
        m = self.row_kind == "low"
        return (self.y[m], self.folded[m]) if m.any() else None


def row_kinds(model) -> np.ndarray:
    """'low' (first n_eta rows), 'reported' (next len(kept) rows), 'cr' (rest) for an extended model."""
    n, nk = model.n_eta, len(model.kept)
    kind = np.full(len(model.rows), "cr", dtype=object)
    kind[:n] = "low"
    kind[n:n + nk] = "reported"
    return kind


def extended_step(case, orientation, step, model, rmap, y, t, t_err, y_err, k, *, t_free=None, scan=K_SCAN,
                  row_scale=None, engine="numpy", data_variance=None):
    """``engine='roounfold'``: RooUnfoldBayes with ``background_mode='handle_fakes'`` (b = fakes, normalisation fitted,
    ``unfold_engine``) on the same row-scaled system; ``data_variance`` (per model row, unscaled): data-like variance
    of y, propagated by RooUnfold into the errors of the unfolded cells and of the folded rows."""
    # prior on the kept cells = the model's free-column prior mapped to the reported cells (training gen)
    """Unfold y with ``model`` (numpy engine, fixed background) at k and fold back.

    ``t`` / ``t_err``: true values on the kept reported cells; ``t_free``: true free-column vector (optional, for the
    non-reported columns). Rows where the model predicts nothing but y > 0 are set to 0 (D'Agostini cannot use them;
    same treatment as ``closure_split.split_spread``) and counted in ``dropped_rows``."""
    y = np.asarray(y, float).copy()
    pred = model.kernel.sum(1) + model.background
    dead = (pred <= 0) & (y > 0)
    y[dead] = 0.0
    grid = tuple(sorted(set(scan) | {int(k)}))
    # row_scale: the analysis' statistical row weights (closure_joint.row_scale, 'data+mc'); D'Agostini is not
    # invariant under row scaling, so the per-orientation fits of the analysis are reproduced only with them.
    s = np.ones(len(y)) if row_scale is None else np.asarray(row_scale, float)
    ks, ys, bs = model.kernel * s[:, None], y * s, model.background * s
    ests = UE.unfold(ks, ys, bs, model.prior, grid)
    u_numpy = S3.reported_values(model, rmap, ests[grid.index(int(k))])
    u_err = f_err = None
    if engine == "roounfold":
        var = None if data_variance is None else np.asarray(data_variance, float) * s ** 2
        r = UE.unfold(ks, ys, bs, model.prior, grid, engine="roounfold", background_mode="handle_fakes",
                      variance=var, name=f"g_{case}_{orientation}_{step}")
        ests, covs = r if var is not None else (r, None)
        if covs is not None:
            col, frac = rmap
            # reported cells are est[col] * frac (linear): cov = C[col, col] frac frac^T; folded rows K C K^T
            u_err = np.sqrt(np.maximum(np.array([np.diag(c)[col] * frac ** 2 for c in covs]), 0))
            f_err = np.sqrt(np.maximum(np.einsum("ij,kjl,il->ki", model.kernel, covs, model.kernel), 0))
    elif engine != "numpy":
        raise ValueError(engine)
    est = ests[grid.index(int(k))]
    u = S3.reported_values(model, rmap, est)
    folded = model.kernel @ est + model.background
    kind = row_kinds(model)
    rep = kind == "reported"
    free = []
    if t_free is not None:
        for c, (lab, kd) in enumerate(zip(model.labels, model.kind)):
            if kd not in ("reported", "tied"):
                free.append((lab, kd, float(est[c]), float(t_free[c])))
    return StepResult(case, orientation, step, int(k), y, folded, kind, u, np.asarray(t, float),
                      np.asarray(t_err, float), y[rep], np.asarray(y_err, float)[rep], np.asarray(model.kept),
                      model.n_eta, free, int(dead.sum()), grid, S3.reported_values(model, rmap, ests),
                      ests @ model.kernel.T + model.background[None, :], S3.reported_values(model, rmap, model.prior),
                      engine, u_numpy, u_err, f_err)


def fiducial_fold(fm: F.FiducialModel, u):
    """Inclusive reco implied by the inclusive truth u: (K_m (eff * u)) / purity (0 where purity = 0)."""
    matched = fm.kernel @ (fm.efficiency * np.asarray(u, float))
    p = fm.purity
    return np.divide(matched, p, out=np.zeros_like(matched), where=p > 0)


def fiducial_step(orientation, step, fm: F.FiducialModel, y, t, t_err, y_err, k, *, scan=K_SCAN, engine="numpy",
                  roounfold_module=None, data_variance=None):
    """``engine='roounfold'``: ``fiducial_unfolding.RooUnfoldEngine`` (matched response, purity / efficiency from
    unfolding.py); with ``data_variance`` (per kept cell) its propagated covariance at every scanned k."""
    grid = tuple(sorted(set(scan) | {int(k)}))
    us = F.unfold_numpy(fm, np.asarray(y, float), grid)
    u_numpy = us[grid.index(int(k))]
    u_err = f_err = None
    if engine == "roounfold":
        eng = fm._cache.get("roounfold") or fm._cache.setdefault("roounfold", F.RooUnfoldEngine(fm, roounfold_module))
        if data_variance is None:
            us = eng.unfold(np.asarray(y, float), grid)
        else:
            us, covs = eng.unfold(np.asarray(y, float), grid, variance=data_variance, covariance_at="all")
            a = fm.kernel * fm.efficiency[None, :]
            a = np.divide(a, fm.purity[:, None], out=np.zeros_like(a), where=fm.purity[:, None] > 0)
            u_err = np.sqrt(np.maximum(np.array([np.diag(c) for c in covs]), 0))
            f_err = np.sqrt(np.maximum(np.einsum("ij,kjl,il->ki", a, covs, a), 0))
    elif engine != "numpy":
        raise ValueError(engine)
    u = us[grid.index(int(k))]
    folded = fiducial_fold(fm, u)
    kind = np.full(len(fm.kept), "reported", dtype=object)
    y = np.asarray(y, float)
    return StepResult("fiducial", orientation, step, int(k), y, folded, kind, u, np.asarray(t, float),
                      np.asarray(t_err, float), y, np.asarray(y_err, float), np.asarray(fm.kept), fm.n_eta,
                      scan_k=grid, scan_u=us, scan_folded=np.array([fiducial_fold(fm, v) for v in us]),
                      # inclusive prior: matched truth / efficiency (the fiducial chain starts from the matched truth)
                      prior=np.divide(fm.matched_truth, fm.efficiency, out=np.zeros_like(fm.truth),
                                      where=fm.efficiency > 0),
                      engine=engine, u_numpy=u_numpy, scan_u_err=u_err, scan_folded_err=f_err)


def fiducial_regularization_y(fm: F.FiducialModel, t_prime):
    """Regularization pseudo-data of the fiducial chain in the model form (analogue of y = K t' + b):
    y = K_m (eff * t') / purity with the nominal purity and efficiency."""
    return fiducial_fold(fm, t_prime)


def scan_metrics(res: StepResult):
    """Over all kept cells with t > 0, vs k: rms |u/t - 1|, |yield ratio - 1| and rms |folded/reco - 1|."""
    ok = res.t > 0
    rep = res.row_kind == "reported"
    okr = res.reco > 0
    rows = []
    for k, u, fo in zip(res.scan_k, res.scan_u, res.scan_folded):
        rows.append(dict(case=res.case, orientation=res.orientation, step=res.step, k=k,
                         unfolded_over_gen_rms=float(np.sqrt(np.mean((u[ok] / res.t[ok] - 1) ** 2))),
                         yield_dev=float(abs(u.sum() / res.t.sum() - 1)),
                         folded_over_reco_rms=float(np.sqrt(np.mean((fo[rep][okr] / res.reco[okr] - 1) ** 2)))))
    return rows


def fb_ratio(values, errors, pairs):
    """Forward / backward ratio per mirror pair (``closure_step3.fb_pairs``: forward = eta_CM > 0) and its error
    from independent bin errors (None -> 0)."""
    v = np.asarray(values, float)
    f, b = np.array([v[i] for i, _ in pairs]), np.array([v[j] for _, j in pairs])
    r = np.divide(f, b, out=np.zeros_like(f), where=b > 0)
    if errors is None:
        return r, np.zeros_like(r)
    e = np.asarray(errors, float)
    ef, eb = np.array([e[i] for i, _ in pairs]), np.array([e[j] for _, j in pairs])
    rel = np.sqrt(np.divide(ef, f, out=np.zeros_like(f), where=f > 0) ** 2
                  + np.divide(eb, b, out=np.zeros_like(b), where=b > 0) ** 2)
    return r, r * rel


def toys_extended(model, rmap, y, weights, row_scale, grid, n, seed):
    """Unfolded data-like toys of the pseudo-data y (``closure_step3.toy``: w * Poisson(y / w), w = MC per data count of
    the paired data orientation), with the nominal model and row scale: array (len(grid), n, n_kept)."""
    rng = np.random.default_rng(seed)
    ys = np.array([S3.toy(y, weights, rng) for _ in range(n)])
    s = np.ones(ys.shape[1]) if row_scale is None else np.asarray(row_scale, float)
    est = UE.unfold(model.kernel * s[:, None], ys * s[None, :], model.background * s, model.prior, grid)
    return S3.reported_values(model, rmap, est)


def toys_fiducial(fm: F.FiducialModel, y, scale, grid, n, seed):
    """Unfolded data-like toys of the fiducial pseudo-data: scale * Poisson(y / scale), scale = data variance / data
    count per cell (``fiducial_unfolding.toy_scale``): array (len(grid), n, n_kept)."""
    rng = np.random.default_rng(seed)
    ys = np.array([scale * rng.poisson(np.maximum(y, 0) / scale) for _ in range(n)])
    return np.moveaxis(F.unfold_numpy(fm, ys, grid), 1, 0)


def shape_chi2_vs_k(res: StepResult, toys, intervals: dict):
    """Per k and interval: the repository's closure chi2 (``closure_split.interval_metrics``: normalised eta shape,
    inverse toy covariance with the Hartlap factor, ndf = cells - 1) and a diagonal chi2/ndf (sum (u - t)^2 / var over
    the cells / n_cells, var = RooUnfold propagated variance when present, else the toy variance; ignores bin-to-bin
    correlations, secondary). ``toys``: (len(scan_k), n, n_kept)."""
    from hist_analysis.python import closure_split as CS
    rows = []
    for ik, (k, u) in enumerate(zip(res.scan_k, res.scan_u)):
        samples = toys[ik] - toys[ik].mean(axis=0)[None, :]   # toy spread (numpy engine), centred on the toy mean
        var = samples.var(axis=0, ddof=1) if res.scan_u_err is None else res.scan_u_err[ik] ** 2
        for iv, c in intervals.items():
            c = np.asarray(c)
            c = c[res.t[c] > 0]
            m = CS.interval_metrics(u, res.t, samples, c)
            ok = var[c] > 0
            diag = float(np.sum((u[c][ok] - res.t[c][ok]) ** 2 / var[c][ok]) / max(int(ok.sum()), 1))
            rows.append(dict(case=res.case, orientation=res.orientation, step=res.step, k=k, interval=iv,
                             chi2_ndf=m["chi2_ndf"], ndf=m["ndf"], chi2_ndf_diagonal=diag, yield_pull=m["yield_pull"]))
    return rows


def chi2_vs_k(res: StepResult, variance_by_k: dict, intervals: dict):
    """Diagonal chi2/ndf of the unfolded result against the true values at every scanned k that has a variance:
    sum_cells (u_k - t)^2 / var_k over cells with var_k > 0 and t > 0, ndf = number of those cells (per interval and
    over all cells). ``variance_by_k[k]``: per-cell variance (kept-cell order), e.g. the data-toy variance."""
    rows = []
    for k, u in zip(res.scan_k, res.scan_u):
        if k not in variance_by_k:
            continue
        var = np.asarray(variance_by_k[k], float)
        for iv, c in [("all", np.arange(len(res.t)))] + list(intervals.items()):
            c = np.asarray(c)
            ok = (var[c] > 0) & (res.t[c] > 0)
            chi2 = float(np.sum((u[c][ok] - res.t[c][ok]) ** 2 / var[c][ok]))
            rows.append(dict(case=res.case, orientation=res.orientation, step=res.step, k=k, interval=iv,
                             chi2=chi2, ndf=int(ok.sum()), chi2_ndf=chi2 / max(int(ok.sum()), 1)))
    return rows


def folded_chi2_vs_k(res: StepResult, y_var, intervals: dict):
    """Data description vs k: diagonal chi2/ndf of the forward-folded result against the measured reco on the reported
    rows, sum (folded_k - y)^2 / var_y over rows with var_y > 0 / their number (all reported rows and per interval;
    unfolding correlations ignored). ``y_var``: variance of y per model row."""
    rep = res.row_kind == "reported"
    v = np.asarray(y_var, float)[rep]
    y = res.y[rep]
    rows = []
    for k, f in zip(res.scan_k, res.scan_folded):
        fr = f[rep]
        for iv, c in [("all", np.arange(len(y)))] + list(intervals.items()):
            c = np.asarray(c)
            ok = v[c] > 0
            rows.append(dict(case=res.case, orientation=res.orientation, step=res.step, k=k, interval=iv,
                             ndf=int(ok.sum()), chi2_ndf=float(np.sum((fr[c][ok] - y[c][ok]) ** 2 / v[c][ok])
                                                              / max(int(ok.sum()), 1))))
    return rows


def metrics(res: StepResult, intervals: dict):
    """Per interval: rms and max |u/t - 1|, yield ratio u/t, rms |folded/reco - 1| (populated cells)."""
    rows = []
    rep = res.row_kind == "reported"
    fr = res.folded[rep]
    for iv, c in intervals.items():
        c = np.asarray(c)
        ok = res.t[c] > 0
        r = res.u[c][ok] / res.t[c][ok] - 1
        okr = res.reco[c] > 0
        rf = fr[c][okr] / res.reco[c][okr] - 1
        rows.append(dict(case=res.case, orientation=res.orientation, step=res.step, k=res.k, interval=iv,
                         unfolded_over_gen_rms=float(np.sqrt(np.mean(r ** 2))) if r.size else np.nan,
                         unfolded_over_gen_max=float(np.max(np.abs(r))) if r.size else np.nan,
                         yield_ratio=float(res.u[c].sum() / res.t[c].sum()) if res.t[c].sum() > 0 else np.nan,
                         folded_over_reco_rms=float(np.sqrt(np.mean(rf ** 2))) if rf.size else np.nan))
    return rows



# --------------------------------------------------------------------------------------------------
# Response matrices (values; figures in closure_gallery_plots.py)


def interval_migration(migration, kept, n_eta, n_intervals):
    """pT_ave migration (reco interval x truth interval), eta summed, column-normalised (columns = truth)."""
    it = np.asarray(kept) // n_eta
    m = np.zeros((n_intervals, n_intervals))
    np.add.at(m, (it[:, None].repeat(len(kept), 1), it[None, :].repeat(len(kept), 0)), migration)
    s = m.sum(0)
    return np.divide(m, s[None, :], out=np.zeros_like(m), where=s[None, :] > 0)


def eta_migration(migration, cells):
    """eta migration inside one interval (reco cells x truth cells of the interval), column-normalised over the
    whole reco range (so columns sum to the fraction staying in the interval)."""
    cells = np.asarray(cells)
    s = migration[:, cells].sum(0)
    blk = migration[np.ix_(cells, cells)]
    return np.divide(blk, s[None, :], out=np.zeros_like(blk), where=s[None, :] > 0)


def write_root(path, results, *, pt_edges, eta_edges):
    """TH2 (pT_ave x eta_CM) of u, t, reco and folded per case/orientation/step: <case>/<orientation>/<step>/..."""
    import json
    from hist_analysis.python import closure_joint_io as IO
    import ROOT
    f = ROOT.TFile.Open(str(path), "RECREATE")
    try:
        for r in results:
            d = f.mkdir(f"{r.case}/{r.orientation}/{r.step}") or f.GetDirectory(f"{r.case}/{r.orientation}/{r.step}")
            d.cd()
            rep = r.row_kind == "reported"
            for nm, v in (("unfolded", r.u), ("gen", r.t), ("reco", r.reco), ("folded", r.folded[rep])):
                IO._th2(ROOT, f"{nm}_k{r.k}" if nm in ("unfolded", "folded") else nm, v, r.kept, r.n_eta, pt_edges,
                        eta_edges).Write()
        f.cd()
        ROOT.TNamed("meta", json.dumps(dict(units="MC cross-section scale per cell", engine="numpy",
                                            cases=list(CASES), steps=list(STEPS)))).Write()
    finally:
        f.Close()
