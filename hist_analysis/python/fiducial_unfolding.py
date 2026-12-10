"""Step 6: classical fiducial-response unfolding (purity -> matched response -> efficiency) on the extended grid.

Companion of the extended-response notebook (``05_unfold2D_closure_step3_joint.ipynb``; ``closure_joint``,
``closure_region``): same response family (``jer_def_extra``), same reported cells (``DIJET_PTAVE_BINS`` from
50 GeV x 38 eta_CM bins in ``response_binning.FIDUCIAL_ETA``), same shared symmetric n_eff >= 25 mask, same MC
cross-section scale and the same data treatment (``closure_step3.data_equivalent_reco``), so the two final eta_CM
distributions can be compared cell by cell (user request 2026-12-10: two notebooks, ~same answer).

Model (one MC orientation), on the kept reported cells only:

    R_ij  = matched fiducial response: category-2 truth (gen pair selected) with gen in kept cell j and reco in
            kept cell i (``response_binning.flatten``, sub-block kept x kept);
    M_i   = inclusive measured reco (``Measured``: every selected reco pair, so category-1 truth, gen outside the
            grid and masked truth cells all count as impurity);
    T_j   = inclusive fiducial truth (category 2) in kept cell j;
    purity p_i = sum_j R_ij / M_i,  efficiency e_j = sum_i R_ij / T_j  (``unfolding.prepare_factorized_corrections``
            definition: matched / inclusive, clipped to [0, 1], 0 for an empty inclusive bin);
    u = D'Agostini_k(R, prior = sum_i R_ij)(p * y) / e.

With y = M of the same sample, p * y = sum_j R_ij exactly, the matched truth is a fixed point of every D'Agostini
iteration and u = T at any k (technical closure).

Engines (``ENGINES``): 'roounfold' (``unfolding.build_roounfold_response(matched_only=True)`` +
``unfolding.unfold_bayes``, RooUnfoldBayes without smoothing, prior = response truth = matched truth) and 'numpy'
(``mc_closure.unfold`` with zero background: the same recursion; RooUnfoldBayes.cxx ``unfold()`` normalises the
prior, which cancels in the update). RooUnfoldBayes recomputes the error-propagation matrix at every iteration, so
its cost grows as k x n^3 (measured 0.45 s per iteration at 638 cells): toy/replica spreads default to 'numpy'.

Uncertainties (``closure_step3.Spread`` convention): pairs (response replica i, data toy i); total = toy i unfolded
with replica i, response = nominal y with replica i, data = toy i with the nominal response. Replicas:
``mc_closure.replica_family`` (Response, Miss and Fake cells redrawn with their n_eff; truth, measured, purity,
efficiency and prior follow the replica). Toys: Poisson in data counts per kept reco cell, n_i = y_i^2 / Var(y_i)
(exact for a cell inside one trigger stream: data_equivalent_reco scales each stream by one factor and the reported
intervals never cross the stream edges 80/100/120 GeV).

Orientations: ``unfolding.py`` has no stacked system, so each MC orientation is unfolded with its own paired data
run (``histogram_io.DATA_DIRECTION_FOR_MC``) and the results are combined per pT_ave interval with inverse total variance
weights (``combine``); data runs and MC samples of the two orientations are independent.
"""
from __future__ import annotations

import json
from array import array
from dataclasses import dataclass, field

import numpy as np

from hist_analysis.python import closure_step3 as S3
from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

ENGINES = ("roounfold", "numpy")
K_GRID = S3.K_GRID                    # (1..10, 15, 20, 30, 50, 100); user 2026-12-10: never above 100
RESPONSE_SCALE = 1.0e12               # common RooUnfold scale (05_unfold2D_regularization.ipynb RESPONSE_SCALE)


# --------------------------------------------------------------------------------------------------
# Model


@dataclass
class FiducialModel:
    """Fiducial matched response on the kept reported cells of one MC orientation (MC cross-section scale)."""

    migration: np.ndarray          # R[reco kept i, truth kept j]
    migration_sumw2: np.ndarray
    measured: np.ndarray           # inclusive reco M_i (Measured)
    measured_sumw2: np.ndarray
    truth: np.ndarray              # inclusive fiducial truth T_j (category 2)
    truth_sumw2: np.ndarray
    kept: np.ndarray               # reported-cell indices (interval * n_eta + eta bin), same order as rows/columns
    n_eta: int
    source: str = ""
    _cache: dict = field(default_factory=dict, repr=False)

    @property
    def matched_reco(self):
        return self.migration.sum(1)

    @property
    def matched_truth(self):
        return self.migration.sum(0)

    @property
    def purity(self):
        """matched / inclusive reco, clipped to [0, 1] as ``unfolding.prepare_factorized_corrections``."""
        return np.clip(np.divide(self.matched_reco, self.measured, out=np.zeros_like(self.measured),
                                 where=self.measured > 0), 0.0, 1.0)

    @property
    def efficiency(self):
        """matched / inclusive fiducial truth, clipped to [0, 1] as ``unfolding.prepare_factorized_corrections``."""
        return np.clip(np.divide(self.matched_truth, self.truth, out=np.zeros_like(self.truth),
                                 where=self.truth > 0), 0.0, 1.0)

    @property
    def kernel(self):
        """Column-normalised matched response (each populated column sums to 1)."""
        mt = self.matched_truth
        return np.divide(self.migration, mt[None, :], out=np.zeros_like(self.migration), where=mt[None, :] > 0)


def build_model(fam: RB.Family, edges, keep) -> FiducialModel:
    """Fiducial model of one family on the reported cells ``keep`` (bool, interval * n_eta + eta)."""
    fl = RB.flatten(fam, edges)
    kept = np.nonzero(np.asarray(keep, bool))[0]
    if len(keep) != fl.n_pt * fl.n_eta:
        raise ValueError(f"mask has {len(keep)} cells, grid has {fl.n_pt * fl.n_eta}")
    ix = np.ix_(kept, kept)
    return FiducialModel(fl.migration[0][ix], fl.migration[1][ix], fl.measured[0][kept], fl.measured[1][kept],
                         fl.truth[0][kept], fl.truth[1][kept], kept, fl.n_eta, fam.source)


def intervals(model: FiducialModel, edges) -> dict:
    """{'a-b': positions in model.kept} (same keys and order as ``closure_step3.interval_index``)."""
    which = model.kept // model.n_eta
    return {f"{a:g}-{b:g}": np.nonzero(which == i)[0] for i, (a, b) in enumerate(zip(edges[:-1], edges[1:]))}


def reco_cells(fam: RB.Family, edges, kept, values):
    """Sum a native (reco pT, reco eta) array with flow bins (shape of ``fam.measured.w``) into the kept cells."""
    _, (rp, re), n_pt, n_eta = RB.cell_maps(fam, edges)
    values = np.asarray(values, float)
    if values.shape != fam.measured.w.shape:
        raise ValueError(f"expected a native reco array of shape {fam.measured.w.shape}, got {values.shape}")
    xs, ys = np.meshgrid(np.arange(values.shape[0]), np.arange(values.shape[1]), indexing="ij")
    gi = RB.global_index(rp, re, xs.ravel(), ys.ravel(), n_eta)     # same mapping as response_binning.flatten
    ok = gi >= 0
    full = np.bincount(gi[ok], values.ravel()[ok], n_pt * n_eta)
    return full[np.asarray(kept)]


def data_input(fam: RB.Family, edges, kept, data_paths: dict):
    """Data reco on the kept cells at the MC scale and its variance (``closure_step3.data_equivalent_reco``)."""
    deq, var, _, _, _ = S3.data_equivalent_reco(fam, data_paths)
    return reco_cells(fam, edges, kept, deq), reco_cells(fam, edges, kept, var)


def toy_scale(y, var):
    """MC-scale units per data count of every cell (Var / y); 1 for empty cells (their toys stay 0)."""
    y, var = np.asarray(y, float), np.asarray(var, float)
    return np.where(y > 0, np.divide(var, y, out=np.ones_like(y), where=y > 0), 1.0)


# --------------------------------------------------------------------------------------------------
# Engines


def unfold_numpy(model: FiducialModel, y, k_grid=K_GRID):
    """Inclusive truth estimates on the kept cells: (len(k_grid), n) or, for a batch y (m, n), (m, len(k_grid), n).

    ``mc_closure.unfold`` with zero background and the matched truth as prior (``strict=False`` so that a replica
    row that fluctuated to an empty kernel row is ignored, as in ``mc_closure.replica_spread``).
    """
    y = np.asarray(y, float)
    signal = y * model.purity
    est, _ = MC.unfold(model.kernel, signal, np.zeros(model.kernel.shape[0]), model.matched_truth, max(k_grid),
                       strict=False)
    est = est[np.asarray(k_grid) - 1]                       # (k, n) or (k, m, n)
    e = model.efficiency
    inv = np.divide(1.0, e, out=np.zeros_like(e), where=e > 0)
    out = est * inv
    return np.moveaxis(out, 0, 1) if y.ndim == 2 else out


def _th1(ROOT, name, values, variances=None):
    n = len(values)
    h = ROOT.TH1D(name, ";kept reported cell;yield", n, 0.5, n + 0.5)
    h.SetDirectory(0)
    h.Sumw2()
    for i, v in enumerate(np.asarray(values, float)):
        h.SetBinContent(i + 1, float(v))
        if variances is not None:
            h.SetBinError(i + 1, float(np.sqrt(max(variances[i], 0.0))))
    return h


def _th2_response(ROOT, name, w, w2):
    n_r, n_t = w.shape
    h = ROOT.TH2D(name, ";reco kept cell;truth kept cell", n_r, 0.5, n_r + 0.5, n_t, 0.5, n_t + 0.5)
    h.SetDirectory(0)
    h.Sumw2()
    for i, j in zip(*np.nonzero(w)):
        h.SetBinContent(int(i) + 1, int(j) + 1, float(w[i, j]))
        h.SetBinError(int(i) + 1, int(j) + 1, float(np.sqrt(w2[i, j])))
    return h


class RooUnfoldEngine:
    """RooUnfoldBayes on the matched fiducial response through the ``unfolding.py`` helpers.

    The response marginals, purity and efficiency are computed by ``unfolding.calculate_response_diagnostics``,
    ``validate_response_accounting`` and ``prepare_factorized_corrections`` and checked against the numpy
    definitions of ``FiducialModel`` (``max_correction_difference``).
    """

    def __init__(self, model: FiducialModel, roounfold_module, *, name="fid", scale=RESPONSE_SCALE,
                 tolerance=1e-9):
        import ROOT
        from hist_analysis.python import unfolding as U
        self.ROOT, self.U, self.module, self.model, self.name = ROOT, U, roounfold_module, model, name
        self.response = _th2_response(ROOT, f"{name}Response", model.migration, model.migration_sumw2)
        self.truth = _th1(ROOT, f"{name}Truth", model.truth, model.truth_sumw2)
        self.measured = _th1(ROOT, f"{name}Measured", model.measured, model.measured_sumw2)
        self.diagnostics = U.calculate_response_diagnostics(self.response, self.truth, self.measured,
                                                            tolerance=tolerance * max(model.measured.max(), 1e-300))
        self.accounting = U.validate_response_accounting(self.response, self.truth, self.measured, self.diagnostics,
                                                         tolerance=tolerance)
        corr = U.prepare_factorized_corrections(self.measured, self.measured, self.diagnostics.matched_measured,
                                                self.truth, self.diagnostics.matched_truth,
                                                name_prefix=f"{name}Factorized", tolerance=tolerance)
        self.purity_h, self.efficiency_h = corr.purity, corr.efficiency
        self.bundle = U.build_roounfold_response(roounfold_module, self.diagnostics.matched_truth,
                                                 self.diagnostics.matched_measured, self.response, scale=scale,
                                                 require_fakes=False, matched_only=True, name=f"{name}Matched")
        p = np.array([self.purity_h.GetBinContent(i + 1) for i in range(len(model.kept))])
        e = np.array([self.efficiency_h.GetBinContent(i + 1) for i in range(len(model.kept))])
        self.max_correction_difference = float(max(np.max(np.abs(p - model.purity)),
                                                   np.max(np.abs(e - model.efficiency))))

    def unfold(self, y, k_grid=K_GRID, *, variance=None, covariance_at=None):
        """(len(k_grid), n) inclusive truth; with ``covariance_at=k`` also the RooUnfold covariance (n, n) of the
        efficiency-corrected result at that k (``covariance_at='all'``: list of covariances at every k) (measurement errors sqrt(variance) x purity; response fixed)."""
        U, n = self.U, len(self.model.kept)
        h = _th1(self.ROOT, f"{self.name}Input", y, variance)
        signal = U.apply_purity_correction(h, self.purity_h, name=f"{self.name}Signal")
        out, cov = [], None
        for k in k_grid:
            want = covariance_at == "all" or (covariance_at is not None and int(k) == int(covariance_at))
            res = U.unfold_bayes(self.module, self.bundle, signal, iterations=int(k), handle_fakes=False,
                                 calculate_covariance=want, suppress_native_output=True, name=f"{self.name}U{k}")
            if want:
                corrected, c = U.apply_efficiency_correction(res.histogram, res.covariance, self.efficiency_h,
                                                             name=f"{self.name}Eff{k}")
                cv = np.array([[c[i][j] for j in range(n)] for i in range(n)])
                cov = cv if covariance_at != "all" else (cov or []) + [cv]
            else:
                corrected = res.histogram
                e = self.model.efficiency
                corrected = corrected.Clone(f"{self.name}Eff{k}")
                for i in range(n):
                    corrected.SetBinContent(i + 1, corrected.GetBinContent(i + 1) / e[i] if e[i] > 0 else 0.0)
            out.append([corrected.GetBinContent(i + 1) for i in range(n)])
        out = np.array(out)
        if covariance_at == "all":
            cov = np.array(cov)
        return (out, cov) if covariance_at is not None else out


def unfold(model: FiducialModel, y, k_grid=K_GRID, engine="numpy", roounfold_module=None):
    """Dispatch: ``engine`` in ENGINES. A batch y (m, n) returns (m, len(k_grid), n)."""
    if engine == "numpy":
        return unfold_numpy(model, y, k_grid)
    if engine != "roounfold":
        raise ValueError(f"engine must be one of {ENGINES}")
    eng = model._cache.get("roounfold")
    if eng is None:
        eng = model._cache["roounfold"] = RooUnfoldEngine(model, roounfold_module)
    y = np.asarray(y, float)
    if y.ndim == 2:
        return np.array([eng.unfold(v, k_grid) for v in y])
    return eng.unfold(y, k_grid)


# --------------------------------------------------------------------------------------------------
# Paired spread and combination


def paired_spread(fam: RB.Family, model: FiducialModel, edges, keep, y, var, n, seed_replicas, seed_toys,
                  k_grid=K_GRID, engine="numpy", roounfold_module=None) -> S3.Spread:
    """Paired replica/toy spread around the input y (kept cells, MC scale) with data variance ``var``.

    Returns ``closure_step3.Spread`` arrays (n, len(k_grid), n_kept) of the inclusive truth estimates.
    """
    rng_r, rng_t = np.random.default_rng(seed_replicas), np.random.default_rng(seed_toys)
    c = toy_scale(y, var)
    y = np.asarray(y, float)
    toys = np.array([S3.toy(y, c, rng_t) for _ in range(n)])
    tot, resp = [], []
    for i in range(n):
        rm = build_model(MC.replica_family(fam, rng_r), edges, keep)
        both = unfold(rm, np.vstack([toys[i], y]), k_grid, engine, roounfold_module)
        tot.append(both[0])
        resp.append(both[1])
    dat = unfold(model, toys, k_grid, engine, roounfold_module)
    return S3.Spread(np.array(tot), np.array(resp), np.asarray(dat))


def combination_weights(variances: dict, intervals: dict = None):
    """Inverse-variance weights {d: w_d} (sum 1) of independent measurements; variances {d: (..., n)}.

    ``intervals`` (name -> cell indices) given: ONE weight per orientation and pT_ave interval, from the summed
    variance of the interval's cells; every cell of the interval gets it. Per-cell weights (``intervals=None``) are
    biased where the data are sparse: a variance estimated around the observed counts is ~0 for an empty cell, which
    then takes almost all the weight (review/Claude_step6_fiducial_validation.md, check 4)."""
    if intervals is not None:
        variances = {d: _interval_sum(np.asarray(v, float), intervals) for d, v in variances.items()}
    inv = {d: np.divide(1.0, v, out=np.zeros_like(v, dtype=float), where=np.asarray(v) > 0)
           for d, v in variances.items()}
    tot = sum(inv.values())
    nd = len(inv)
    return {d: np.divide(x, tot, out=np.full_like(tot, 1.0 / nd), where=tot > 0) for d, x in inv.items()}


def _interval_sum(v, intervals: dict):
    """Each cell replaced by the sum of v over its interval's cells (last axis = cells)."""
    out = np.array(v, float, copy=True)
    for cells in intervals.values():
        out[..., cells] = v[..., cells].sum(axis=-1, keepdims=True)
    return out


def combine(values: dict, weights: dict):
    """sum_d w_d * values_d (values and weights broadcast on the last axis)."""
    return sum(np.asarray(weights[d]) * np.asarray(v, float) for d, v in values.items())


def combine_spread(spreads: dict, weights: dict) -> S3.Spread:
    """Combined paired samples: pair i of every orientation (independent draws) combined with fixed weights.

    ``weights[d]``: (len(k_grid), n) broadcast over the pairs."""
    n = min(getattr(s, "total").shape[0] for s in spreads.values())
    out = {}
    for kind in ("total", "response", "data"):
        out[kind] = combine({d: getattr(s, kind)[:n] for d, s in spreads.items()},
                            {d: np.asarray(w)[None] for d, w in weights.items()})
    return S3.Spread(out["total"], out["response"], out["data"])


# --------------------------------------------------------------------------------------------------
# ROOT output (mirrors closure_joint_io.write_results; layout in write_results)


def _th2_cells(ROOT, name, values, kept, n_eta, pt_edges, eta_edges, title=""):
    h = ROOT.TH2D(name, title, len(pt_edges) - 1, array("d", pt_edges), len(eta_edges) - 1, array("d", eta_edges))
    h.SetDirectory(0)
    for v, j in zip(np.asarray(values, float), kept):
        h.SetBinContent(int(j) // n_eta + 1, int(j) % n_eta + 1, float(v))
    return h


def write_results(path, *, unfolded, truth, measured, corrections, spreads, k_grid, spread_k_grid, k_chosen,
                  interval_cells, kept, n_eta, pt_edges, eta_edges, meta, roounfold_variance=None, checks=None):
    """One ROOT file per run, same directory scheme as ``closure_joint_io.write_results``:

        <set>/<model>/unfolded/<scenario>/k<k>     TH2D unfolded yield (x = pT_ave edges, y = eta_CM), MC scale
        <set>/<model>/truth/<scenario>             TH2D true yield (MC scenarios only)
        <set>/<model>/measured/<scenario>          TH2D reco input y before the purity correction (MC scale)
        <set>/<model>/purity, efficiency           TH2D (single orientations only; reco resp. truth cells)
        <set>/<model>/variance_<kind>/k<k>         TH2D per-cell variance of the unfolded data yield, kind = total
                                                   (replica + toy), response, data; k on ``spread_k_grid``
        <set>/<model>/variance_roounfold/k<k>      TH2D diagonal of the RooUnfold covariance (data, response fixed)
        <set>/<model>/shape_cov_k_chosen/<a_b>     TH2D total covariance of the normalised eta shape at k_chosen
        <checks>/<name>                            TH2D or TNamed diagnostics (optional)
        meta                                       TNamed JSON: k grids, chosen k, kept cells, edges, inputs

    ``unfolded[(set, model, scenario)]``: (len(k_grid), n_kept); ``truth`` / ``measured``: (n_kept);
    ``corrections[(set, model)] = (purity, efficiency)``; ``spreads[(set, model)]``: Spread with
    (n_pairs, len(spread_k_grid), n_kept); ``k_chosen[(set, model)]``; ``interval_cells``: {name: positions}.
    Masked cells stay empty. Bias = unfolded - truth; MSE per cell = bias^2 + variance.
    """
    import ROOT
    kept = np.asarray(kept)
    f = ROOT.TFile.Open(str(path), "RECREATE")
    try:
        def cd(*parts):
            d = f
            for p in parts:
                d = d.GetDirectory(p) or d.mkdir(p)
            d.cd()
            return d
        th2 = lambda name, v: _th2_cells(ROOT, name, v, kept, n_eta, pt_edges, eta_edges)
        for (o, m, sc), u in unfolded.items():
            cd(o, m, "unfolded", sc)
            for ik, k in enumerate(k_grid):
                th2(f"k{k}", u[ik]).Write()
        for (o, m, sc), t in truth.items():
            cd(o, m, "truth")
            th2(sc, t).Write()
        for (o, m, sc), y in measured.items():
            cd(o, m, "measured")
            th2(sc, y).Write()
        for (o, m), (p, e) in corrections.items():
            cd(o, m)
            th2("purity", p).Write()
            th2("efficiency", e).Write()
        for (o, m), sp in spreads.items():
            for kind in ("total", "response", "data"):
                cd(o, m, f"variance_{kind}")
                var = np.var(getattr(sp, kind), axis=0, ddof=1)
                for ik, k in enumerate(spread_k_grid):
                    th2(f"k{k}", var[ik]).Write()
            ik = list(spread_k_grid).index(k_chosen[o, m])
            cd(o, m, "shape_cov_k_chosen")
            for iv, cells in interval_cells.items():
                cov = np.cov(S3.shape(sp.total[:, ik], cells), rowvar=False)
                eta = kept[cells] % n_eta
                h = ROOT.TH2D(iv.replace("-", "_"), f"{iv} GeV, k = {k_chosen[o, m]}; eta bin; eta bin",
                              len(eta), 0, len(eta), len(eta), 0, len(eta))
                h.SetDirectory(0)
                for a in range(len(eta)):
                    h.GetXaxis().SetBinLabel(a + 1, str(int(eta[a])))
                    h.GetYaxis().SetBinLabel(a + 1, str(int(eta[a])))
                    for b in range(len(eta)):
                        h.SetBinContent(a + 1, b + 1, float(cov[a, b]))
                h.Write()
        for (o, m), (k, v) in (roounfold_variance or {}).items():
            cd(o, m, "variance_roounfold")
            th2(f"k{k}", v).Write()
        for name, v in (checks or {}).items():
            cd("checks")
            (ROOT.TNamed(name, json.dumps(v, default=float)) if isinstance(v, dict) else th2(name, v)).Write()
        f.cd()
        meta = dict(meta, k_grid=list(map(int, k_grid)), spread_k_grid=list(map(int, spread_k_grid)),
                    kept=list(map(int, kept)), n_eta=int(n_eta), pt_edges=list(map(float, pt_edges)),
                    eta_edges=list(map(float, eta_edges)),
                    k_chosen={f"{o}/{m}": int(k) for (o, m), k in k_chosen.items()})
        ROOT.TNamed("meta", json.dumps(meta, default=str)).Write()
    finally:
        f.Close()


# --------------------------------------------------------------------------------------------------
# Figures (PDF; one file per pT_ave interval plus a compilation; square panels)


def _eta_centres(kept, cells, n_eta, eta_edges):
    e = np.asarray(eta_edges, float)
    j = np.asarray(kept)[cells] % n_eta
    return 0.5 * (e[j] + e[j + 1]), e[j + 1] - e[j]


def _header(ax, right_label, data):
    import mplhep as hep
    hep.cms.label("Internal", data=data, ax=ax, rlabel=right_label, fontsize=15)   # "Simulation Internal" for MC


def plot_intervals(curves, *, interval_cells, kept, n_eta, eta_edges, path, right_label, ylabel, data=True,
                   normalise=True, ylim=None, ref=None, save_png=False, cols=4, legend_loc="lower center"):
    """One figure per interval (``path / <a_b>.pdf``) and a compilation (``path / all_intervals.pdf``).

    ``curves[label] = (values (n_kept), sigma (n_kept) or None)``; with ``normalise`` the values (and sigma) are
    divided by the interval sum and the eta bin width (1/N dN/deta_CM). ``ref``: horizontal reference line."""
    from pathlib import Path
    from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _plt, _save
    plt, _ = _plt()
    path = Path(path)
    names = list(interval_cells)

    def draw(ax, iv):
        cells = interval_cells[iv]
        x, wid = _eta_centres(kept, cells, n_eta, eta_edges)
        for n, (lab, (v, s)) in enumerate(curves.items()):
            v = np.asarray(v, float)[cells]
            s = None if s is None else np.asarray(s, float)[cells]
            if normalise:
                tot = v.sum()
                v, s = v / tot / wid, (None if s is None else s / tot / wid)
            off = 0.012 * (n - (len(curves) - 1) / 2)
            ax.errorbar(x + off, v, yerr=s, fmt=MARKERS[n % 7], color=COLORS[n % 7], ms=4, lw=0.9, label=lab)
        if ref is not None:
            ax.axhline(ref, color="k", lw=0.7, ls="--")
        if ylim is not None:
            ax.set_ylim(*ylim)
        ax.set_xlim(eta_edges[0], eta_edges[-1])
        ax.set_xlabel(r"$\eta_{\rm CM}^{\rm dijet}$")
        ax.text(0.04, 0.95, rf"{iv} GeV $p_{{\rm T}}^{{\rm ave}}$", transform=ax.transAxes, va="top", fontsize=14)

    out = []
    for iv in names:
        fig, ax = plt.subplots(figsize=(8, 8))
        draw(ax, iv)
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=12, frameon=False, loc=legend_loc)
        _header(ax, right_label, data)
        fig.tight_layout()
        out.append(_save(fig, path / iv.replace("-", "_"), save_png))
    c = min(cols, len(names))
    r = int(np.ceil(len(names) / c))
    fig, axes = plt.subplots(r, c, figsize=(5 * c, 5 * r), squeeze=False)
    for a in axes.flat[len(names):]:
        a.set_visible(False)
    for ax, iv in zip(axes.flat, names):
        draw(ax, iv)
        ax.xaxis.label.set_size(12)
        ax.tick_params(labelsize=10)
    axes[0][0].set_ylabel(ylabel, fontsize=12)
    axes[0][0].legend(fontsize=9, frameon=False, loc=legend_loc)
    _header(axes[0][0], right_label, data)
    fig.tight_layout()
    out.append(_save(fig, path / "all_intervals", save_png))
    return out


def plot_engine_agreement(k_grid, diffs: dict, *, path, right_label, save_png=False):
    """max_cells |u_roounfold / u_numpy - 1| (and technical-closure |u/T - 1|) vs k, one curve per label."""
    from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _plt, _save
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(8, 8))
    for n, (lab, (ks, v)) in enumerate(diffs.items()):
        ax.plot(ks, np.maximum(v, 1e-18), MARKERS[n % 7] + "-", color=COLORS[n % 7], ms=5, lw=1, label=lab)
    ax.axhline(1e-9, color="k", ls="--", lw=0.7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-18, 1e-3)
    ax.set_xlabel("iterations k")
    ax.set_ylabel("max relative difference over cells")
    ax.legend(fontsize=11, frameon=False, loc="upper left")
    _header(ax, right_label, False)
    fig.tight_layout()
    return _save(fig, path, save_png)
