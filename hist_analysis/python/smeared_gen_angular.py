"""Angular part of the smeared-gen detector model (pass 2): per-jet eta and phi residuals.

For a gen jet with gen pT p and detector (stored, unflipped) eta, and X in {eta, phi}::

    Delta_X = mu_X(p, eta) + sigma_X(p, eta) * t

with t from the Gaussian-core plus double power-law density of ``smeared_gen_model`` (the same
density as the pT response R), truncated to Delta_X in [DELTA_RANGE] and, for X = eta, to
|eta + Delta_eta| <= JET_ETA_MAX (jet ID rejects reco |eta| > 3, processForestSimple.C:1328-1329;
the efficiency map already contains that loss, so the residual is conditional on passing).

- mu_X = d0 + d1 x + d2 x^2 + d3 / pTc, x = ln pTc;
- sigma_X = sqrt(N|N|/pTc^2 + S^2/pTc + C^2);
- pTc = min(clamp(p, PT_CLAMP), ptMax_X[eta row]) (the pT-model convention: no extrapolation);
- eta rows ANGULAR_ETA_EDGES (0.1 wide in |eta| < 3, 0.2 wide to 3.2), eta clamped to the range;
- tails: alphaL, alphaR quadratic in ln pT (clamped to the fitted range, then to [0.5, 5]) and
  nL, nR per signed region ANGULAR_TAIL_REGIONS (eta clamped).

Input: hRecoInclusiveJetDelta{Eta,Phi}RefPtEta (Delta, ref pT, ref eta), filled for the same
jets and weights as hRecoInclusiveJetJESPtEta (processForestSimple.C:3745-3749); the JES TH3
(10 GeV ref-pT bins) supplies the jet-weighted pT distribution inside each coarse residual pT bin.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from hist_analysis.python import smeared_gen_model as sgm

KEYS = {"eta": "hRecoInclusiveJetDeltaEtaRefPtEta", "phi": "hRecoInclusiveJetDeltaPhiRefPtEta"}
JES_KEY = "hRecoInclusiveJetJESPtEta"
PREFIX = {"eta": "hEta", "phi": "hPhi"}
ANGULAR_ETA_EDGES = np.round(np.r_[[-3.2], np.arange(-3.0, 3.0001, 0.1), [3.2]], 6)
ANGULAR_TAIL_REGIONS = ((-3.0, -2.6),) + sgm.TAIL_REGIONS + ((2.6, 3.0),)
PT_CELLS = ((30., 50.), (50., 80.), (80., 100.), (100., 120.), (120., 150.), (150., 180.), (180., 220.),
            (220., 280.), (280., 350.), (350., 450.), (450., 540.), (540., 1010.))
PT_CLAMP = sgm.PT_CLAMP
DELTA_RANGE = (-0.4, 0.4)
JET_ETA_MAX = 3.0
N_ETA_SUB = 5                 # ref-eta sub-points per row for the |eta'| <= 3 truncation
N_PT_COMPONENTS = 4           # at most this many pT components per (row, cell) in the tail mixture
MIN_CELL_ENTRIES = 200
MIN_CELL_TAIL_ENTRIES = 1000
# Tail-fit window: bins holding more than this fraction of the cell's jets. Lower than the R model's
# 1e-4 because the angular far tails (> 10 sigma, 0.1-0.4% of the jets) are spread over many
# 0.005-wide bins that each hold less than 1e-4 of the cell.
ANGULAR_TAIL_MIN_FRACTION = 1e-6
# Fixed-point iterations of the core calibration (see derive).
N_CALIBRATION = 3
# Cells used by the calibration: n_eff >= MIN_CELL_TAIL_ENTRIES (sparse cells made it unstable);
# per-iteration steps bounded to +-0.5 sigma and these ratios.
CALIBRATION_RATIO_BOUNDS = (0.8, 1.25)


# ----------------------------------------------------------------------------- data
def load_arrays(handle, kind):
    """(delta_edges, pt_edges, eta_edges, values, sumw2) of the residual TH3, in-range bins."""
    return sgm.th_arrays(handle.Get(KEYS[kind]))


def _index(edges, value):
    i = int(np.argmin(np.abs(edges - value)))
    if abs(edges[i] - value) > 1e-6:
        raise ValueError(f"{value} is not a bin edge of {list(np.round(edges, 4))}")
    return i


def _row_cell_delta(residual, eta_lo, eta_hi, pt_lo, pt_hi):
    (d_edges, pt_edges, eta_edges), values, sumw2 = residual
    ps = slice(_index(pt_edges, pt_lo), _index(pt_edges, pt_hi))
    es = slice(_index(eta_edges, eta_lo), _index(eta_edges, eta_hi))
    return values[:, ps, es].sum(axis=(1, 2)), np.sqrt(sumw2[:, ps, es].sum(axis=(1, 2)))


def _pt_components(jes, eta_lo, eta_hi, pt_lo, pt_hi, n_max=N_PT_COMPONENTS):
    """Jet-weighted pT points inside [pt_lo, pt_hi) for one eta row (JES TH3 bins, grouped)."""
    (_, pt_edges, eta_edges), values, _ = jes
    ps = slice(_index(pt_edges, pt_lo), _index(pt_edges, pt_hi))
    es = slice(_index(eta_edges, eta_lo), _index(eta_edges, eta_hi))
    w = values[:, ps, es].sum(axis=(0, 2))
    centres = 0.5 * (pt_edges[ps.start:ps.stop] + pt_edges[ps.start + 1:ps.stop + 1])
    if w.sum() <= 0:
        return np.array([]), np.array([])
    groups = np.array_split(np.arange(len(w)), min(n_max, len(w)))
    pts, weights = [], []
    for g in groups:
        if w[g].sum() > 0:
            pts.append(np.sum(w[g] * centres[g]) / w[g].sum())
            weights.append(w[g].sum())
    weights = np.array(weights)
    return np.array(pts), weights / weights.sum()


def _eta_sub_points(eta_lo, eta_hi, n=N_ETA_SUB):
    """Ref-eta points of a row. The |eta'| <= JET_ETA_MAX truncation can act only if the row reaches
    within max|Delta| of the edge; other rows need a single point (exact: no truncation there)."""
    if max(abs(eta_lo), abs(eta_hi)) < JET_ETA_MAX - DELTA_RANGE[1]:
        return np.array([0.5 * (eta_lo + eta_hi)])
    return eta_lo + (eta_hi - eta_lo) * (np.arange(n) + 0.5) / n


def truncation_bounds(kind, eta):
    """Support of Delta for a jet at detector eta: DELTA_RANGE, and |eta + Delta| <= JET_ETA_MAX for eta."""
    lo, hi = np.full(np.shape(eta), DELTA_RANGE[0]), np.full(np.shape(eta), DELTA_RANGE[1])
    if kind == "eta":
        eta = np.asarray(eta, float)
        lo = np.maximum(lo, -JET_ETA_MAX - eta)
        hi = np.minimum(hi, JET_ETA_MAX - eta)
    return lo, hi


def _truncation_fraction(d_edges, kind, eta_points, n_sub=sgm.N_SUB):
    """Per Delta bin: mean over ref-eta sub-points and Delta sub-points of the acceptance indicator."""
    u = (np.arange(n_sub) + 0.5) / n_sub
    x = d_edges[:-1, None] + np.diff(d_edges)[:, None] * u[None, :]           # (bins, sub)
    lo, hi = truncation_bounds(kind, np.asarray(eta_points, float))
    inside = (x[None] >= lo[:, None, None]) & (x[None] <= hi[:, None, None])  # (eta, bins, sub)
    return inside.mean(axis=(0, 2))


# ----------------------------------------------------------------------------- per-cell core
def fit_cell_core(d_edges, y, e, acceptance):
    """Gaussian core within +-2 RMS, bin-averaged, times the per-bin truncation acceptance.

    Same estimator as smeared_gen_model.fit_gaussian_core when ``acceptance`` is 1 everywhere.
    The fitted mu and sigma are those of the parent (untruncated) Gaussian.
    """
    centres = 0.5 * (d_edges[1:] + d_edges[:-1])
    total = y.sum()
    if total <= 0:
        return None
    mean = np.sum(centres * y) / total
    rms = math.sqrt(max(np.sum(y * (centres - mean) ** 2) / total, 1e-12))
    sel = (centres > mean - 2 * rms) & (centres < mean + 2 * rms) & (e > 0) & (acceptance > 0)
    if sel.sum() < 4:
        return None

    def residual(p):
        model = p[0] * acceptance * sgm.bin_average(lambda x: np.exp(-0.5 * ((x - p[1]) / p[2]) ** 2), d_edges)
        return (model[sel] - y[sel]) / e[sel]

    result, errors, chi2 = sgm._lsq(residual, [y.max(), mean, rms], [0, mean - rms, 0.2 * rms],
                                    [np.inf, mean + rms, 3 * rms])
    return sgm.FitResult(result.x, errors, chi2, int(sel.sum() - 3), bool(result.success))


def cell_table(residual, jes, kind, eta_edges=ANGULAR_ETA_EDGES, pt_cells=PT_CELLS):
    """Per (eta row, pT cell): parent core mu, sigma (with errors), mean pT, pT components, y, e."""
    d_edges = residual[0][0]
    n_eta, n_pt = len(eta_edges) - 1, len(pt_cells)
    out = {k: np.full((n_eta, n_pt), np.nan) for k in ("mu", "mu_err", "sigma", "sigma_err", "entries", "mean_pt")}
    out.update(y={}, e={}, components={}, acceptance={})
    for i in range(n_eta):
        lo, hi = eta_edges[i], eta_edges[i + 1]
        acceptance = _truncation_fraction(d_edges, kind, _eta_sub_points(lo, hi))
        out["acceptance"][i] = acceptance
        for j, (plo, phi) in enumerate(pt_cells):
            y, e = _row_cell_delta(residual, lo, hi, plo, phi)
            pts, wts = _pt_components(jes, lo, hi, plo, phi)
            out["y"][i, j], out["e"][i, j], out["components"][i, j] = y, e, (pts, wts)
            out["entries"][i, j] = _n_eff(y, e)
            if len(pts):
                out["mean_pt"][i, j] = float(np.sum(pts * wts))
            if out["entries"][i, j] < MIN_CELL_ENTRIES:
                continue
            fit = fit_cell_core(d_edges, y, e, acceptance)
            if fit is None or not fit.ok:
                continue
            out["mu"][i, j], out["sigma"][i, j] = fit.values[1], fit.values[2]
            out["mu_err"][i, j], out["sigma_err"][i, j] = fit.errors[1], fit.errors[2]
    out.update(d_edges=d_edges, eta_edges=np.asarray(eta_edges, float), pt_cells=tuple(pt_cells), kind=kind)
    return out


def _n_eff(y, e):
    s, s2 = float(np.sum(y)), float(np.sum(e * e))
    return s * s / s2 if s2 > 0 else 0.


# ----------------------------------------------------------------------------- smooth core
def fit_width_nsc(pt, sigma, errors):
    """NSC fit of the angular core width with N >= 0.

    The JER fit (smeared_gen_model.fit_jer_nsc) allows N < 0, which can make sigma^2 negative at
    low pT; the producer then clamps sigma to ~1e-6 (no smearing). An angular width has no reason
    for a negative noise term, so N is bounded at 0 here.
    """
    sel = np.isfinite(sigma) & np.isfinite(errors) & (errors > 0)
    if sel.sum() < 4:
        return None
    pt, sigma, errors = pt[sel], sigma[sel], errors[sel]

    def residual(p):
        return (sgm.jer_nsc(pt, *p) - sigma) / errors

    result, errs, chi2 = sgm._lsq(residual, [0.3, 0.1, 0.003], [0., 0., 0.], [10., 5., 0.5], x_scale=[0.1, 0.01, 0.001])
    return sgm.FitResult(result.x, errs, chi2, int(sel.sum() - 3), bool(result.success))


def mean_function(pt, d):
    x = np.log(pt)
    return d[..., 0] + d[..., 1] * x + d[..., 2] * x * x + d[..., 3] / pt


@dataclass
class AngularCore:
    eta_edges: np.ndarray
    mean: np.ndarray          # (n_eta, 4): d0, d1, d2, d3
    width: np.ndarray         # (n_eta, 3): N, S, C
    pt_max: np.ndarray        # (n_eta,)
    pt_clamp: tuple = PT_CLAMP

    def _row(self, eta):
        eta = np.clip(np.asarray(eta, float), self.eta_edges[0], self.eta_edges[-1] - 1e-9)
        return np.clip(np.searchsorted(self.eta_edges, eta, side="right") - 1, 0, len(self.eta_edges) - 2)

    def capped_pt(self, pt, eta):
        return np.minimum(np.clip(np.asarray(pt, float), *self.pt_clamp), self.pt_max[self._row(eta)])

    def mu(self, pt, eta):
        return mean_function(self.capped_pt(pt, eta), self.mean[self._row(eta)])

    def sigma(self, pt, eta):
        p = self.width[self._row(eta)]
        return sgm.jer_nsc(self.capped_pt(pt, eta), p[..., 0], p[..., 1], p[..., 2])


def fit_core(table):
    eta_edges = table["eta_edges"]
    n_eta = len(eta_edges) - 1
    mean, width = np.full((n_eta, 4), np.nan), np.full((n_eta, 3), np.nan)
    pt_max = np.full(n_eta, PT_CLAMP[1])
    quality = {"mean_chi2": np.full(n_eta, np.nan), "mean_ndf": np.zeros(n_eta, int),
               "width_chi2": np.full(n_eta, np.nan), "width_ndf": np.zeros(n_eta, int),
               "filled_from": np.arange(n_eta)}
    fitted = np.zeros(n_eta, bool)
    for i in range(n_eta):
        pt, mu, mu_err = table["mean_pt"][i], table["mu"][i], table["mu_err"][i]
        sel = np.isfinite(mu) & np.isfinite(mu_err) & (mu_err > 0) & np.isfinite(pt)
        sig_ok = sel & np.isfinite(table["sigma"][i]) & (table["sigma_err"][i] > 0)
        if sel.sum() < 6 or sig_ok.sum() < 4:
            continue
        p = np.clip(pt[sel], *PT_CLAMP)
        x = np.log(p)
        design = np.column_stack([np.ones_like(x), x, x * x, 1. / p]) / mu_err[sel, None]
        coefficients, *_ = np.linalg.lstsq(design, mu[sel] / mu_err[sel], rcond=None)
        mean[i] = coefficients
        quality["mean_chi2"][i] = float(np.sum(((design @ coefficients) - mu[sel] / mu_err[sel]) ** 2))
        quality["mean_ndf"][i] = int(sel.sum() - 4)
        sigma = np.where(sig_ok, table["sigma"][i], np.nan)
        fit = fit_width_nsc(np.clip(pt, *PT_CLAMP), sigma, np.where(sig_ok, table["sigma_err"][i], np.nan))
        if fit is None:
            continue
        width[i] = fit.values
        quality["width_chi2"][i], quality["width_ndf"][i] = fit.chi2, fit.ndf
        pt_max[i] = float(min(pt[sel & sig_ok].max(), PT_CLAMP[1]))
        fitted[i] = True
    good = np.where(fitted)[0]
    if good.size == 0:
        raise RuntimeError(f"No eta row has enough cells for the {table['kind']} core fit")
    centres = 0.5 * (eta_edges[1:] + eta_edges[:-1])
    for i in np.where(~fitted)[0]:
        source = good[np.argmin(np.abs(centres[good] - centres[i]))]
        mean[i], width[i], pt_max[i], quality["filled_from"][i] = mean[source], width[source], pt_max[source], source
    return AngularCore(eta_edges, mean, width, pt_max), quality


# ----------------------------------------------------------------------------- tails
def _components(table, core, region, j):
    """Mixture components of a (region, pT cell): pT points x ref-eta sub-points, with MC weights."""
    eta_edges = table["eta_edges"]
    centres = 0.5 * (eta_edges[1:] + eta_edges[:-1])
    rows = np.where((centres > region[0]) & (centres < region[1]))[0]
    y = e2 = None
    pts, etas, weights = [], [], []
    for i in rows:
        yi, ei = table["y"][i, j], table["e"][i, j]
        if yi.sum() <= 0:
            continue
        y = yi.copy() if y is None else y + yi
        e2 = ei ** 2 if e2 is None else e2 + ei ** 2
        p, w = table["components"][i, j]
        sub = _eta_sub_points(eta_edges[i], eta_edges[i + 1])
        for s in sub:
            pts.append(p); etas.append(np.full(len(p), s)); weights.append(w * yi.sum() / len(sub))
    if y is None:
        return None
    pts, etas, weights = map(np.concatenate, (pts, etas, weights))
    return dict(y=y, e=np.sqrt(e2), pt=pts, eta=etas, weight=weights / weights.sum(),
                mu=core.mu(pts, etas), sigma=core.sigma(pts, etas))


def mixture(d_edges, kind, comp, a_l, n_l, a_r, n_r):
    """Bin-averaged mixture of the truncated components (fractions of the jets per bin)."""
    u = (np.arange(sgm.N_SUB) + 0.5) / sgm.N_SUB
    x = d_edges[:-1, None] + np.diff(d_edges)[:, None] * u[None, :]
    mu, sigma, eta = comp["mu"], comp["sigma"], comp["eta"]
    t = (x[None] - mu[:, None, None]) / sigma[:, None, None]
    a_l, n_l, a_r, n_r = (np.broadcast_to(np.asarray(v, float), mu.shape)[:, None, None] for v in (a_l, n_l, a_r, n_r))
    dens = np.exp(-0.5 * t * t)
    left, right = t < -a_l, t > a_r
    log_l = n_l * np.log(n_l / a_l) - 0.5 * a_l * a_l
    log_r = n_r * np.log(n_r / a_r) - 0.5 * a_r * a_r
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        dens = np.where(left, np.exp(log_l - n_l * np.log(np.where(left, n_l / a_l - a_l - t, 1.))), dens)
        dens = np.where(right, np.exp(log_r - n_r * np.log(np.where(right, n_r / a_r - a_r + t, 1.))), dens)
    lo, hi = truncation_bounds(kind, eta)
    dens = dens * ((x[None] >= lo[:, None, None]) & (x[None] <= hi[:, None, None]))
    per_bin = dens.mean(axis=2) * np.diff(d_edges)[None, :]
    norm = per_bin.sum(axis=1, keepdims=True)
    per_bin = np.where(norm > 0, per_bin / np.where(norm > 0, norm, 1.), 0.)
    return np.sum(comp["weight"][:, None] * per_bin, axis=0)


@dataclass
class AngularTails:
    regions: tuple
    n_left: np.ndarray
    n_right: np.ndarray
    alpha_left: np.ndarray    # (n_regions, 3)
    alpha_right: np.ndarray
    lnpt_range: tuple

    def _row(self, eta):
        edges = np.array([r[0] for r in self.regions] + [self.regions[-1][1]])
        eta = np.clip(np.asarray(eta, float), edges[0], edges[-1] - 1e-9)
        return np.clip(np.searchsorted(edges, eta, side="right") - 1, 0, len(self.regions) - 1)

    def parameters(self, pt, eta):
        row = self._row(eta)
        x = np.clip(np.log(np.asarray(pt, float)), *self.lnpt_range)
        a_l, a_r = self.alpha_left[row], self.alpha_right[row]
        alpha_l = np.clip(a_l[..., 0] + a_l[..., 1] * x + a_l[..., 2] * x * x, *sgm.ALPHA_BOUNDS)
        alpha_r = np.clip(a_r[..., 0] + a_r[..., 1] * x + a_r[..., 2] * x * x, *sgm.ALPHA_BOUNDS)
        return alpha_l, self.n_left[row], alpha_r, self.n_right[row]


def _fit_region(table, core, region, rel_floor=sgm.TAIL_FIT_REL_FLOOR, min_fraction=ANGULAR_TAIL_MIN_FRACTION):
    d_edges, kind = table["d_edges"], table["kind"]
    cells = []
    for j in range(len(table["pt_cells"])):
        comp = _components(table, core, region, j)
        if comp is not None and _n_eff(comp["y"], comp["e"]) >= MIN_CELL_TAIL_ENTRIES:
            comp["cell"] = j
            comp["mean_pt"] = float(np.sum(comp["weight"] * comp["pt"]))
            cells.append(comp)
    n_cells = len(cells)
    if n_cells < 3:
        raise RuntimeError(f"{kind} tails: region {region} has only {n_cells} populated pT cells")

    def residual(p, alpha_left=None, alpha_right=None):
        n_l, n_r = np.exp(p[0]), np.exp(p[1])
        out = []
        for k, c in enumerate(cells):
            a_l = alpha_left[k] if alpha_left is not None else p[2 + k]
            a_r = alpha_right[k] if alpha_right is not None else p[2 + n_cells + k]
            model = mixture(d_edges, kind, c, a_l, n_l, a_r, n_r)
            sel = (c["e"] > 0) & (c["y"] > min_fraction * c["y"].sum())
            out.append(sgm._profiled_chi2_terms(model, c["y"], np.hypot(c["e"], rel_floor * c["y"]), sel))
        return np.concatenate(out)

    lower = np.r_[np.log(sgm.N_BOUNDS[0]), np.log(sgm.N_BOUNDS[0]), [sgm.ALPHA_BOUNDS[0]] * 2 * n_cells]
    upper = np.r_[np.log(sgm.N_BOUNDS[1]), np.log(sgm.N_BOUNDS[1]), [sgm.ALPHA_BOUNDS[1]] * 2 * n_cells]
    start = np.r_[np.log(3.), np.log(3.), [1.8] * (2 * n_cells)]
    result, errors, chi2 = sgm._lsq(residual, start, lower, upper)
    return dict(cells=cells, residual=residual, x=result.x, errors=errors, chi2=chi2, success=bool(result.success),
                alpha_left=result.x[2:2 + n_cells], alpha_right=result.x[2 + n_cells:],
                alpha_left_err=errors[2:2 + n_cells], alpha_right_err=errors[2 + n_cells:])


def fit_tails(table, core, regions=ANGULAR_TAIL_REGIONS):
    """Free alphas per pT cell with shared exponents, then alphas quadratic in ln pT, exponents refitted."""
    from scipy.optimize import least_squares
    n_l, n_r, a_l, a_r, diagnostics = [], [], [], [], []
    cell_pt = [math.sqrt(lo * min(hi, PT_CLAMP[1])) for lo, hi in table["pt_cells"]]
    lnpt_range = (math.log(PT_CLAMP[0]), math.log(cell_pt[-1]))
    for region in regions:
        free = _fit_region(table, core, region)
        pts = np.array([c["mean_pt"] for c in free["cells"]])
        c_l, chi_l, ndf_l = sgm.fit_quadratic_lnpt(pts, free["alpha_left"], free["alpha_left_err"])
        c_r, chi_r, ndf_r = sgm.fit_quadratic_lnpt(pts, free["alpha_right"], free["alpha_right_err"])
        x = np.clip(np.log(pts), *lnpt_range)
        smooth_l = np.clip(np.polyval(c_l, x), *sgm.ALPHA_BOUNDS)
        smooth_r = np.clip(np.polyval(c_r, x), *sgm.ALPHA_BOUNDS)
        refit = least_squares(lambda p: free["residual"](p, smooth_l, smooth_r), free["x"][:2],
                              bounds=([np.log(sgm.N_BOUNDS[0])] * 2, [np.log(sgm.N_BOUNDS[1])] * 2))
        n_l.append(float(np.exp(refit.x[0]))); n_r.append(float(np.exp(refit.x[1])))
        a_l.append(c_l[::-1]); a_r.append(c_r[::-1])
        diagnostics.append(dict(region=region, free_chi2=free["chi2"], final_chi2=float(np.sum(refit.fun ** 2)),
                                points=len(refit.fun), alpha_left_free=free["alpha_left"],
                                alpha_right_free=free["alpha_right"], cell_pt=pts, success=free["success"]))
    return AngularTails(tuple(regions), np.array(n_l), np.array(n_r), np.array(a_l), np.array(a_r), lnpt_range), diagnostics


# ----------------------------------------------------------------------------- model
@dataclass
class AngularModel:
    kind: str
    core: AngularCore
    tails: AngularTails

    def parameters(self, pt, eta):
        a_l, n_l, a_r, n_r = self.tails.parameters(pt, eta)
        return self.core.mu(pt, eta), self.core.sigma(pt, eta), a_l, n_l, a_r, n_r

    def sample(self, u, pt, eta):
        """Inverse-CDF draw of Delta for uniform u (vectorised); NaN when the support is empty."""
        mu, sigma, a_l, n_l, a_r, n_r = self.parameters(pt, eta)
        lo, hi = truncation_bounds(self.kind, eta)
        out = np.full(np.broadcast(u, pt, eta).shape, np.nan)
        ok = np.broadcast_to(lo < hi, out.shape)
        args = [np.broadcast_to(np.asarray(v, float), out.shape)[ok] for v in (u, mu, sigma, a_l, n_l, a_r, n_r, lo, hi)]
        out[ok] = [sgm.cb_inverse_cdf(*a[:7], r_min=a[7], r_max=a[8]) for a in zip(*args)] if args[0].size else []
        return out


def closure(table, model):
    """Model vs MC per (row group, pT cell): the same estimators applied to both histograms.

    Rows are grouped in 0.4-wide cells of |eta| < 2.6 plus the 0.1 rows within 0.2 of the cut-4
    detector edges (+-1.435, +-2.365) and the 0.1 rows in 2.6 < |eta| < 3.0.
    """
    d_edges, kind, eta_edges = table["d_edges"], table["kind"], table["eta_edges"]
    groups = [(round(lo, 1), round(lo + 0.4, 1)) for lo in np.arange(-2.6, 2.2001, 0.4)]
    for edge in (-2.365, -1.435, 1.435, 2.365):
        for lo in np.arange(round(edge - 0.2, 1), round(edge + 0.2, 1) - 1e-9, 0.1):
            groups.append((round(lo, 1), round(lo + 0.1, 1)))
    for lo in (-3.0, -2.9, -2.8, -2.7, 2.6, 2.7, 2.8, 2.9):
        groups.append((lo, round(lo + 0.1, 1)))
    centres = 0.5 * (d_edges[1:] + d_edges[:-1])
    rows = []
    for region in dict.fromkeys(groups):
        for j, cell in enumerate(table["pt_cells"]):
            comp = _components(table, model.core, region, j)
            if comp is None or _n_eff(comp["y"], comp["e"]) < MIN_CELL_ENTRIES:
                continue
            a_l, n_l, a_r, n_r = model.tails.parameters(comp["pt"], comp["eta"])
            m = mixture(d_edges, kind, comp, a_l, n_l, a_r, n_r) * comp["y"].sum()
            mc_fit = sgm.fit_gaussian_core(d_edges, comp["y"], comp["e"])
            model_fit = sgm.fit_gaussian_core(d_edges, m, comp["e"])
            if mc_fit is None or model_fit is None:
                continue
            row = dict(eta=region, pt=cell, n_eff=_n_eff(comp["y"], comp["e"]),
                       mu_mc=mc_fit.values[1], mu_model=model_fit.values[1], mu_mc_err=mc_fit.errors[1],
                       sigma_mc=abs(mc_fit.values[2]), sigma_model=abs(model_fit.values[2]), sigma_mc_err=mc_fit.errors[2])
            s = row["sigma_mc"]
            for name, (a, b) in {"f35": (3, 5), "f510": (5, 10), "f10": (10, 1e9)}.items():
                band = (np.abs(centres - row["mu_mc"]) >= a * s) & (np.abs(centres - row["mu_mc"]) < b * s)
                row[name + "_mc"] = float(comp["y"][band].sum() / comp["y"].sum())
                row[name + "_model"] = float(m[band].sum() / m.sum())
            rows.append(row)
    return rows


def _model_cell_estimate(table, model, i, j):
    """The per-cell core estimator (fit_cell_core) applied to the model prediction of cell (i, j)."""
    eta_edges = table["eta_edges"]
    comp = _components(table, model.core, (eta_edges[i], eta_edges[i + 1]), j)
    if comp is None:
        return None
    a_l, n_l, a_r, n_r = model.tails.parameters(comp["pt"], comp["eta"])
    m = mixture(table["d_edges"], table["kind"], comp, a_l, n_l, a_r, n_r) * comp["y"].sum()
    fit = fit_cell_core(table["d_edges"], m, comp["e"], table["acceptance"][i])
    return None if fit is None else (fit.values[1], abs(fit.values[2]))


def derive(handle, kind, n_calibration=N_CALIBRATION):
    """Fit the angular model for ``kind`` from an open producer output.

    The per-cell core estimator (Gaussian in +-2 RMS) is biased by the tails, so the parent mu and
    sigma that the smooth fits use are calibrated by a fixed-point iteration: after fitting core
    and tails, the same estimator is applied to the model prediction of every cell, and the parent
    values are corrected by the MC-minus-model difference (mu) and the MC/model ratio (sigma).
    """
    return derive_arrays(load_arrays(handle, kind), sgm.th_arrays(handle.Get(JES_KEY)), kind, n_calibration)


def derive_arrays(residual, jes, kind, n_calibration=N_CALIBRATION):
    """derive() on th_arrays-style inputs (residual TH3 and JES TH3)."""
    table = cell_table(residual, jes, kind)
    target_mu, target_sigma = table["mu"].copy(), table["sigma"].copy()
    history = []
    for iteration in range(n_calibration + 1):
        core, core_quality = fit_core(table)
        tails, tail_diagnostics = fit_tails(table, core)
        model = AngularModel(kind, core, tails)
        if iteration == n_calibration:
            break
        shifts, ratios = [], []
        calibrate = np.isfinite(target_mu) & np.isfinite(target_sigma) & (table["entries"] >= MIN_CELL_TAIL_ENTRIES)
        for i, j in zip(*np.where(calibrate)):
            estimate = _model_cell_estimate(table, model, i, j)
            if estimate is None or not (estimate[1] > 0):
                continue
            # Bounded steps: sparse or binning-limited cells must not drive the smooth fits.
            shift = float(np.clip(target_mu[i, j] - estimate[0], -0.5 * target_sigma[i, j], 0.5 * target_sigma[i, j]))
            ratio = float(np.clip(target_sigma[i, j] / estimate[1], *CALIBRATION_RATIO_BOUNDS))
            table["mu"][i, j] += shift
            table["sigma"][i, j] *= ratio
            shifts.append(shift); ratios.append(ratio)
        history.append(dict(iteration=iteration, max_abs_shift=float(np.max(np.abs(shifts))),
                            median_ratio=float(np.median(ratios)), max_ratio_dev=float(np.max(np.abs(np.array(ratios) - 1)))))
    return dict(model=model, table=table, core_quality=core_quality, tail_diagnostics=tail_diagnostics,
                calibration=history, target_mu=target_mu, target_sigma=target_sigma)


# ----------------------------------------------------------------------------- I/O
def histograms(model: AngularModel):
    """TH1D objects that encode ``model`` (names prefixed hEta or hPhi)."""
    p, core, tails = PREFIX[model.kind], model.core, model.tails
    region_edges = [r[0] for r in tails.regions] + [tails.regions[-1][1]]
    out = [sgm._th1(f"{p}MuD{k}", f"{model.kind} mean d{k};detector #eta", core.eta_edges, core.mean[:, k]) for k in range(4)]
    out += [sgm._th1(f"{p}Sig{n}", f"{model.kind} width {n};detector #eta", core.eta_edges, core.width[:, k])
            for k, n in enumerate("NSC")]
    out.append(sgm._th1(f"{p}PtMax", f"{model.kind} per-eta pT cap, GeV;detector #eta", core.eta_edges, core.pt_max))
    out.append(sgm._th1(f"{p}PtClamp", "pT clamp (bin 1 low, bin 2 high), GeV", [0., 1., 2.], core.pt_clamp))
    out.append(sgm._th1(f"{p}TailNL", "tail n_{L};detector #eta", region_edges, tails.n_left))
    out.append(sgm._th1(f"{p}TailNR", "tail n_{R};detector #eta", region_edges, tails.n_right))
    for k in range(3):
        out.append(sgm._th1(f"{p}TailAL{k}", f"#alpha_{{L}} coefficient {k};detector #eta", region_edges, tails.alpha_left[:, k]))
        out.append(sgm._th1(f"{p}TailAR{k}", f"#alpha_{{R}} coefficient {k};detector #eta", region_edges, tails.alpha_right[:, k]))
    out.append(sgm._th1(f"{p}TailLnPtRange", "ln pT clamp range of the tail starts", [0., 1., 2.], tails.lnpt_range))
    out.append(sgm._th1(f"{p}DeltaRange", "Delta support (bin 1 low, bin 2 high)", [0., 1., 2.], DELTA_RANGE))
    out.append(sgm._th1(f"{p}JetEtaMax", "|eta + Delta| <= this (eta only; 0 = no truncation)", [0., 1.],
                        [JET_ETA_MAX if model.kind == "eta" else 0.]))
    return out


def read(handle, kind):
    """AngularModel from an open model file, or None if the file has no angular keys (v2)."""
    p = PREFIX[kind]
    if not handle.Get(f"{p}MuD0"):
        return None

    def values(name):
        h = handle.Get(name)
        if not h:
            raise KeyError(f"missing {name}")
        axis = h.GetXaxis()
        return sgm._axis_edges(axis), np.array([h.GetBinContent(i) for i in range(1, axis.GetNbins() + 1)])

    edges, d0 = values(f"{p}MuD0")
    mean = np.column_stack([d0] + [values(f"{p}MuD{k}")[1] for k in (1, 2, 3)])
    width = np.column_stack([values(f"{p}Sig{n}")[1] for n in "NSC"])
    core = AngularCore(edges, mean, width, values(f"{p}PtMax")[1], tuple(values(f"{p}PtClamp")[1]))
    region_edges, n_l = values(f"{p}TailNL")
    tails = AngularTails(tuple(zip(region_edges[:-1], region_edges[1:])), n_l, values(f"{p}TailNR")[1],
                         np.column_stack([values(f"{p}TailAL{k}")[1] for k in range(3)]),
                         np.column_stack([values(f"{p}TailAR{k}")[1] for k in range(3)]),
                         tuple(values(f"{p}TailLnPtRange")[1]))
    return AngularModel(kind, core, tails)
