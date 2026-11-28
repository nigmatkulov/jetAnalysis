"""Factorised JES and JER parametrisation for the producer's gen and reco smearing.

For one MC sample (generator and beam direction, or pp CP5) the full-simulation response
R = pT(reco)/pT(ref) is taken from ``hRecoInclusiveJetJESPtEta`` (R, ref pT, ref eta in the
lab frame, unflipped; matched jets after jet ID; filled in processForestSimple.C processRecoJets). In every
(pT slice, eta bin) cell the Gaussian core is fitted within +-2 RMS of the histogram mean
(``smeared_gen_model.fit_gaussian_core``). The fitted mean is the JES and the fitted width
is the JER, the same estimator for both the base and the eta factor.

The model is

    JER(pT, eta) = base_JER(pT) * f_JER(eta; pT)      base_JER: N-S-C form in |eta| < 0.8
    JES(pT, eta) = base_JES(pT) * f_JES(eta; pT)      base_JES: quadratic in ln pT, |eta| < 0.8

f(eta; slice) is fitted per producer pT slice to the eta curve normalised to a mean of 1 over
the eta bins inside -0.8 < eta < 0.8, with

    f(eta) = gaus(0) + gaus(3) + pol2(6) + [9]*(exp((eta-2.6)/[10]) + exp((-eta-2.6)/[10]))

The two Gaussians describe the barrel-endcap transition near |eta| = 1.4; the symmetric
exponential term describes the change above |eta| = 2.5. Between slices f is interpolated
linearly in ln pT, using each slice's mean pT in |eta| < 0.8; outside the first and last slice
mean the nearest slice is used. pT is clamped to ``PT_CLAMP`` and |eta| to ``ETA_CLAMP``.
The per-eta pT cap (no extrapolation) applies to the eta factor only; the central base is
measured up to 800 GeV (user decision 2026-11-28).

Known limitation (accepted, 2026-11-28): the N-S-C base cannot follow the steep 30-40 GeV point
(embedding Pb-going pass 1: measured core width 0.141 vs base 0.133, -6%; +2% at 40-50 GeV), so
the 30-50 GeV slice is about 4% too narrow. This is the pT-hat > 15 GeV turn-on region.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from hist_analysis.python import smeared_gen_model as sgm

PT_SLICES = sgm.JER_PT_SLICES          # the producer's twelve slices, 540-1010 is the template end
ETA_EDGES = np.round(np.arange(-3.0, 3.0001, 0.1), 6)
CENTRAL = 0.8
PT_CLAMP = (30.5, 800.)               # user decision: no fit or evaluation beyond 800 GeV
ETA_CLAMP = 3.0                       # user decision: apply the factor everywhere up to |eta| = 3
BASE_ETA = (-0.8, 0.8)
EDGE_ETA = 2.6
# Slices starting at or above EDGE_PT_MAX (GeV) are fitted without the edge term (B = 0).
# Default: never. Tested 2026-11-28 with 350 GeV: high-pT Pb-going slices are populated down to
# eta ~ -2.8, where the JER rises again (fit without the term misses by ~20%), and JES jumped by
# 0.7% at eta = -2.7 between 280-350 and 350-450. The unconstrained part of the term (eta > 2.3 at
# high pT) is never evaluated: curves are clamped to their populated range and pT is capped.
EDGE_PT_MAX = float("inf")
MIN_ENTRIES = sgm.MIN_TEMPLATE_ENTRIES
VERSION = "jesJerEta v1"

# JER: the barrel-endcap peaks near |eta| = 1.4 are real and large (20-30%): two Gaussians.
# JES: the eta structure is at the per-mille level and must have no spikes or dips (user
# requirement): a 4th-order polynomial plus a broad edge term only (w >= 0.2).
ETA_FORMULAS = {
    "jer": "gaus(0)+gaus(3)+pol2(6)+[9]*(exp((x-2.6)/[10])+exp((-x-2.6)/[10]))",
    "jes": "pol4(0)+[5]*(exp((x-2.6)/[6])+exp((-x-2.6)/[6]))",
}
N_ETA_PARAMETERS = {"jer": 11, "jes": 7}
JER_BASE_FORMULA = "sqrt([0]*abs([0])/(x*x)+[1]*[1]/x+[2]*[2])"
JES_BASE_FORMULA = "[0]+[1]*log(x)+[2]*log(x)*log(x)"

DESCRIPTION = (
    "JER(pT,eta) = fJERBase(pTc) * fJER(eta_c; pTc), JES likewise with fJESBase and fJES. "
    "pTc = pT clamped to hPtClamp, eta_c = eta clamped to +-hEtaClamp (lab frame, unflipped). "
    "f(eta; pT): the curves fJERVsEta_<i>/fJESVsEta_<i> of the slices i whose mean pT "
    "(vSlicePtMean) bracket pTc, interpolated linearly in ln pT; nearest slice outside. "
    "No extrapolation: at fixed eta, pTc is further capped at vPtMax (mean pT of the last slice "
    "populated at that eta, linear in eta between the grid points vPtMaxEta); each slice curve is "
    "evaluated with eta clamped to its populated range [vSliceEtaLow, vSliceEtaHigh]. "
    "fJESVsEta_<i> are a single fit over all slices (coefficients quadratic in ln pT) evaluated "
    "at vSlicePtMean; fJERVsEta_<i> are per-slice fits. "
    "Estimator: Gaussian core within +-2 RMS of the histogram mean of R = pTreco/pTref."
)


def eta_function(eta, p, quantity="jer"):
    """Numpy twin of ETA_FORMULAS[quantity] (ROOT gaus = A*exp(-0.5*((x-m)/s)^2))."""
    x = np.asarray(eta, float)
    if quantity == "jer":
        return (p[0] * np.exp(-0.5 * ((x - p[1]) / p[2]) ** 2) + p[3] * np.exp(-0.5 * ((x - p[4]) / p[5]) ** 2)
                + p[6] + p[7] * x + p[8] * x * x
                + p[9] * (np.exp((x - EDGE_ETA) / p[10]) + np.exp((-x - EDGE_ETA) / p[10])))
    return (p[0] + p[1] * x + p[2] * x ** 2 + p[3] * x ** 3 + p[4] * x ** 4
            + p[5] * (np.exp((x - EDGE_ETA) / p[6]) + np.exp((-x - EDGE_ETA) / p[6])))


def jes_base(pt, p):
    x = np.log(np.asarray(pt, float))
    return p[0] + p[1] * x + p[2] * x * x


def jer_base(pt, p):
    return sgm.jer_nsc(pt, *p)


@dataclass
class EtaFit:
    values: np.ndarray
    errors: np.ndarray
    chi2: float
    ndf: int
    ok: bool


def _eta_fit(centres, y, e, quantity, edge=True):
    """Least-squares fit of ETA_FORMULAS[quantity] to one normalised eta curve.

    ``edge=False`` fixes the edge amplitude B to 0 (its width w keeps the start value).
    """
    sel = np.isfinite(y) & np.isfinite(e) & (e > 0)
    if quantity == "jer":
        p0 = [0.28, -1.4, 0.25, 0.30, 1.4, 0.28, 1.0, -0.01, 0.0, 0.05, 0.15]
        lower = [0., -2.2, 0.05, 0., 0.6, 0.05, 0.5, -0.5, -0.5, 0., 0.08]
        upper = [2., -0.6, 1.0, 2., 2.2, 1.0, 1.5, 0.5, 0.5, 2., 0.5]
    else:
        p0 = [1.0, 0.0, 0.0, 0.0, 0.0, -0.005, 0.3]
        lower = [0.8, -0.1, -0.1, -0.1, -0.1, -0.5, 0.2]
        upper = [1.2, 0.1, 0.1, 0.1, 0.1, 0.5, 0.5]
    npar = N_ETA_PARAMETERS[quantity]
    nfree = npar if edge else npar - 2
    if sel.sum() <= nfree:
        return None
    fixed = [] if edge else [0.0, p0[-1]]

    def full(p):
        return np.r_[p, fixed]

    def residual(p):
        return (eta_function(centres[sel], full(p), quantity) - y[sel]) / e[sel]

    result, errors, chi2 = sgm._lsq(residual, p0[:nfree], lower[:nfree], upper[:nfree])
    return EtaFit(full(result.x), np.r_[errors, [0.0] * (npar - nfree)], chi2, int(sel.sum() - nfree),
                  bool(result.success))


def _cells(template, eta_edges, pt_edges_cells):
    """Gaussian-core table on arbitrary (pT, eta) cells, using smeared_gen_model.core_table."""
    return sgm.core_table(template, pt_slices=pt_edges_cells, eta_edges=eta_edges)


@dataclass
class Parametrisation:
    sample: str
    jer_base: np.ndarray
    jes_base: np.ndarray
    jer_eta: np.ndarray            # (n_slices, 11)
    jes_eta: np.ndarray
    slice_pt_mean: np.ndarray      # (n_slices,)
    pt_slices: tuple = PT_SLICES
    pt_clamp: tuple = PT_CLAMP
    eta_clamp: float = ETA_CLAMP
    eta_low: np.ndarray = None     # (n_slices,) populated eta range of each slice's fit
    eta_high: np.ndarray = None
    quality: dict = field(default_factory=dict)

    pt_max_eta: np.ndarray = None  # eta grid (bin centres) of the pT cap
    pt_max: np.ndarray = None      # highest populated slice mean pT at each grid eta

    def capped_pt(self, pt, eta):
        """pT clamped to pt_clamp and, at fixed eta, to the highest populated slice mean."""
        cap = np.interp(eta, self.pt_max_eta, self.pt_max)
        return np.minimum(np.clip(np.asarray(pt, float), *self.pt_clamp), cap)

    def _factor(self, params, pt, eta, quantity="jer"):
        eta = np.clip(np.asarray(eta, float), -self.eta_clamp, self.eta_clamp)
        pt, eta = np.broadcast_arrays(np.asarray(pt, float), eta)
        x = np.log(self.capped_pt(pt, eta))
        xs = np.log(self.slice_pt_mean)
        hi = np.clip(np.searchsorted(xs, x, side="right"), 1, len(xs) - 1)
        lo = hi - 1
        w = np.clip((x - xs[lo]) / (xs[hi] - xs[lo]), 0., 1.)

        def value(e, j):
            # Safety: never evaluate a slice curve outside its populated eta range.
            return eta_function(min(max(e, self.eta_low[j]), self.eta_high[j]), params[j], quantity)

        f_lo = np.array([value(e, i) for e, i in zip(eta.ravel(), lo.ravel())]).reshape(eta.shape)
        f_hi = np.array([value(e, i) for e, i in zip(eta.ravel(), hi.ravel())]).reshape(eta.shape)
        return (1. - w) * f_lo + w * f_hi

    def jer(self, pt, eta):
        return jer_base(np.clip(pt, *self.pt_clamp), self.jer_base) * self._factor(self.jer_eta, pt, eta)

    def jes(self, pt, eta):
        return jes_base(np.clip(pt, *self.pt_clamp), self.jes_base) * self._factor(self.jes_eta, pt, eta, "jes")


def derive(template, sample: str, pt_slices=PT_SLICES, eta_edges=ETA_EDGES):
    """Fit the base and eta factors from a ``th_arrays`` template of hRecoInclusiveJetJESPtEta."""
    (r_edges, pt_axis, eta_axis), values, sumw2 = template
    eta_edges = np.asarray(eta_edges, float)
    centres = 0.5 * (eta_edges[1:] + eta_edges[:-1])
    central = (eta_edges[:-1] >= -CENTRAL - 1e-9) & (eta_edges[1:] <= CENTRAL + 1e-9)

    # Base: |eta| < 0.8, template pT bins from PT_CLAMP[0] up to PT_CLAMP[1].
    lo = float(pt_axis[np.searchsorted(pt_axis, 30. - 1e-9)])
    base_cells = tuple((a, b) for a, b in zip(pt_axis[:-1], pt_axis[1:]) if a >= lo - 1e-9 and b <= PT_CLAMP[1] + 1e-9)
    # The base is the MEAN of the fine-eta-bin cores inside |eta| < 0.8, the same quantity the eta
    # curves are normalised to, so base x f has no scale offset by construction (the core of the
    # merged |eta| < 0.8 region is up to 2% wider at 30-50 GeV because it mixes eta bins).
    central_edges = eta_edges[(eta_edges >= BASE_ETA[0] - 1e-9) & (eta_edges <= BASE_ETA[1] + 1e-9)]
    base = _cells(template, central_edges, base_cells)
    n_central = len(central_edges) - 1
    usable = (base["entries"] >= MIN_ENTRIES) & np.isfinite(base["mu"]) & np.isfinite(base["sigma"])
    complete = usable.all(axis=0)                     # every central eta bin fitted in this pT cell
    pt_b = np.nanmean(base["mean_pt"], axis=0)
    mu_b = np.nanmean(base["mu"], axis=0)
    sg_b = np.nanmean(base["sigma"], axis=0)
    mu_e = np.sqrt(np.nansum(base["mu_err"] ** 2, axis=0)) / n_central
    sg_e = np.sqrt(np.nansum(base["sigma_err"] ** 2, axis=0)) / n_central
    ok = complete & (mu_e > 0) & (sg_e > 0)
    coefficients, jes_chi2, jes_ndf = sgm.fit_quadratic_lnpt(np.clip(pt_b[ok], *PT_CLAMP), mu_b[ok], mu_e[ok])
    jes_fit = sgm.FitResult(np.asarray(coefficients[::-1]), np.full(3, np.nan), jes_chi2, jes_ndf, True)
    jer_fit = sgm.fit_jer_nsc(np.clip(pt_b[ok], *PT_CLAMP), sg_b[ok], sg_e[ok])

    # Eta curves per producer pT slice.
    table = _cells(template, eta_edges, pt_slices)
    n = len(pt_slices)
    jer_eta, jes_eta = np.full((n, N_ETA_PARAMETERS["jer"]), np.nan), np.full((n, N_ETA_PARAMETERS["jes"]), np.nan)
    quality = {"base": dict(pt=pt_b, mu=mu_b, mu_err=mu_e, sigma=sg_b, sigma_err=sg_e, ok=ok,
                            jes_chi2=jes_fit.chi2, jes_ndf=jes_fit.ndf, jer_chi2=jer_fit.chi2, jer_ndf=jer_fit.ndf,
                            jes_errors=jes_fit.errors, jer_errors=jer_fit.errors),
               "eta_centres": centres, "curves": {}}
    slice_pt_mean = np.zeros(n)
    eta_low, eta_high = np.zeros(n), np.zeros(n)
    populated_all = ((table["entries"] >= MIN_ENTRIES) & np.isfinite(table["sigma"]) & np.isfinite(table["mu"]))
    for j in range(n):
        populated = populated_all[:, j]
        eta_low[j] = max(eta_edges[:-1][populated].min(), -ETA_CLAMP)
        eta_high[j] = min(eta_edges[1:][populated].max(), ETA_CLAMP)
        weights = [table["pt_weights"][i, j] for i in np.where(central)[0]]
        pts, w = weights[0][0], sum(x[1] for x in weights)
        slice_pt_mean[j] = float(np.sum(pts * w) / np.sum(w))
        for quantity, store, key in (("jer", jer_eta, "sigma"), ("jes", jes_eta, "mu")):
            v, e = table[key][:, j].copy(), table[key + "_err"][:, j].copy()
            v[~populated] = np.nan
            norm = np.nanmean(v[central])
            fit = _eta_fit(centres, v / norm, e / norm, quantity, edge=pt_slices[j][0] < EDGE_PT_MAX)
            if fit is None or not fit.ok:
                raise RuntimeError(f"{sample}: {quantity} eta fit failed for slice {pt_slices[j]}")
            store[j] = fit.values
            quality["curves"][quantity, j] = dict(norm=norm, y=v / norm, e=e / norm, fit=fit,
                                                  raw=v, raw_err=e)
    if np.any(np.diff(slice_pt_mean) <= 0):
        raise RuntimeError(f"{sample}: slice mean pT is not increasing: {slice_pt_mean}")
    # pT cap per eta bin: mean pT of the last slice in the run of populated slices from 30 GeV.
    run = np.cumprod(populated_all, axis=1).sum(axis=1)          # number of leading populated slices
    pt_max = slice_pt_mean[np.clip(run - 1, 0, n - 1)]
    # JES: one fit over all slices with every coefficient quadratic in ln pT (no slice-to-slice jitter).
    quality["jes_per_slice"] = jes_eta.copy()
    edge_on = np.array([sl[0] < EDGE_PT_MAX for sl in pt_slices])
    jes_eta, quality["jes_smooth"] = _smooth_jes(quality["curves"], slice_pt_mean, centres, jes_eta, edge_on)
    par = Parametrisation(sample, jer_fit.values, jes_fit.values, jer_eta, jes_eta, slice_pt_mean,
                          tuple(tuple(map(float, s)) for s in pt_slices), eta_low=eta_low, eta_high=eta_high,
                          pt_max_eta=centres, pt_max=pt_max, quality=quality)
    quality["closure"] = closure(par, table, centres)
    grid_pt = np.geomspace(PT_CLAMP[0], PT_CLAMP[1], 60)
    for eta in np.linspace(-ETA_CLAMP, ETA_CLAMP, 61):
        jer, jes = par.jer(grid_pt, np.full(60, eta)), par.jes(grid_pt, np.full(60, eta))
        if not (np.all(np.isfinite(jer)) and np.all(jer > 0) and np.all(np.isfinite(jes)) and np.all(jes > 0)):
            raise RuntimeError(f"{sample}: non-positive or non-finite JES/JER at eta={eta:.2f}")
    return par


def _smooth_jes(curves, slice_pt_mean, centres, per_slice, edge_on=None):
    """Fit all normalised JES curves at once: pol4 and edge amplitude coefficients quadratic in
    x = ln(pT/100 GeV) at the slice mean pT, one common edge width w in [0.2, 0.5].

    Slices with ``edge_on`` False have the edge amplitude B set to 0 (in the fit and the output).
    Returns the per-slice parameters evaluated from the smooth fit and the fit summary.
    """
    xs = np.log(slice_pt_mean / 100.)
    n = len(xs)
    edge_on = np.ones(n, bool) if edge_on is None else np.asarray(edge_on, bool)
    data = []
    for j in range(n):
        c = curves["jes", j]
        sel = np.isfinite(c["y"]) & np.isfinite(c["e"]) & (c["e"] > 0)
        data.append((centres[sel], c["y"][sel], c["e"][sel]))
    design = np.vstack([np.ones(n), xs, xs * xs]).T
    start = []
    for k in range(6):
        start += list(np.linalg.lstsq(design, per_slice[:, k], rcond=None)[0])
    start.append(float(np.clip(np.median(per_slice[:, 6]), 0.2, 0.5)))

    def params_at(q, x, edge=True):
        p = np.array([q[3 * k] + q[3 * k + 1] * x + q[3 * k + 2] * x * x for k in range(6)] + [q[18]])
        if not edge:
            p[5] = 0.0
        return p

    def residual(q):
        return np.concatenate([(eta_function(eta, params_at(q, x, on), "jes") - y) / e
                               for (eta, y, e), x, on in zip(data, xs, edge_on)])

    lower = [-np.inf] * 18 + [0.2]
    upper = [np.inf] * 18 + [0.5]
    result, errors, chi2 = sgm._lsq(residual, start, lower, upper)
    ndf = int(sum(len(d[0]) for d in data) - 19)
    smooth = np.array([params_at(result.x, x, on) for x, on in zip(xs, edge_on)])
    return smooth, dict(coefficients=result.x, errors=errors, chi2=chi2, ndf=ndf, ok=bool(result.success))


def closure(par, table, centres):
    """Model / per-cell Gaussian core, for JER and JES.

    A slice mixes jets of different pT, so the model is averaged over the cell's own ref-pT
    distribution (template pT bins): mean = <mu>, width = sqrt(<sigma^2 + mu^2> - <mu>^2).
    """
    out = {"jer": np.full(table["sigma"].shape, np.nan), "jes": np.full(table["mu"].shape, np.nan)}
    for i, eta in enumerate(centres):
        for j in range(len(par.slice_pt_mean)):
            if table["entries"][i, j] < MIN_ENTRIES:
                continue
            pts, w = table["pt_weights"][i, j]
            if w.sum() <= 0:
                continue
            mu = par.jes(pts, np.full(len(pts), eta))
            sigma = par.jer(pts, np.full(len(pts), eta))
            mean = np.sum(w * mu) / w.sum()
            width = math.sqrt(max(np.sum(w * (sigma ** 2 + mu ** 2)) / w.sum() - mean ** 2, 0.))
            out["jes"][i, j] = mean / table["mu"][i, j]
            out["jer"][i, j] = width / table["sigma"][i, j]
    return out


# ------------------------------------------------------------------ Gaussian vs DSCB
def dscb_comparison(template, pt_slices=PT_SLICES, eta_regions=((-0.8, 0.8), (1.3, 1.9), (-2.6, -1.9), (1.9, 2.6)),
                    fit_range=(0.3, 1.7), n_bounds=(1.05, 50.)):
    """Gaussian-core width vs DSCB core width in (pT slice, eta region) cells.

    The DSCB fit (bin-averaged, R in ``fit_range``, n bounded) starts from the Gaussian core.
    Returns a list of dicts with both fits for plotting and the width ratio.
    """
    (r_edges, _, _), _, _ = template
    rows = []
    for region in eta_regions:
        table = _cells(template, np.array(region), pt_slices)
        for j, sl in enumerate(pt_slices):
            y, e = table["y"][0, j], table["e"][0, j]
            if table["entries"][0, j] < MIN_ENTRIES or not np.isfinite(table["sigma"][0, j]):
                continue
            mu, sigma = table["mu"][0, j], table["sigma"][0, j]
            gauss = sgm.fit_gaussian_core(r_edges, y, e)
            centres = 0.5 * (r_edges[1:] + r_edges[:-1])
            sel = (centres > fit_range[0]) & (centres < fit_range[1]) & (e > 0)

            def model(p):
                return p[0] * sgm.bin_average(lambda r: sgm.cb_density((r - p[1]) / p[2], p[3], p[4], p[5], p[6]), r_edges)

            def residual(p):
                return (model(p)[sel] - y[sel]) / e[sel]

            p0 = [gauss.values[0], mu, sigma, 1.5, 5., 1.5, 5.]
            lower = [0., mu - 0.1, 0.3 * sigma, 0.5, n_bounds[0], 0.5, n_bounds[0]]
            upper = [np.inf, mu + 0.1, 3. * sigma, 5., n_bounds[1], 5., n_bounds[1]]
            result, errors, chi2 = sgm._lsq(residual, p0, lower, upper)
            rows.append(dict(region=region, slice=sl, r_edges=r_edges, y=y, e=e, gauss=gauss,
                             dscb=sgm.FitResult(result.x, errors, chi2, int(sel.sum() - 7), bool(result.success)),
                             ratio=result.x[2] / gauss.values[2],
                             at_bound=bool(np.any(np.isclose(result.x[3:], np.array(lower[3:]))
                                                  | np.isclose(result.x[3:], np.array(upper[3:]))))))
    return rows


# ------------------------------------------------------------------ ROOT I/O
def write(path, par: Parametrisation, provenance: dict):
    """Write TF1s with parameters set, slice vectors, clamps and provenance."""
    from hist_analysis.python.notebook_setup import load_root
    ROOT = load_root(batch=True)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    f = ROOT.TFile(str(path), "RECREATE")
    try:
        objects = []
        for name, formula, params, rng in (("fJERBase", JER_BASE_FORMULA, par.jer_base, par.pt_clamp),
                                           ("fJESBase", JES_BASE_FORMULA, par.jes_base, par.pt_clamp)):
            tf = ROOT.TF1(name, formula, *rng)
            [tf.SetParameter(k, float(v)) for k, v in enumerate(params)]
            objects.append(tf)
        for j in range(len(par.pt_slices)):
            for quantity, params in (("JER", par.jer_eta[j]), ("JES", par.jes_eta[j])):
                tf = ROOT.TF1(f"f{quantity}VsEta_{j}", ETA_FORMULAS[quantity.lower()], -par.eta_clamp, par.eta_clamp)
                [tf.SetParameter(k, float(v)) for k, v in enumerate(params)]
                tf.SetTitle(f"{quantity} eta factor, pT slice {par.pt_slices[j][0]:g}-{par.pt_slices[j][1]:g} GeV")
                objects.append(tf)
        for name, values in (("vSlicePtMean", par.slice_pt_mean), ("vSlicePtLow", [s[0] for s in par.pt_slices]),
                             ("vSlicePtHigh", [s[1] for s in par.pt_slices]), ("vPtClamp", par.pt_clamp),
                             ("vEtaClamp", [par.eta_clamp]), ("vSliceEtaLow", par.eta_low),
                             ("vSliceEtaHigh", par.eta_high), ("vPtMaxEta", par.pt_max_eta),
                             ("vPtMax", par.pt_max)):
            vec = ROOT.TVectorD(len(values))
            for i, v in enumerate(values):
                vec[i] = float(v)
            f.WriteObject(vec, name)
        for obj in objects:
            obj.Write()
        ROOT.TNamed("version", VERSION).Write()
        ROOT.TNamed("description", DESCRIPTION).Write()
        ROOT.TNamed("sample", par.sample).Write()
        for key, value in provenance.items():
            ROOT.TNamed(f"provenance_{key}", str(value)).Write()
    finally:
        f.Close()


def read(path):
    from hist_analysis.python.notebook_setup import load_root
    ROOT = load_root(batch=True)
    f = ROOT.TFile.Open(str(path))
    try:
        vec = lambda n: np.array([f.Get(n)[i] for i in range(f.Get(n).GetNrows())])
        tfp = lambda n: np.array([f.Get(n).GetParameter(i) for i in range(f.Get(n).GetNpar())])
        means = vec("vSlicePtMean")
        n = len(means)
        par = Parametrisation(f.Get("sample").GetTitle(), tfp("fJERBase"), tfp("fJESBase"),
                              np.array([tfp(f"fJERVsEta_{j}") for j in range(n)]),
                              np.array([tfp(f"fJESVsEta_{j}") for j in range(n)]), means,
                              pt_slices=tuple(zip(vec("vSlicePtLow"), vec("vSlicePtHigh"))),
                              pt_clamp=tuple(vec("vPtClamp")), eta_clamp=float(vec("vEtaClamp")[0]),
                              eta_low=vec("vSliceEtaLow"), eta_high=vec("vSliceEtaHigh"),
                              pt_max_eta=vec("vPtMaxEta"), pt_max=vec("vPtMax"))
    finally:
        f.Close()
    return par


SAMPLES = ("embedding_Pbgoing", "embedding_pgoing", "pythia_Pbgoing", "pythia_pgoing", "pythia_cp5_pp")


def file_name(sample: str) -> str:
    return f"jesJerEta_{sample}.root"


def input_path(base_dir, sample: str) -> Path:
    """Original merged producer output for a sample (not the reusable cache, which can be stale)."""
    base_dir = Path(base_dir)
    if sample == "pythia_cp5_pp":
        return base_dir / "pythia" / "cp5tune" / "HiForestMiniAOD_hist.root"
    generator, direction = sample.split("_")
    return base_dir / generator / direction / f"{generator}_{direction}_jetId.root"


def _git_revision(repo: Path) -> str:
    import subprocess
    try:
        rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=repo, capture_output=True,
                             text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "hist_analysis/python/jes_jer_eta.py"],
                               cwd=repo, capture_output=True, text=True, check=True).stdout.strip()
        return rev + ("+uncommitted jes_jer_eta.py" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def derive_file(input_file, sample: str, output_dir, histogram: str = "hRecoInclusiveJetJESPtEta"):
    """Derive and write the parametrisation of one sample; returns (Parametrisation, output path)."""
    from hist_analysis.python.notebook_setup import load_root
    ROOT = load_root(batch=True)
    input_file = Path(input_file)
    f = ROOT.TFile.Open(str(input_file))
    if not f or f.IsZombie():
        raise OSError(f"Cannot open {input_file}")
    try:
        hist = f.Get(histogram)
        if not hist:
            raise KeyError(f"{input_file} has no {histogram}")
        template = sgm.th_arrays(hist)
    finally:
        f.Close()
    par = derive(template, sample)
    output = Path(output_dir) / file_name(sample)
    write(output, par, {"input_file": input_file, "input_md5": sgm.file_md5(input_file), "histogram": histogram,
                        "git_revision": _git_revision(Path(__file__).resolve().parents[2])})
    return par, output
