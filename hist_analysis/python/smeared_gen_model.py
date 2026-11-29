"""Parametric detector model for the smeared-gen extended response.

A gen jet becomes a pseudo-reco jet in three steps, all fitted to full simulation:

1. Efficiency: keep the jet with probability ``p0 * exp(-(p1 / pT)**p2)``.
   The map is hRefSelInclusiveJetPtEtaLabUnflipped / hGenInclusiveJetPtEtaLabUnflipped,
   in gen pT and detector (unflipped) eta, with jet-ID method 2 in the numerator
   (processForestSimple.C:3214-3228).
2. Response R = reco/ref drawn from a Gaussian core plus Crystal Ball tails.
   - Core: mu = JES(pT, eta), sigma = JER(pT, eta).
   - Tails: exponents nL and nR shared per detector-eta region; tail starts alphaL and alphaR
     (in units of the core sigma) are quadratic in ln pT.
   - pT slices: MODEL_PT_SLICES, from 30 GeV (no lower-pT anchor).
   - Below PT_LOW_EVALUATION = 30.5 GeV, JES, JER and the tail starts take their value at 30.5 GeV;
     the efficiency is used down to EFFICIENCY_PT_MIN = 20 GeV and takes its 20 GeV value below.
   - The template is hRecoInclusiveJetJESPtEta (reco/ref, refPt, refEta), filled at
     processForestSimple.C:3265.
3. The data/MC JER scale factor, applied as in the producer (hybrid or stochastic branch).
   This module does not apply step 3; the producer does.

Every fit is binned. The model is averaged over each bin (``bin_average``), so the coarse
0.04-wide response bins do not bias the fitted width.

The density in t = (R - mu) / sigma, up to normalisation, is::

    exp(-t^2/2)                     for -aL <= t <= aR
    A_L * (B_L - t)^(-nL)           for t < -aL,  A_L = (nL/aL)^nL exp(-aL^2/2),  B_L = nL/aL - aL
    A_R * (B_R + t)^(-nR)           for t >  aR,  A_R = (nR/aR)^nR exp(-aR^2/2),  B_R = nR/aR - aR

It is truncated to R in [R_MIN, R_MAX], the range of the full-simulation template. The CDF
and its inverse are closed-form (``cb_cdf`` and ``cb_inverse_cdf``); the C++ sampler uses
the same formulas.
"""

from __future__ import annotations

import hashlib
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf, erfinv

# The 12 pT slices of the producer's eta-dependent JER (processForestSimple.C:4199-4210).
# The last slice is capped at 1010 GeV, the end of the template pT axis.
JER_PT_SLICES = ((30., 50.), (50., 80.), (80., 100.), (100., 120.), (120., 150.), (150., 180.),
                 (180., 220.), (220., 280.), (280., 350.), (350., 450.), (450., 540.), (540., 1010.))
# Model slices: the producer's JER slices with 30-50 split into 30-40 and 40-50. The fit starts
# at 30 GeV and is not anchored by lower-pT jets: the 20-30 GeV width lies about 15% above the
# trend from 30 GeV (consistent with the pT-hat > 15 GeV generation threshold), and anchoring
# there makes the 40-50 GeV width worse (review/Claude_smeared_gen_response_model_fits.md).
MODEL_PT_SLICES = ((30., 40.), (40., 50.)) + JER_PT_SLICES[1:]
# Signed detector-eta regions that share the tail exponents.
TAIL_REGIONS = ((-2.6, -1.9), (-1.9, -1.3), (-1.3, -0.8), (-0.8, 0.8), (0.8, 1.3), (1.3, 1.9), (1.9, 2.6))
# JES eta binning: 0.1 inside |eta| < 2.6, wider bins outside, where statistics are low.
JES_ETA_EDGES = np.round(np.r_[[-4.0, -3.5, -3.0], np.arange(-2.6, 2.6001, 0.1), [3.0, 3.5, 4.0]], 6)
# Lower pT bound of JES, JER and the tail starts: a jet below it gets the model value at this
# pT (user decision, 2026-11-27). Jets below about 25 GeV
# are unreliable in samples generated with pT-hat > 15 GeV.
PT_LOW_EVALUATION = 30.5
# The efficiency uses the fitted function down to 20 GeV, and its 20 GeV value below that
# (user decision, 2026-11-27).
EFFICIENCY_PT_MIN = 20.
PT_CLAMP = (PT_LOW_EVALUATION, 800.)    # JES / JER fit and evaluation range in pT (GeV), stored in hCorePtClamp
# Per eta bin, JES/JER are further capped at the highest fitted cell mean pT (hCorePtMax): no
# extrapolation into empty high-pT bins (user decision, 2026-11-28).
R_MIN, R_MAX = 0.0, 2.0          # response support (template range)
TAIL_FIT_RANGE = (0.3, 1.7)      # fit range in R
TAIL_FIT_REL_FLOOR = 0.02        # relative error floor per bin in the tail fit (see fit_tail_region)
# Tail-fit window: bins holding more than this fraction of the slice's jets. Bins below 1e-4
# hold <= 0.064% of the jets and <= 0.3% of <R^4> (embedding Pb-going; review file).
TAIL_FIT_MIN_FRACTION = 1e-4
N_SUB = 9                        # sub-samples per bin for bin averaging
ALPHA_BOUNDS = (0.5, 5.0)
N_BOUNDS = (1.05, 500.)
MIN_TEMPLATE_ENTRIES = 200


# --------------------------------------------------------------------------- histogram I/O
def _axis_edges(axis):
    return np.array([axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)])


def th_arrays(hist):
    """Return (edges per axis, contents, sumw2) without flow bins, axes in ROOT order (x, y, z)."""
    dim = hist.GetDimension()
    axes = [hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis()][:dim]
    shape = [a.GetNbins() + 2 for a in axes]
    n = int(np.prod(shape))
    if not hist.InheritsFrom("TArrayD"):
        raise TypeError(f"{hist.GetName()}: expected a double-precision histogram (TH*D)")
    buffer = hist.GetArray()
    buffer.reshape((n,))
    contents = np.array(buffer, dtype=np.float64, copy=True)
    sw2 = hist.GetSumw2()
    if sw2.GetSize() == n:
        sw_buffer = sw2.GetArray()
        sw_buffer.reshape((n,))
        sumw2 = np.array(sw_buffer, dtype=np.float64, copy=True)
    else:
        sumw2 = contents.copy()
    # ROOT global bin = x + nx2 * (y + ny2 * z): reshape in reverse axis order.
    contents = contents.reshape(shape[::-1])
    sumw2 = sumw2.reshape(shape[::-1])
    inner = tuple(slice(1, -1) for _ in shape)
    return [_axis_edges(a) for a in axes], contents[inner].T, sumw2[inner].T


def file_md5(path) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# --------------------------------------------------------------------------- core math
def bin_average(function, edges, n_sub: int = N_SUB):
    """Mean of ``function`` over each bin, from ``n_sub`` evenly spaced points."""
    edges = np.asarray(edges, float)
    u = (np.arange(n_sub) + 0.5) / n_sub
    x = edges[:-1, None] + np.diff(edges)[:, None] * u[None, :]
    return function(x).mean(axis=1)


def _log_tail_norm(alpha, n):
    return n * np.log(n / alpha) - 0.5 * alpha * alpha


def cb_density(t, aL, nL, aR, nR):
    """Unnormalised Gaussian-core plus double power-law density in t (see module docstring)."""
    shape = np.shape(t)
    t = np.array(t, dtype=float).reshape(-1)
    out = np.exp(-0.5 * t * t)
    left, right = t < -aL, t > aR
    out[left] = np.exp(_log_tail_norm(aL, nL) - nL * np.log(nL / aL - aL - t[left]))
    out[right] = np.exp(_log_tail_norm(aR, nR) - nR * np.log(nR / aR - aR + t[right]))
    return out.reshape(shape) if shape else float(out[0])


def _cb_raw_cdf(t, aL, nL, aR, nR):
    """Integral of cb_density from -inf to t (closed form; requires nL, nR > 1)."""
    t = np.asarray(t, float)
    i_left = np.exp(-0.5 * aL * aL) * (nL / aL) / (nL - 1.)
    i_core = math.sqrt(math.pi / 2.) * (math.erf(aR / math.sqrt(2.)) + math.erf(aL / math.sqrt(2.)))
    i_right = np.exp(-0.5 * aR * aR) * (nR / aR) / (nR - 1.)
    total = i_left + i_core + i_right
    left = np.exp(_log_tail_norm(aL, nL) + (1. - nL) * np.log(np.maximum(nL / aL - aL - np.minimum(t, -aL), 1e-300))) / (nL - 1.)
    core = i_left + math.sqrt(math.pi / 2.) * (erf(np.clip(t, -aL, aR) / math.sqrt(2.)) + math.erf(aL / math.sqrt(2.)))
    upper = np.exp(_log_tail_norm(aR, nR) + (1. - nR) * np.log(np.maximum(nR / aR - aR + np.maximum(t, aR), 1e-300))) / (nR - 1.)
    value = np.where(t < -aL, left, np.where(t <= aR, core, total - upper))
    return value, (i_left, i_core, i_right, total)


def cb_cdf(r, mu, sigma, aL, nL, aR, nR, r_min: float = R_MIN, r_max: float = R_MAX):
    """CDF in R of the density truncated to [r_min, r_max]."""
    lo, _ = _cb_raw_cdf((r_min - mu) / sigma, aL, nL, aR, nR)
    hi, _ = _cb_raw_cdf((r_max - mu) / sigma, aL, nL, aR, nR)
    val, _ = _cb_raw_cdf((np.clip(r, r_min, r_max) - mu) / sigma, aL, nL, aR, nR)
    return (val - lo) / (hi - lo)


def cb_inverse_cdf(u, mu, sigma, aL, nL, aR, nR, r_min: float = R_MIN, r_max: float = R_MAX):
    """Closed-form inverse of ``cb_cdf``; u is clamped to (1e-15, 1 - 1e-15)."""
    u = np.clip(np.asarray(u, float), 1e-15, 1. - 1e-15)
    lo, (i_left, i_core, i_right, total) = _cb_raw_cdf((r_min - mu) / sigma, aL, nL, aR, nR)
    hi, _ = _cb_raw_cdf((r_max - mu) / sigma, aL, nL, aR, nR)
    c = lo + u * (hi - lo)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        t_left = nL / aL - aL - np.exp((np.log(c * (nL - 1.)) - _log_tail_norm(aL, nL)) / (1. - nL))
        arg = (c - i_left) / math.sqrt(math.pi / 2.) - math.erf(aL / math.sqrt(2.))
        t_core = math.sqrt(2.) * erfinv(np.clip(arg, -1. + 1e-16, 1. - 1e-16))
        d = total - c
        t_right = np.exp((np.log(d * (nR - 1.)) - _log_tail_norm(aR, nR)) / (1. - nR)) - (nR / aR - aR)
    t = np.where(c <= i_left, t_left, np.where(c <= i_left + i_core, t_core, t_right))
    return np.clip(mu + sigma * t, r_min, r_max)


def efficiency_function(pt, p0, p1, p2):
    pt = np.maximum(np.asarray(pt, float), 1e-6)
    return p0 * np.exp(-np.power(p1 / pt, p2))


# --------------------------------------------------------------------------- fits
@dataclass
class FitResult:
    values: np.ndarray
    errors: np.ndarray
    chi2: float
    ndf: int
    ok: bool


def _lsq(residual, p0, lower, upper, x_scale="jac"):
    result = least_squares(residual, p0, bounds=(lower, upper), x_scale=x_scale)
    jac = result.jac
    # Scale the columns before inverting: parameters differ by many orders of magnitude.
    scale = np.sqrt(np.sum(jac * jac, axis=0))
    scale = np.where(scale > 0, scale, 1.)
    try:
        cov = np.linalg.inv((jac / scale).T @ (jac / scale)) / np.outer(scale, scale)
        errors = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        errors = np.full(len(p0), np.nan)
    chi2 = float(np.sum(result.fun ** 2))
    return result, errors, chi2


def fit_gaussian_core(edges, y, e):
    """Bin-averaged Gaussian fit within +-2 RMS of the histogram mean (method of 02_mc_jet_JES_JER)."""
    edges, y, e = map(lambda a: np.asarray(a, float), (edges, y, e))
    centres = 0.5 * (edges[1:] + edges[:-1])
    total = y.sum()
    if total <= 0:
        return None
    mean = np.sum(centres * y) / total
    rms = math.sqrt(max(np.sum(y * (centres - mean) ** 2) / total, 1e-12))
    sel = (centres > mean - 2 * rms) & (centres < mean + 2 * rms) & (e > 0)
    if sel.sum() < 4:
        return None

    def residual(p):
        model = p[0] * bin_average(lambda x: np.exp(-0.5 * ((x - p[1]) / p[2]) ** 2), edges)
        return (model[sel] - y[sel]) / e[sel]

    result, errors, chi2 = _lsq(residual, [y.max(), mean, rms], [0, mean - rms, 0.2 * rms], [np.inf, mean + rms, 3 * rms])
    return FitResult(result.x, errors, chi2, int(sel.sum() - 3), bool(result.success))


def fit_efficiency(pt_edges, numerator, denominator, num_sumw2, den_sumw2):
    """Fit p0*exp(-(p1/pT)^p2) to a weighted efficiency profile in pT (one eta bin).

    The error uses the effective number of denominator entries, N_eff = (sum w)^2 / sum w^2,
    in the binomial formula; bins with no denominator are skipped.
    """
    centres = 0.5 * (pt_edges[1:] + pt_edges[:-1])
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(denominator > 0, numerator / denominator, np.nan)
        n_eff = np.where(den_sumw2 > 0, denominator ** 2 / den_sumw2, 0.)
        err = np.sqrt(np.clip(eff * (1 - eff), 0, None) / n_eff)
    # A floor on the error keeps bins with eff == 1 exactly from carrying infinite weight.
    floor = np.where(n_eff > 0, 1. / (n_eff + 2.), np.inf)
    err = np.maximum(err, floor)
    sel = np.isfinite(eff) & np.isfinite(err) & (n_eff > 0)
    if sel.sum() < 4:
        return None

    def residual(p):
        model = bin_average(lambda x: efficiency_function(x, *p), pt_edges)
        return (model[sel] - eff[sel]) / err[sel]

    result, errors, chi2 = _lsq(residual, [0.99, 15., 3.], [0., 0., 0.5], [1., 60., 30.])
    return FitResult(result.x, errors, chi2, int(sel.sum() - 3), bool(result.success))


def fit_quadratic_lnpt(pt_centres, values, errors):
    """Weighted quadratic fit of ``values`` versus ln pT; returns (coefficients high-to-low, chi2, ndf)."""
    x = np.log(np.asarray(pt_centres, float))
    errors = np.asarray(errors, float)
    # Parameters at a bound or with a singular covariance get a large error (small weight).
    errors = np.where(np.isfinite(errors) & (errors > 1e-4), errors, 1.)
    w = 1. / errors
    coefficients = np.polyfit(x, values, 2, w=w)
    chi2 = float(np.sum(((np.polyval(coefficients, x) - values) * w) ** 2))
    return coefficients, chi2, len(x) - 3


def slice_centre(low, high):
    return math.sqrt(low * min(high, PT_CLAMP[1]))


# --------------------------------------------------------------------------- producer JER
def core_table(template, pt_slices=MODEL_PT_SLICES, eta_edges=JES_ETA_EDGES):
    """Gaussian-core mu and sigma per (eta bin, pT slice) from the (R, refPt, refEta) template.

    ``template`` is the tuple returned by ``th_arrays``. Slices whose eta or pT edges do not
    coincide with template bin edges raise ValueError.
    """
    (r_edges, pt_edges, eta_axis), values, sumw2 = template

    def index(edges, value):
        i = int(np.argmin(np.abs(edges - value)))
        if abs(edges[i] - value) > 1e-6:
            raise ValueError(f"{value} is not a template bin edge")
        return i

    n_eta, n_pt = len(eta_edges) - 1, len(pt_slices)
    out = {k: np.full((n_eta, n_pt), np.nan) for k in ("mu", "mu_err", "sigma", "sigma_err", "entries", "mean_pt")}
    out["y"], out["e"] = {}, {}
    pt_centres = 0.5 * (pt_edges[1:] + pt_edges[:-1])
    for i in range(n_eta):
        ze = index(eta_axis, eta_edges[i]), index(eta_axis, eta_edges[i + 1])
        for j, (low, high) in enumerate(pt_slices):
            ye = index(pt_edges, low), index(pt_edges, high)
            y = values[:, ye[0]:ye[1], ze[0]:ze[1]].sum(axis=(1, 2))
            e = np.sqrt(sumw2[:, ye[0]:ye[1], ze[0]:ze[1]].sum(axis=(1, 2)))
            n_entries = (y.sum() / np.sqrt(max(e @ e, 1e-300)) if y.sum() > 0 else 0.) ** 2
            out["entries"][i, j] = n_entries
            weights = values[:, ye[0]:ye[1], ze[0]:ze[1]].sum(axis=(0, 2))
            out.setdefault("pt_weights", {})[i, j] = (pt_centres[ye[0]:ye[1]], weights)
            if weights.sum() > 0:
                out["mean_pt"][i, j] = np.sum(weights * pt_centres[ye[0]:ye[1]]) / weights.sum()
            out["y"][i, j], out["e"][i, j] = y, e
            if n_entries < MIN_TEMPLATE_ENTRIES:
                continue
            fit = fit_gaussian_core(r_edges, y, e)
            if fit is None or not fit.ok:
                continue
            out["mu"][i, j], out["sigma"][i, j] = fit.values[1], fit.values[2]
            out["mu_err"][i, j], out["sigma_err"][i, j] = fit.errors[1], fit.errors[2]
    out["r_edges"] = r_edges
    out["eta_edges"] = np.asarray(eta_edges, float)
    out["pt_slices"] = tuple(tuple(map(float, sl)) for sl in pt_slices)
    return out


# --------------------------------------------------------------------------- smooth core model
def jer_nsc(pt, n, s, c):
    """sqrt(N|N|/pT^2 + S^2/pT + C^2), the CMS noise-stochastic-constant form."""
    pt = np.asarray(pt, float)
    return np.sqrt(np.maximum(n * abs(n) / pt ** 2 + s * s / pt + c * c, 1e-12))


def fit_jer_nsc(pt, sigma, errors):
    sel = np.isfinite(sigma) & np.isfinite(errors) & (errors > 0)
    if sel.sum() < 4:
        return None
    pt, sigma, errors = pt[sel], sigma[sel], errors[sel]

    def residual(p):
        return (jer_nsc(pt, *p) - sigma) / errors

    result, errs, chi2 = _lsq(residual, [1.0, 0.9, 0.04], [-10., 0., 0.], [10., 5., 0.5], x_scale=[1., 0.1, 0.01])
    return FitResult(result.x, errs, chi2, int(sel.sum() - 3), bool(result.success))


@dataclass
class CoreModel:
    eta_edges: np.ndarray
    jes: np.ndarray          # (n_eta, 3): c0 + c1*x + c2*x^2, x = ln(clamped pT)
    jer: np.ndarray          # (n_eta, 3): N, S, C
    pt_clamp: tuple = PT_CLAMP
    pt_max: np.ndarray = None  # (n_eta,): highest fitted cell mean pT; None = no per-eta cap

    def _row(self, eta):
        eta = np.clip(np.asarray(eta, float), self.eta_edges[0], self.eta_edges[-1] - 1e-9)
        return np.clip(np.searchsorted(self.eta_edges, eta, side="right") - 1, 0, len(self.eta_edges) - 2)

    def capped_pt(self, pt, eta):
        pt = np.clip(np.asarray(pt, float), *self.pt_clamp)
        if self.pt_max is None:
            return pt
        return np.minimum(pt, self.pt_max[self._row(eta)])

    def mu(self, pt, eta):
        x = np.log(self.capped_pt(pt, eta))
        c = self.jes[self._row(eta)]
        return c[..., 0] + c[..., 1] * x + c[..., 2] * x * x

    def sigma(self, pt, eta):
        p = self.jer[self._row(eta)]
        return jer_nsc(self.capped_pt(pt, eta), p[..., 0], p[..., 1], p[..., 2])


def fit_core_model(table, eta_edges=JES_ETA_EDGES):
    """Smooth the per-cell core in pT, separately in every eta bin.

    pT is clamped to PT_CLAMP, both in the fit and in the evaluation.
    """
    pt_clamp = PT_CLAMP
    n_eta = len(eta_edges) - 1
    jes, jer = np.full((n_eta, 3), np.nan), np.full((n_eta, 3), np.nan)
    quality = {"jes_chi2": np.full(n_eta, np.nan), "jes_ndf": np.zeros(n_eta, int),
               "jer_chi2": np.full(n_eta, np.nan), "jer_ndf": np.zeros(n_eta, int),
               "filled_from": np.arange(n_eta)}
    fitted = np.zeros(n_eta, bool)
    pt_max = np.full(n_eta, pt_clamp[1])
    for i in range(n_eta):
        pt, mu, mu_err = table["mean_pt"][i], table["mu"][i], table["mu_err"][i]
        sel = np.isfinite(mu) & np.isfinite(mu_err) & (mu_err > 0) & np.isfinite(pt) & (pt <= pt_clamp[1])
        if sel.sum() < 4 or np.sum(np.isfinite(table["sigma"][i]) & (table["sigma_err"][i] > 0)) < 4:
            continue
        x = np.log(np.clip(pt[sel], *pt_clamp))
        w = 1. / mu_err[sel]
        coefficients = np.polyfit(x, mu[sel], 2, w=w)[::-1]    # c0, c1, c2
        jes[i] = coefficients
        quality["jes_chi2"][i] = float(np.sum(((coefficients[0] + coefficients[1] * x + coefficients[2] * x * x - mu[sel]) * w) ** 2))
        quality["jes_ndf"][i] = int(sel.sum() - 3)
        sigma_ok = np.where(pt <= pt_clamp[1], table["sigma"][i], np.nan)
        fit = fit_jer_nsc(np.clip(pt, *pt_clamp), sigma_ok, table["sigma_err"][i])
        populated = sel & np.isfinite(sigma_ok)
        pt_max[i] = float(min(pt[populated].max(), pt_clamp[1])) if populated.any() else pt_clamp[0]
        jer[i] = fit.values
        quality["jer_chi2"][i], quality["jer_ndf"][i] = fit.chi2, fit.ndf
        fitted[i] = True
    # Bins without enough ID-passing matched jets (|eta| above about 3, where the efficiency
    # is near 0) take the parameters of the nearest fitted bin; ``filled_from`` records it.
    good = np.where(fitted)[0]
    if good.size == 0:
        raise RuntimeError("No eta bin has enough templates for the core fit")
    centres = 0.5 * (np.asarray(eta_edges)[1:] + np.asarray(eta_edges)[:-1])
    for i in np.where(~fitted)[0]:
        source = good[np.argmin(np.abs(centres[good] - centres[i]))]
        jes[i], jer[i], quality["filled_from"][i] = jes[source], jer[source], source
        pt_max[i] = pt_max[source]
    return CoreModel(np.asarray(eta_edges, float), jes, jer, pt_clamp, pt_max), quality


# --------------------------------------------------------------------------- tails
@dataclass
class TailModel:
    regions: tuple
    n_left: np.ndarray       # (n_regions,)
    n_right: np.ndarray
    alpha_left: np.ndarray   # (n_regions, 3): c0 + c1*x + c2*x^2, x = ln(pT) clamped to lnpt_range
    alpha_right: np.ndarray
    lnpt_range: tuple = None  # (ln PT_LOW_EVALUATION, ln of last slice centre)

    def _row(self, eta):
        edges = np.array([r[0] for r in self.regions] + [self.regions[-1][1]])
        eta = np.clip(np.asarray(eta, float), edges[0], edges[-1] - 1e-9)
        return np.clip(np.searchsorted(edges, eta, side="right") - 1, 0, len(self.regions) - 1)

    def parameters(self, pt, eta):
        row = self._row(eta)
        x = np.clip(np.log(np.asarray(pt, float)), *(self.lnpt_range or ALPHA_LNPT_RANGE))
        a_l = self.alpha_left[row]
        a_r = self.alpha_right[row]
        alpha_l = np.clip(a_l[..., 0] + a_l[..., 1] * x + a_l[..., 2] * x * x, *ALPHA_BOUNDS)
        alpha_r = np.clip(a_r[..., 0] + a_r[..., 1] * x + a_r[..., 2] * x * x, *ALPHA_BOUNDS)
        return alpha_l, self.n_left[row], alpha_r, self.n_right[row]


# alpha is evaluated only between the first and last JER slice centres (no extrapolation).
ALPHA_LNPT_RANGE = (math.log(PT_LOW_EVALUATION), math.log(slice_centre(*MODEL_PT_SLICES[-1])))


def _profiled_chi2_terms(model, y, e, sel):
    """Residuals after the best normalisation of ``model`` to ``y`` (one free scale)."""
    w = 1. / e[sel] ** 2
    m = model[sel]
    denominator = np.sum(m * m * w)
    scale = np.sum(m * y[sel] * w) / denominator if denominator > 0 else 0.
    return (scale * m - y[sel]) / e[sel]


def _region_slices(table, core, region, eta_edges=None):
    """Per pT slice of a region: the summed MC template and the mixture components that model it.

    The model of a region-summed template is the weighted sum of one component per
    (10-GeV template pT bin, 0.1-eta bin), each with the smooth core mu(pT, eta), sigma(pT, eta)
    that the producer uses for a jet of that pT and eta, and with the MC weight of that cell.
    The tails are therefore fitted to exactly the mixture the producer generates; per-cell
    core fits, which scatter by about 4%, are not used.
    """
    eta_edges = table["eta_edges"] if eta_edges is None else eta_edges
    centres = 0.5 * (eta_edges[1:] + eta_edges[:-1])
    rows = np.where((centres > region[0]) & (centres < region[1]))[0]
    out = []
    for j in range(len(table["pt_slices"])):
        cells = [i for i in rows if (i, j) in table["y"]]
        y = np.sum([table["y"][(i, j)] for i in cells], axis=0) if cells else None
        if y is None or y.sum() <= 0:
            continue
        e = np.sqrt(np.sum([table["e"][(i, j)] ** 2 for i in cells], axis=0))
        pts, etas, weights = [], [], []
        for i in cells:
            pt_c, w = table["pt_weights"][i, j]
            keep = w > 0
            pts.append(pt_c[keep]); weights.append(w[keep]); etas.append(np.full(keep.sum(), centres[i]))
        pts, etas, weights = map(np.concatenate, (pts, etas, weights))
        out.append(dict(slice=j, y=y, e=e, pt=pts, eta=etas, weight=weights / weights.sum(),
                        mu=np.asarray(core.mu(pts, etas), float), sigma=np.asarray(core.sigma(pts, etas), float)))
    return out


def _mixture(r_edges, mu, sigma, weight, a_l, n_l, a_r, n_r):
    """Bin-averaged mixture of unit-normalised components on [R_MIN, R_MAX] (event fractions per bin)."""
    u = (np.arange(N_SUB) + 0.5) / N_SUB
    x = r_edges[:-1, None] + np.diff(r_edges)[:, None] * u[None, :]            # (bins, sub)
    t = (x[None, :, :] - mu[:, None, None]) / sigma[:, None, None]             # (comp, bins, sub)
    a_l, n_l, a_r, n_r = (np.broadcast_to(np.asarray(v, float), mu.shape)[:, None, None] for v in (a_l, n_l, a_r, n_r))
    dens = np.exp(-0.5 * t * t)
    left, right = t < -a_l, t > a_r
    log_l = n_l * np.log(n_l / a_l) - 0.5 * a_l * a_l
    log_r = n_r * np.log(n_r / a_r) - 0.5 * a_r * a_r
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        dens = np.where(left, np.exp(log_l - n_l * np.log(np.where(left, n_l / a_l - a_l - t, 1.))), dens)
        dens = np.where(right, np.exp(log_r - n_r * np.log(np.where(right, n_r / a_r - a_r + t, 1.))), dens)
    per_bin = dens.mean(axis=2) * np.diff(r_edges)[None, :]                     # integral per bin
    per_bin /= per_bin.sum(axis=1, keepdims=True)
    return np.sum(weight[:, None] * per_bin, axis=0)


def fit_tail_region(table, core, region, r_edges, fit_range=TAIL_FIT_RANGE, rel_floor=TAIL_FIT_REL_FLOOR,
                    min_fraction=TAIL_FIT_MIN_FRACTION):
    """Fit nL, nR (shared) and alphaL, alphaR per pT slice to the region-summed templates.

    The core of every component is fixed to the smooth model ``core``; one normalisation per
    slice is profiled. A relative error floor ``rel_floor`` is added to every bin: without it the
    high-statistics core bins dominate the chi2, and the tails, which drive the migrations of a
    steeply falling spectrum, are under-fitted.
    """
    slices = _region_slices(table, core, region)
    centres = 0.5 * (r_edges[1:] + r_edges[:-1])
    window = (centres > fit_range[0]) & (centres < fit_range[1])
    n_slices = len(table["pt_slices"])

    def residual(p, alpha_left=None, alpha_right=None):
        n_l, n_r = np.exp(p[0]), np.exp(p[1])
        out = []
        for sl in slices:
            j = sl["slice"]
            a_l = alpha_left[j] if alpha_left is not None else p[2 + j]
            a_r = alpha_right[j] if alpha_right is not None else p[2 + n_slices + j]
            model = _mixture(r_edges, sl["mu"], sl["sigma"], sl["weight"], a_l, n_l, a_r, n_r)
            sel = window & (sl["e"] > 0)
            if min_fraction is not None:
                # Population window (default): only bins holding more than ``min_fraction`` of the
                # slice's jets. ``min_fraction=None`` falls back to the fixed R window ``fit_range``.
                sel = (sl["e"] > 0) & (sl["y"] > min_fraction * sl["y"].sum())
            out.append(_profiled_chi2_terms(model, sl["y"], np.hypot(sl["e"], rel_floor * sl["y"]), sel))
        return np.concatenate(out)

    lower = np.r_[np.log(N_BOUNDS[0]), np.log(N_BOUNDS[0]), [ALPHA_BOUNDS[0]] * 2 * n_slices]
    upper = np.r_[np.log(N_BOUNDS[1]), np.log(N_BOUNDS[1]), [ALPHA_BOUNDS[1]] * 2 * n_slices]
    start = np.r_[np.log(5.), np.log(5.), [2.0] * n_slices, [2.5] * n_slices]
    result, errors, chi2 = _lsq(residual, start, lower, upper)
    alphas_l, alphas_r = result.x[2:2 + n_slices], result.x[2 + n_slices:]
    err_l, err_r = errors[2:2 + n_slices], errors[2 + n_slices:]
    return dict(slices=slices, residual=residual, x=result.x, chi2=chi2, n_points=len(result.fun),
                alpha_left=alphas_l, alpha_right=alphas_r, alpha_left_err=err_l, alpha_right_err=err_r,
                n_left=float(np.exp(result.x[0])), n_right=float(np.exp(result.x[1])), success=bool(result.success))


def fit_tail_model(table, core, r_edges, regions=TAIL_REGIONS, **fit_options):
    """Shared exponents per region; alphas smoothed (quadratic in ln pT); exponents refitted."""
    n_l, n_r, a_l, a_r, diagnostics = [], [], [], [], []
    x_slices = np.log([slice_centre(*s) for s in table["pt_slices"]])
    lnpt_range = (math.log(PT_LOW_EVALUATION), float(x_slices[-1]))
    for region in regions:
        free = fit_tail_region(table, core, region, r_edges, **fit_options)
        c_l, chi_l, ndf_l = fit_quadratic_lnpt(np.exp(x_slices), free["alpha_left"], free["alpha_left_err"])
        c_r, chi_r, ndf_r = fit_quadratic_lnpt(np.exp(x_slices), free["alpha_right"], free["alpha_right_err"])
        smooth_l = np.clip(np.polyval(c_l, np.clip(x_slices, *lnpt_range)), *ALPHA_BOUNDS)
        smooth_r = np.clip(np.polyval(c_r, np.clip(x_slices, *lnpt_range)), *ALPHA_BOUNDS)
        refit = least_squares(lambda p: free["residual"](p, smooth_l, smooth_r), free["x"][:2],
                              bounds=([np.log(N_BOUNDS[0])] * 2, [np.log(N_BOUNDS[1])] * 2))
        n_l.append(float(np.exp(refit.x[0])))
        n_r.append(float(np.exp(refit.x[1])))
        a_l.append(c_l[::-1])
        a_r.append(c_r[::-1])
        diagnostics.append(dict(region=region, free=free, alpha_left_smooth=smooth_l, alpha_right_smooth=smooth_r,
                                alpha_left_chi2=(chi_l, ndf_l), alpha_right_chi2=(chi_r, ndf_r),
                                final_chi2=float(np.sum(refit.fun ** 2)), final_points=len(refit.fun),
                                refit_success=bool(refit.success)))
    return TailModel(tuple(regions), np.array(n_l), np.array(n_r), np.array(a_l), np.array(a_r), lnpt_range), diagnostics


# --------------------------------------------------------------------------- efficiency
@dataclass
class EfficiencyModel:
    eta_edges: np.ndarray
    params: np.ndarray       # (n_eta, 3): p0, p1, p2
    pt_min: float = EFFICIENCY_PT_MIN

    def __call__(self, pt, eta):
        eta = np.clip(np.asarray(eta, float), self.eta_edges[0], self.eta_edges[-1] - 1e-9)
        row = np.clip(np.searchsorted(self.eta_edges, eta, side="right") - 1, 0, len(self.eta_edges) - 2)
        p = self.params[row]
        return efficiency_function(np.maximum(np.asarray(pt, float), self.pt_min), p[..., 0], p[..., 1], p[..., 2])


def fit_efficiency_model(numerator_hist, denominator_hist):
    """Fit the efficiency function in every detector-eta bin of the map."""
    (pt_edges, eta_edges), numerator, num_sumw2 = th_arrays(numerator_hist)
    (pt_check, eta_check), denominator, den_sumw2 = th_arrays(denominator_hist)
    if not (np.allclose(pt_edges, pt_check) and np.allclose(eta_edges, eta_check)):
        raise ValueError("Efficiency numerator and denominator binning differ")
    params = np.full((len(eta_edges) - 1, 3), np.nan)
    quality = {"chi2": np.full(len(eta_edges) - 1, np.nan), "ndf": np.zeros(len(eta_edges) - 1, int),
               "status": np.zeros(len(eta_edges) - 1, int)}
    for i in range(len(eta_edges) - 1):
        fit = fit_efficiency(pt_edges, numerator[:, i], denominator[:, i], num_sumw2[:, i], den_sumw2[:, i])
        if fit is None:
            raise RuntimeError(f"Efficiency fit impossible in eta bin {eta_edges[i]}..{eta_edges[i + 1]}")
        params[i] = fit.values
        quality["chi2"][i], quality["ndf"][i], quality["status"][i] = fit.chi2, fit.ndf, int(fit.ok)
    return EfficiencyModel(eta_edges, params), quality, (pt_edges, eta_edges, numerator, denominator, den_sumw2)


# --------------------------------------------------------------------------- closure
def response_closure(table, core, tails, r_edges, regions=TAIL_REGIONS, powers=(5, 7)):
    """Per region and pT slice: model / MC for folded yields <R^(n-1)> over [R_MIN, R_MAX] and the
    fraction of jets beyond 3 sigma of the core.

    The model is the mixture the producer generates: one component per (template pT bin,
    0.1-eta bin) with the final smooth core and the final smooth tails at that pT and eta,
    weighted by the MC population. The Gaussian reference uses the same cores without tails.
    """
    centres = 0.5 * (r_edges[1:] + r_edges[:-1])
    rows = []
    for region in regions:
        for sl in _region_slices(table, core, region):
            a_l, n_l, a_r, n_r = (np.asarray(v, float) for v in tails.parameters(sl["pt"], sl["eta"]))
            model = _mixture(r_edges, sl["mu"], sl["sigma"], sl["weight"], a_l, n_l, a_r, n_r)
            gauss = _mixture(r_edges, sl["mu"], sl["sigma"], sl["weight"], 50., 50., 50., 50.)
            mc = sl["y"] / sl["y"].sum()
            mu_ref = float(np.sum(sl["weight"] * sl["mu"]))
            sigma_ref = float(np.sum(sl["weight"] * sl["sigma"]))
            outside = np.abs(centres - mu_ref) > 3 * sigma_ref
            low, high = table["pt_slices"][sl["slice"]]
            row = dict(region=region, pt=(low, high), out_mc=float(mc[outside].sum()),
                       out_model=float(model[outside].sum()), out_gauss=float(gauss[outside].sum()))
            for n in powers:
                reference = np.sum(mc * centres ** (n - 1))
                row[f"yield_model_n{n}"] = float(np.sum(model * centres ** (n - 1)) / reference)
                row[f"yield_gauss_n{n}"] = float(np.sum(gauss * centres ** (n - 1)) / reference)
            rows.append(row)
    return rows


# --------------------------------------------------------------------------- output
MODEL_VERSION = "smearedGenModel v3"
MODEL_DESCRIPTION = (
    "eff(pT,eta)=p0*exp(-(p1/pT)^p2), eta=detector (unflipped) eta, histograms hEffP0/P1/P2 vs eta, "
    "pT raised to the bin content of hEffPtMin when below it, eta clamped to the histogram range. "
    "mu(pT,eta)=c0+c1*x+c2*x^2, x=ln(pT clamped to the two bin contents of hCorePtClamp), histograms hJesC0/C1/C2 vs eta. "
    "sigma(pT,eta)=sqrt(N|N|/pT^2+S^2/pT+C^2), pT clamped to hCorePtClamp, histograms hJerN/S/C vs eta. "
    "For both mu and sigma, pT is further capped per eta bin at hCorePtMax (highest fitted mean pT). "
    "Tails: t=(R-mu)/sigma, density exp(-t^2/2) for -aL<=t<=aR, power-law tails outside; "
    "aL,aR = a0+a1*x+a2*x^2 with x=ln(pT) clamped to the two bin contents of hTailLnPtRange, then clamped to [0.5,5]; "
    "histograms hTailNL/NR and hTailAL0..2, hTailAR0..2 vs eta region (eta clamped to [-2.6,2.6]). "
    "R support [0,2]. pT is the gen (ref) jet pT; eta is the gen jet detector eta. "
    "v3 adds Delta eta and Delta phi (smeared_gen_angular.py): same density in t=(Delta-mu)/sigma, "
    "mu=d0+d1*x+d2*x^2+d3/pTc (hEtaMuD0..3, hPhiMuD0..3), sigma NSC (hEtaSigN/S/C, hPhiSigN/S/C), "
    "pTc=min(clamp(pT, h*PtClamp), h*PtMax[eta]), tails hEtaTail*/hPhiTail* as for R, "
    "support h*DeltaRange and |eta+Delta|<=hEtaJetEtaMax for eta."
)


def _th1(name, title, edges, values):
    import ROOT
    from array import array
    hist = ROOT.TH1D(name, title, len(edges) - 1, array("d", [float(v) for v in edges]))
    hist.SetDirectory(0)
    for i, value in enumerate(values, start=1):
        hist.SetBinContent(i, float(value))
    return hist


def write_model(path, efficiency, core, tails, provenance: dict, closure_rows, angular=None):
    """Write all parameter histograms and provenance to ``path`` (a new ROOT file).

    ``angular`` maps "eta"/"phi" to dict(model=AngularModel, closure=rows) (v3); None writes no
    angular keys (a file the producer rejects).
    """
    import ROOT
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    region_edges = [r[0] for r in tails.regions] + [tails.regions[-1][1]]
    objects = [
        _th1("hEffP0", "efficiency p0;detector #eta", efficiency.eta_edges, efficiency.params[:, 0]),
        _th1("hEffP1", "efficiency p1 (GeV);detector #eta", efficiency.eta_edges, efficiency.params[:, 1]),
        _th1("hEffP2", "efficiency p2;detector #eta", efficiency.eta_edges, efficiency.params[:, 2]),
        _th1("hEffPtMin", "efficiency evaluated at max(pT, this value), GeV", [0., 1.], [efficiency.pt_min]),
        _th1("hJesC0", "JES c0;detector #eta", core.eta_edges, core.jes[:, 0]),
        _th1("hJesC1", "JES c1;detector #eta", core.eta_edges, core.jes[:, 1]),
        _th1("hJesC2", "JES c2;detector #eta", core.eta_edges, core.jes[:, 2]),
        _th1("hJerN", "JER N (GeV);detector #eta", core.eta_edges, core.jer[:, 0]),
        _th1("hJerS", "JER S (GeV^{1/2});detector #eta", core.eta_edges, core.jer[:, 1]),
        _th1("hJerC", "JER C;detector #eta", core.eta_edges, core.jer[:, 2]),
        _th1("hCorePtClamp", "pT clamp of JES/JER (bin 1: low, bin 2: high), GeV", [0., 1., 2.], core.pt_clamp),
        _th1("hCorePtMax", "per-eta pT cap of JES/JER (highest fitted mean pT), GeV;detector #eta", core.eta_edges,
             core.pt_max),
        _th1("hTailNL", "tail n_{L};detector #eta", region_edges, tails.n_left),
        _th1("hTailNR", "tail n_{R};detector #eta", region_edges, tails.n_right),
        _th1("hTailLnPtRange", "ln pT clamp range of the tail starts (bin 1: low, bin 2: high)", [0., 1., 2.],
             tails.lnpt_range or ALPHA_LNPT_RANGE),
    ]
    for k in range(3):
        objects.append(_th1(f"hTailAL{k}", f"#alpha_{{L}} coefficient {k};detector #eta", region_edges, tails.alpha_left[:, k]))
        objects.append(_th1(f"hTailAR{k}", f"#alpha_{{R}} coefficient {k};detector #eta", region_edges, tails.alpha_right[:, k]))
    closure = ROOT.TNtupleD("closure", "response closure per region and pT slice",
                            "etaLow:etaHigh:ptLow:ptHigh:outMC:outModel:outGauss:yieldModelN5:yieldGaussN5:yieldModelN7:yieldGaussN7")
    closure.SetDirectory(0)
    for row in closure_rows:
        closure.Fill(row["region"][0], row["region"][1], row["pt"][0], row["pt"][1], row["out_mc"], row["out_model"],
                     row["out_gauss"], row["yield_model_n5"], row["yield_gauss_n5"], row["yield_model_n7"], row["yield_gauss_n7"])
    if angular:
        from hist_analysis.python import smeared_gen_angular as sga
        for kind, entry in angular.items():
            objects.extend(sga.histograms(entry["model"]))
            nt = ROOT.TNtupleD(f"angularClosure_{kind}", f"{kind} residual closure (model vs MC, same estimators)",
                               "etaLow:etaHigh:ptLow:ptHigh:nEff:muMC:muModel:sigmaMC:sigmaModel:"
                               "f35MC:f35Model:f510MC:f510Model:f10MC:f10Model")
            nt.SetDirectory(0)
            for r in entry["closure"]:
                nt.Fill(r["eta"][0], r["eta"][1], r["pt"][0], r["pt"][1], r["n_eff"], r["mu_mc"], r["mu_model"],
                        r["sigma_mc"], r["sigma_model"], r["f35_mc"], r["f35_model"], r["f510_mc"], r["f510_model"],
                        r["f10_mc"], r["f10_model"])
            objects.append(nt)
    out = ROOT.TFile.Open(str(path), "RECREATE")
    if not out or out.IsZombie():
        raise OSError(f"Cannot create {path}")
    try:
        for obj in objects:
            obj.Write()
        closure.Write()
        ROOT.TNamed("modelVersion", MODEL_VERSION).Write()
        ROOT.TNamed("modelDescription", MODEL_DESCRIPTION).Write()
        for key, value in provenance.items():
            ROOT.TNamed(f"provenance_{key}", str(value)).Write()
    finally:
        out.Close()
    return path


def read_model(path):
    """Read a model file back into (EfficiencyModel, CoreModel, TailModel, provenance dict)."""
    import ROOT
    handle = ROOT.TFile.Open(str(path))
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot open {path}")
    try:
        def values(name):
            hist = handle.Get(name)
            if not hist:
                raise KeyError(f"{path}: missing {name}")
            axis = hist.GetXaxis()
            return _axis_edges(axis), np.array([hist.GetBinContent(i) for i in range(1, axis.GetNbins() + 1)])
        eff_edges, p0 = values("hEffP0")
        efficiency = EfficiencyModel(eff_edges, np.column_stack([p0, values("hEffP1")[1], values("hEffP2")[1]]),
                                     float(values("hEffPtMin")[1][0]))
        core_edges, c0 = values("hJesC0")
        core = CoreModel(core_edges, np.column_stack([c0, values("hJesC1")[1], values("hJesC2")[1]]),
                         np.column_stack([values(n)[1] for n in ("hJerN", "hJerS", "hJerC")]),
                         tuple(values("hCorePtClamp")[1]),
                         values("hCorePtMax")[1] if handle.Get("hCorePtMax") else None)   # v1 files: no cap
        region_edges, n_left = values("hTailNL")
        regions = tuple(zip(region_edges[:-1], region_edges[1:]))
        tails = TailModel(regions, n_left, values("hTailNR")[1],
                          np.column_stack([values(f"hTailAL{k}")[1] for k in range(3)]),
                          np.column_stack([values(f"hTailAR{k}")[1] for k in range(3)]),
                          tuple(values("hTailLnPtRange")[1]))
        provenance = {key.GetName(): handle.Get(key.GetName()).GetTitle() for key in handle.GetListOfKeys()
                      if key.GetClassName() == "TNamed"}
    finally:
        handle.Close()
    return efficiency, core, tails, provenance


def read_angular(path):
    """{"eta": AngularModel, "phi": AngularModel} from a v3 model file; {} for a v2 file."""
    import ROOT
    from hist_analysis.python import smeared_gen_angular as sga
    handle = ROOT.TFile.Open(str(path))
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot open {path}")
    try:
        models = {kind: sga.read(handle, kind) for kind in ("eta", "phi")}
    finally:
        handle.Close()
    return {k: v for k, v in models.items() if v is not None}


def derive_model(input_file, output_file, *, sample: str, git_revision: str = "unknown", pt_slices=MODEL_PT_SLICES):
    """Fit every component from one producer output file and write the model file."""
    import ROOT
    from hist_analysis.python import smeared_gen_angular as sga
    handle = ROOT.TFile.Open(str(input_file))
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot open {input_file}")
    try:
        required = ("hRecoInclusiveJetJESPtEta", "hRefSelInclusiveJetPtEtaLabUnflipped", "hGenInclusiveJetPtEtaLabUnflipped")
        hists = {name: handle.Get(name) for name in required}
        missing = [n for n, h in hists.items() if not h]
        if missing:
            raise KeyError(f"{input_file}: missing {missing}")
        mode = handle.Get("jerSmearingMode")
        template = th_arrays(hists["hRecoInclusiveJetJESPtEta"])
        efficiency, eff_quality, _ = fit_efficiency_model(hists["hRefSelInclusiveJetPtEtaLabUnflipped"],
                                                          hists["hGenInclusiveJetPtEtaLabUnflipped"])
        for key in sga.KEYS.values():
            if not handle.Get(key):
                raise KeyError(f"{input_file}: missing {key} (needs processForestSimple from 5331cb9 or later)")
        angular = {}
        for kind in ("eta", "phi"):
            result = sga.derive(handle, kind)
            angular[kind] = dict(result, closure=sga.closure(result["table"], result["model"]))
    finally:
        handle.Close()
    table = core_table(template, pt_slices=pt_slices)
    core, core_quality = fit_core_model(table)
    tails, tail_diagnostics = fit_tail_model(table, core, table["r_edges"])
    closure = response_closure(table, core, tails, table["r_edges"])
    provenance = {
        "sample": sample, "input": Path(input_file).resolve(), "inputMD5": file_md5(input_file),
        "gitRevision": git_revision, "jerSmearingModeOfInput": mode.GetTitle() if mode else "unknown",
        "jetSelection": "efficiency numerator uses jet-ID method 2 (processForestSimple.C:3214-3228); "
                        "template hRecoInclusiveJetJESPtEta uses the runtime method of the input (jetId stem = method 2)",
        "ptSlices": table["pt_slices"], "tailRegions": TAIL_REGIONS, "jesEtaEdges": list(JES_ETA_EDGES),
        "tailFitWindow": f"bins with more than {TAIL_FIT_MIN_FRACTION:g} of the slice's jets",
        "tailFitRelativeErrorFloor": TAIL_FIT_REL_FLOOR, "binAveragingSubsamples": N_SUB,
        "angularInputs": f"{sga.KEYS['eta']}, {sga.KEYS['phi']} (pT weights from {sga.JES_KEY})",
        "angularEtaEdges": list(sga.ANGULAR_ETA_EDGES), "angularTailRegions": sga.ANGULAR_TAIL_REGIONS,
        "angularPtCells": sga.PT_CELLS, "angularCalibrationIterations": sga.N_CALIBRATION,
        "angularCalibrationHistory": {k: v["calibration"] for k, v in angular.items()},
        "angularTailFitMinFraction": sga.ANGULAR_TAIL_MIN_FRACTION,
    }
    write_model(output_file, efficiency, core, tails, provenance, closure, angular=angular)
    return dict(efficiency=efficiency, efficiency_quality=eff_quality, table=table, core=core,
                core_quality=core_quality, tails=tails, tail_diagnostics=tail_diagnostics, closure=closure,
                angular=angular)


# --------------------------------------------------------------------------- command line
# (generator, beam) -> producer output used as input. The pp CP5 sample runs as Pythia with the
# Pb-going JER block (parse_producer_jer); its model is derived from its own output.
SAMPLES = {
    ("embedding", "Pbgoing"): "official_mc_embedding_Pbgoing_jetId.root",
    ("embedding", "pgoing"): "official_mc_embedding_pgoing_jetId.root",
    ("pythia", "Pbgoing"): "official_mc_pythia_Pbgoing_jetId.root",
    ("pythia", "pgoing"): "official_mc_pythia_pgoing_jetId.root",
    ("pythia_cp5", "pp"): "official_mc_pythia_cp5_pp_jetId.root",
}


def model_file_name(generator: str, beam: str) -> str:
    return f"smearedGenModel_{generator}_{beam}.root"


def main(argv=None):
    import argparse
    import subprocess
    repository = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description="Derive smeared-gen detector-model files from producer outputs.")
    parser.add_argument("--input-dir", type=Path,
                        default=repository / "hist_analysis" / "root_files" / "produced_histograms")
    parser.add_argument("--producer-base", type=Path, default=None,
                        help="read the original merged producer outputs under this base "
                             "(<gen>/<dir>/<gen>_<dir>_jetId.root, pythia/cp5tune/HiForestMiniAOD_hist.root) "
                             "instead of --input-dir")
    parser.add_argument("--output-dir", type=Path, default=repository / "aux_files" / "pPb_8160" / "smeared_gen")
    parser.add_argument("--sample", action="append", choices=[f"{g}_{b}" for g, b in SAMPLES],
                        help="sample to derive (repeatable); default: all")
    args = parser.parse_args(argv)
    try:
        revision = subprocess.run(["git", "-C", str(repository), "rev-parse", "--short", "HEAD"],
                                  capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(repository), "status", "--porcelain", "--",
                                "hist_analysis/python/smeared_gen_model.py"],
                               capture_output=True, text=True, check=True).stdout.strip()
        revision += "+uncommitted smeared_gen_model.py" if dirty else ""
    except (OSError, subprocess.CalledProcessError):
        revision = "unknown"
    for (generator, beam), name in SAMPLES.items():
        tag = f"{generator}_{beam}"
        if args.sample and tag not in args.sample:
            continue
        output = args.output_dir / model_file_name(generator, beam)
        if args.producer_base is not None:
            from hist_analysis.python.jes_jer_eta import input_path
            source = input_path(args.producer_base, tag)
        else:
            source = args.input_dir / name
        result = derive_model(source, output, sample=tag, git_revision=revision)
        y5 = np.array([row["yield_model_n5"] for row in result["closure"]])
        y7 = np.array([row["yield_model_n7"] for row in result["closure"]])
        print(f"{tag}: wrote {output}; per-jet folded-yield closure n=5 {y5.min():.4f}-{y5.max():.4f} "
              f"({np.sum(np.abs(y5 - 1) > 0.01)}/{len(y5)} cells off by >1%), "
              f"n=7 {y7.min():.4f}-{y7.max():.4f} ({np.sum(np.abs(y7 - 1) > 0.01)}/{len(y7)})")


if __name__ == "__main__":
    main()
