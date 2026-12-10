"""Generated-shape regularization truth: eta_CM reweighting of a gen (pT_ave, eta_CM) distribution.

User decisions (Grigory, 2026-12-10; plan ``review/Claude_closure_revisit_plan.md`` section J2):

* The regularization truth must not be the generator that built the response (official embedding/PYTHIA are
  CUEP8M1-based). Besides standalone CP5, a reweighted gen distribution is used as a *test* truth, with
  ``weight = gaus(mean=-1, width=1) + gaus(mean=1.5, width=0.5)``.
* Convention confirmed by the user: two ROOT ``gaus`` functions, each with peak amplitude 1
  (``[0]*exp(-0.5*((x-[1])/[2])**2)``, not unit-area), as a function of dijet eta_CM, renormalised in each pT_ave
  interval so that only the eta shape changes (the pT_ave spectrum is unchanged).

Implementation choices (adversarial critique of the Step 4 plan, 2026-12-10):

* The weight of a fine (0.1) eta_CM cell is the *average* of w(eta) over the cell (Gauss-Legendre quadrature, the
  distribution inside the cell taken as flat), not w at the cell centre: w varies by up to ~20 % across a 0.1 cell
  near the narrow Gaussian (d ln w / d eta = -(eta - 1.5) / 0.25).
* Renormalisation per pT_ave interval uses a reference yield (the gen truth that is reweighted), so that
  sum_eta y * w = sum_eta y in every interval. Native pT bins outside the given intervals are renormalised one by one.
* Only the truth categories passed to ``weight_function`` are reweighted (default: category 2 = selected fiducial gen
  pair, the unfolded observable; the same convention as ``mc_closure.ratio_function`` for the CP5/CUEP8M1 truths).
  Category-1 truth (gen pair failing the selection) keeps weight 1. This is a stated choice, not a documented
  analysis convention.

Also provided: the producer's ``DO_MIXED_PRIOR`` weight (``processForestSimple.C:102-111, 3283-3290``), a ratio of
two unit-area Gaussians to the nominal Gaussian N(0, 0.9), equal mixture; the histogram title at
``processForestSimple.C:1779`` quotes means -0.5/+0.7, inconsistent with the constants (-0.2/+0.5) actually used.

The free-column helpers build regularization pseudo-data of the model form y = K t' + b (``folded_pseudo_data``): t'
is the reweighted truth summed over the members of each free column (equivalently prior x yield-weighted mean of the
fine-cell weights), folded with the nominal kernel; the MC-fixed background b is unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# (amplitude, mean, sigma) of ROOT 'gaus' components; user's example (2026-12-10)
USER_COMPONENTS = ((1.0, -1.0, 1.0), (1.0, 1.5, 0.5))
# producer DO_MIXED_PRIOR constants (processForestSimple.C:106-111): nominal N(0, 0.9); targets
# (fraction, mean, sigma) = (0.5, -0.2, 1.2 * 0.9), (0.5, 0.5, 0.8 * 0.9)
PRODUCER_NOMINAL = (0.0, 0.9)
PRODUCER_TARGETS = ((0.5, -0.2, 1.2 * 0.9), (0.5, 0.5, 0.8 * 0.9))
N_GAUSS_LEGENDRE = 5


# --------------------------------------------------------------------------------------------------
# Weight functions of eta


def gaus(x, amplitude, mean, sigma):
    """ROOT TF1 'gaus': amplitude * exp(-0.5 * ((x - mean) / sigma)^2) (peak value = amplitude)."""
    x = np.asarray(x, float)
    return amplitude * np.exp(-0.5 * ((x - mean) / sigma) ** 2)


def gaussian_sum(x, components=USER_COMPONENTS):
    """Sum of ROOT 'gaus' components (the user's form, mode 'sum')."""
    return sum(gaus(x, *c) for c in components)


def producer_ratio(x, targets=PRODUCER_TARGETS, nominal=PRODUCER_NOMINAL):
    """Producer DO_MIXED_PRIOR weight: sum_i f_i N(x; mu_i, s_i) / N(x; mu_0, s_0) (unit-area Gaussians)."""
    x = np.asarray(x, float)
    m0, s0 = nominal
    p0 = (x - m0) / s0
    out = np.zeros_like(x)
    for f, m, s in targets:
        p = (x - m) / s
        out = out + f * (s0 / s) * np.exp(0.5 * (p0 ** 2 - p ** 2))
    return out


def make_weight(mode="sum", components=None):
    """w(eta) callable. ``mode``: 'sum' (ROOT gaus components, default USER_COMPONENTS) or 'ratio_to_nominal'
    (producer form; ``components`` = targets (fraction, mean, sigma), default PRODUCER_TARGETS)."""
    if mode == "sum":
        comp = USER_COMPONENTS if components is None else tuple(components)
        return lambda x: gaussian_sum(x, comp)
    if mode == "ratio_to_nominal":
        comp = PRODUCER_TARGETS if components is None else tuple(components)
        return lambda x: producer_ratio(x, comp)
    raise ValueError("mode must be 'sum' or 'ratio_to_nominal'")


# --------------------------------------------------------------------------------------------------
# Cell averages


def cell_average(fn, edges, n_points=N_GAUSS_LEGENDRE):
    """Average of fn over every cell [edges[i], edges[i+1]] by Gauss-Legendre quadrature (n_points per cell).

    Exact for polynomials of degree <= 2 n_points - 1; for the Gaussians above with 0.1 cells and 5 points the
    error is far below 1e-9 (unit test).
    """
    e = np.asarray(edges, float)
    if e.ndim != 1 or len(e) < 2 or np.any(np.diff(e) <= 0):
        raise ValueError("edges must be strictly increasing, at least two values")
    x, wq = np.polynomial.legendre.leggauss(n_points)
    lo, hi = e[:-1, None], e[1:, None]
    pts = 0.5 * (hi - lo) * x[None, :] + 0.5 * (hi + lo)
    return (fn(pts) * wq[None, :]).sum(1) / 2.0


def cell_average_with_flow(fn, edges, n_points=N_GAUSS_LEGENDRE):
    """``cell_average`` in ROOT bin numbering (index 0 underflow, len(edges) overflow). Flow bins get the average
    over a pseudo-cell of the neighbouring bin's width outside the axis (as ``mc_closure._centres`` places them)."""
    e = np.asarray(edges, float)
    ext = np.concatenate([[e[0] - (e[1] - e[0])], e, [e[-1] + (e[-1] - e[-2])]])
    return cell_average(fn, ext, n_points)


# --------------------------------------------------------------------------------------------------
# Per-interval renormalisation


def interval_groups(pt_edges, intervals):
    """Group index per native pT bin in ROOT numbering (len(pt_edges) + 1 entries).

    Native bins whose centre lies in interval [lo, hi) share the group of that interval; every other native bin
    (flow included) is its own group. An interval edge that falls inside a native bin raises.
    """
    pe = np.asarray(pt_edges, float)
    n = len(pe) + 1
    group = -np.ones(n, dtype=np.int64)
    centres = np.concatenate([[pe[0] - 1.0], 0.5 * (pe[1:] + pe[:-1]), [pe[-1] + 1.0]])
    for g, (lo, hi) in enumerate(intervals):
        for edge in (lo, hi):
            if not np.any(np.isclose(pe, edge)) and pe[0] < edge < pe[-1]:
                raise ValueError(f"interval edge {edge:g} is not a native pT edge")
        sel = (centres >= lo) & (centres < hi)
        sel[0] = sel[-1] = False
        group[sel] = g
    nxt = len(intervals)
    for i in range(n):
        if group[i] < 0:
            group[i] = nxt
            nxt += 1
    return group


def renormalised_table(eta_weights, reference, groups):
    """Weight table (n_pt, n_eta) = eta_weights[j] * c_g, with c_g chosen so that sum y * w = sum y over every
    group g of native pT bins (``interval_groups``). ``reference`` is the yield y (n_pt, n_eta), ROOT numbering.

    Groups without reference yield keep c = 1. Returns (table, c per group).
    """
    y = np.asarray(reference, float)
    w = np.asarray(eta_weights, float)
    if y.shape[1] != len(w) or y.shape[0] != len(groups):
        raise ValueError(f"reference shape {y.shape} does not match ({len(groups)}, {len(w)})")
    num = np.bincount(groups, y.sum(1))
    den = np.bincount(groups, (y * w[None, :]).sum(1))
    c = np.divide(num, den, out=np.ones_like(num), where=den > 0)
    return w[None, :] * c[groups][:, None], c


# --------------------------------------------------------------------------------------------------
# Weight functions for mc_closure.reweight_family / closure_region.reweight and TH2 reweighting


@dataclass
class GenReweight:
    """Renormalised (pT, eta) weight table on the native binning, ROOT numbering (flow included)."""

    table: np.ndarray             # (len(pt_edges) + 1, len(eta_edges) + 1)
    pt_edges: np.ndarray
    eta_edges: np.ndarray
    eta_weights: np.ndarray       # cell-averaged w(eta) before renormalisation, ROOT numbering
    norm: np.ndarray              # renormalisation constant per group
    groups: np.ndarray            # group per native pT bin

    def weight_function(self, categories=(2,)):
        """fn(pt, eta, cat) as used by ``mc_closure.reweight_family``: bin coordinates are given as cell centres
        (``mc_closure._centres``) and looked up with ``np.digitize``; truth categories not in ``categories`` get 1."""
        pe, ee, tab = self.pt_edges, self.eta_edges, self.table

        def fn(pt, eta, cat):
            i, j = np.digitize(pt, pe), np.digitize(eta, ee)
            return np.where(np.isin(cat, categories), tab[i, j], 1.0)

        return fn

    def apply(self, values):
        """Reweighted dense (pT, eta) array (same native binning, ROOT numbering), e.g. a gen TH2 content."""
        v = np.asarray(values, float)
        if v.shape != self.table.shape:
            raise ValueError(f"shape {v.shape} != weight table {self.table.shape}")
        return v * self.table


def build(reference, pt_edges, eta_edges, intervals, *, mode="sum", components=None, n_points=N_GAUSS_LEGENDRE):
    """Renormalised Gaussian-mixture weights for one reference gen yield (dense (pT, eta), ROOT numbering).

    ``intervals``: pT_ave intervals [lo, hi) inside which the yield is preserved (e.g. the reported intervals plus
    (40, 50)); other native bins are renormalised individually.
    """
    pe, ee = np.asarray(pt_edges, float), np.asarray(eta_edges, float)
    wj = cell_average_with_flow(make_weight(mode, components), ee, n_points)
    g = interval_groups(pe, intervals)
    table, c = renormalised_table(wj, reference, g)
    return GenReweight(table, pe, ee, wj, c, g)


# --------------------------------------------------------------------------------------------------
# Free columns: regularization pseudo-data of the model form y = K t' + b


def free_column_truth(model, layout_truth):
    """Truth of ``model``'s free columns (``closure_step2.Step2Model.groups``) from a (reweighted) layout truth
    vector: t'_c = sum_{j in c} t_j. With the nominal layout truth this is ``model.prior``."""
    t = np.asarray(layout_truth, float)
    return np.array([t[js].sum() for _, _, js in model.groups])


def column_weights(model, layout_truth):
    """Yield-weighted mean weight of every free column, t'_c / prior_c (1 for empty columns)."""
    tp = free_column_truth(model, layout_truth)
    return np.divide(tp, model.prior, out=np.ones_like(tp), where=model.prior > 0)


def folded_pseudo_data(model, t_free):
    """y = K t' + b on ``model``'s rows (MC scale): nominal kernel, MC-fixed background unchanged."""
    return model.kernel @ np.asarray(t_free, float) + model.background


def model_error(y_pairwise, y_folded, sumw2=None):
    """Difference between pair-by-pair reweighted pseudo-data and its K t' + b form, per row.

    Returns dict(rel_rms, rel_max) over rows with y_folded > 0 and, with ``sumw2`` (MC Sumw2 of the rows),
    the rms of the difference in units of the MC statistical error (pull_rms) over rows with sumw2 > 0.
    """
    a, b = np.asarray(y_pairwise, float), np.asarray(y_folded, float)
    ok = b > 0
    rel = (a[ok] - b[ok]) / b[ok]
    out = dict(rel_rms=float(np.sqrt(np.mean(rel ** 2))) if ok.any() else np.nan,
               rel_max=float(np.max(np.abs(rel))) if ok.any() else np.nan)
    if sumw2 is not None:
        s = np.asarray(sumw2, float)
        k = s > 0
        out["pull_rms"] = float(np.sqrt(np.mean((a[k] - b[k]) ** 2 / s[k]))) if k.any() else np.nan
    return out
