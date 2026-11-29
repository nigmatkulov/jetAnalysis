"""Jet pseudorapidity resolution and its effect on inclusive eta distributions (02_mc_jet_eta_resolution).

Input: ``hRecoInclusiveJetDeltaEtaRefPtEta`` (and the Delta-phi twin), TH3D filled in
processForestSimple.C ``processRecoJets`` for reco jets that pass the configured jet selection
(jet ID, method 2, in production) and have a forest ref match (refPt > 0), with the event weight:

    x = eta_reco - eta_ref  (160 bins, [-0.4, 0.4])
    y = ref pT              (10, 30, 50, 80, 100, 120, 150, 180, 220, 280, 350, 450, 540, 1010 GeV)
    z = ref eta             (detector frame = lab frame, unflipped; 104 bins of 0.1 in [-5.2, 5.2])

Resolution is a detector property and is shown versus detector eta. Its effect on distributions is
shown in the analysis frame (``frame_map``, the MC conventions of AnalysisContract.h).

The effect is isolated as a pure eta migration of the same matched jets at fixed ref pT:
``fold`` spreads every (Delta-eta bin, ref-eta bin) cell uniformly over ``nsub x nsub`` points
(ref eta uniform in its 0.1 bin, Delta eta uniform in its 0.005 bin), maps the ref point and the
reco point (ref + Delta) to the frame and fills both from the same points. The ratio reco/ref
therefore contains only the eta resolution; the uniform-within-bin assumption is second order in
the slope of the distribution and is checked by the ``nsub`` convergence.

Errors: a point carries the fraction 1/nsub^2 of its cell, with variance sumw2/nsub^2 (the
variance of a random fraction of the cell's jets). Ref and reco share jets: the ratio error is
propagated from the disjoint stay/in/out parts (``migration_ratio``). Everything is deterministic
(no random numbers).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from hist_analysis.python import smeared_gen_model as sgm
from hist_analysis.python.notebook_setup import load_root

ROOT = load_root(batch=True)

DELTA_ETA_KEY = "hRecoInclusiveJetDeltaEtaRefPtEta"
DELTA_PHI_KEY = "hRecoInclusiveJetDeltaPhiRefPtEta"
ETA_SHIFT = 0.465            # analysis_contract::kNominalEtaShift (AnalysisContract.h:10)
EDGE_TOLERANCE = 1e-6
FRAMES = ("cm", "lab", "detector")


# ------------------------------------------------------------------------------------ input
@dataclass
class Residuals:
    """In-range TH3 content as arrays [delta, pt, eta]; flow content recorded separately."""
    key: str
    values: np.ndarray
    sumw2: np.ndarray
    delta_edges: np.ndarray
    pt_edges: np.ndarray
    eta_edges: np.ndarray
    flow: dict = field(default_factory=dict)


def _edges(axis):
    return np.array([axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)])


def load(path, key=DELTA_ETA_KEY) -> Residuals:
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise OSError(f"Cannot open {path}")
    try:
        h = f.Get(key)
        if not h or not h.InheritsFrom("TH3"):
            raise KeyError(f"{path}: missing TH3 {key} (needs processForestSimple from commit 5331cb9 or later)")
        nx, ny, nz = h.GetNbinsX(), h.GetNbinsY(), h.GetNbinsZ()
        ncells = (nx + 2) * (ny + 2) * (nz + 2)
        # ROOT global bin = i + (nx+2) * (j + (ny+2) * k): reshape in (k, j, i) order, then transpose.
        content = np.frombuffer(h.GetArray(), dtype=np.float64, count=ncells).copy()
        sw2 = h.GetSumw2()
        w2_flat = (np.frombuffer(sw2.GetArray(), dtype=np.float64, count=ncells).copy()
                   if sw2.GetSize() == ncells else content.copy())
        full = content.reshape(nz + 2, ny + 2, nx + 2).transpose(2, 1, 0)
        w2 = w2_flat.reshape(nz + 2, ny + 2, nx + 2).transpose(2, 1, 0)
        res = Residuals(key, full[1:-1, 1:-1, 1:-1].copy(), w2[1:-1, 1:-1, 1:-1].copy(),
                        _edges(h.GetXaxis()), _edges(h.GetYaxis()), _edges(h.GetZaxis()))
        total = full.sum()
        res.flow = {
            "total": float(total),
            "in_range": float(res.values.sum()),
            "delta_flow": float(full[0].sum() + full[-1].sum()),
            "pt_underflow": float(full[:, 0].sum()),
            "pt_overflow": float(full[:, -1].sum()),
            "eta_flow": float(full[:, :, 0].sum() + full[:, :, -1].sum()),
        }
        return res
    finally:
        f.Close()


def _index_range(edges, low, high, what):
    """Half-open [low, high) as a slice of bins; low and high must be bin edges."""
    i0 = int(np.argmin(np.abs(edges - low)))
    i1 = int(np.argmin(np.abs(edges - high)))
    if abs(edges[i0] - low) > EDGE_TOLERANCE or abs(edges[i1] - high) > EDGE_TOLERANCE or i1 <= i0:
        raise ValueError(f"{what} interval [{low}, {high}) does not coincide with bin edges {list(np.round(edges, 4))}")
    return slice(i0, i1)


def pt_slice(res: Residuals, pt_range):
    return _index_range(res.pt_edges, *pt_range, what="ref pT")


def eta_slice(res: Residuals, eta_range):
    return _index_range(res.eta_edges, *eta_range, what="ref eta")


# ------------------------------------------------------------------------------------ frames
def frame_map(frame: str, direction: str):
    """eta_detector -> eta in ``frame`` for MC (AnalysisContract.h etaCM/etaLab, isMc = true).

    cm:   Pb-going -(eta + 0.465), p-going eta - 0.465;  lab (flipped): Pb-going -eta, p-going eta;
    detector: identity. pp (CP5): identity in every frame.
    """
    if frame not in FRAMES:
        raise ValueError(f"frame must be one of {FRAMES}")
    if direction not in ("Pbgoing", "pgoing", "pp"):
        raise ValueError("direction must be Pbgoing, pgoing or pp (combined files mix the two maps)")
    if frame == "detector" or direction == "pp":
        return lambda eta: np.asarray(eta, float)
    if frame == "lab":
        return (lambda eta: -np.asarray(eta, float)) if direction == "Pbgoing" else (lambda eta: np.asarray(eta, float))
    if direction == "Pbgoing":
        return lambda eta: -(np.asarray(eta, float) + ETA_SHIFT)
    return lambda eta: np.asarray(eta, float) - ETA_SHIFT


def native_edges(res: Residuals, mapping, low, high):
    """The TH3 ref-eta edges mapped to the frame and kept inside [low, high] (sorted).

    In these edges the ref distribution is exact (no uniform-within-bin assumption); in the CM frame
    they are the 0.1 lattice shifted by 0.465.
    """
    mapped = np.sort(mapping(res.eta_edges))
    mapped = mapped[(mapped >= low - EDGE_TOLERANCE) & (mapped <= high + EDGE_TOLERANCE)]
    return np.round(mapped, 9)


def symmetric_edges(abs_max, width_):
    n = int(round(abs_max / width_))
    if abs(n * width_ - abs_max) > EDGE_TOLERANCE:
        raise ValueError(f"{abs_max} is not a multiple of {width_}")
    return np.round(np.arange(-n, n + 1) * width_, 9)


def detector_window(mapping, det_abs_max):
    """Frame interval corresponding to |eta_det| <= det_abs_max (jet ID truncates beyond, see notebook)."""
    a, b = sorted(np.asarray(mapping(np.array([-det_abs_max, det_abs_max])), float))
    return float(a), float(b)


def selection_check(path, res: Residuals, pt_range, key="hRefSelInclusiveJetPtEtaLabUnflipped"):
    """Compare the TH3 ref-eta projection with the method-2 TH2 (ref pT, ref eta, lab unflipped).

    The TH2 is always filled with jet ID method 2 (processForestSimple.C processRecoJets) and the TH3
    with the configured method, so agreement shows that the TH3 used method 2. The TH3 eta edges are
    computed as -5.2 + 10.4 i / 104, the TH2 ones with a fixed width, so a jet exactly on an edge can
    land in neighbouring bins: compare sums of adjacent TH3 bin pairs (0.2 wide). Returns the largest
    relative difference over pairs with content.
    """
    f = ROOT.TFile.Open(str(path))
    try:
        h = f.Get(key)
        if not h:
            raise KeyError(f"{path}: missing {key}")
        xa, ya = h.GetXaxis(), h.GetYaxis()
        x0, x1 = xa.FindBin(pt_range[0] + EDGE_TOLERANCE), xa.FindBin(pt_range[1] - EDGE_TOLERANCE)
        if abs(xa.GetBinLowEdge(x0) - pt_range[0]) > EDGE_TOLERANCE or abs(xa.GetBinUpEdge(x1) - pt_range[1]) > EDGE_TOLERANCE:
            raise ValueError(f"{key}: pT {pt_range} not on bin edges")
        ps = pt_slice(res, pt_range)
        th3 = res.values[:, ps, :].sum(axis=(0, 1))
        worst = 0.0
        for k in range(0, len(th3) - 1, 2):
            lo, hi = res.eta_edges[k], res.eta_edges[k + 2]
            y0, y1 = ya.FindBin(lo + EDGE_TOLERANCE), ya.FindBin(hi - EDGE_TOLERANCE)
            if abs(ya.GetBinLowEdge(y0) - lo) > 1e-6 or abs(ya.GetBinUpEdge(y1) - hi) > 1e-6:
                continue                     # outside the TH2 eta range
            ref = h.Integral(x0, x1, y0, y1)
            mine = th3[k] + th3[k + 1]
            if ref > 0 or mine > 0:
                worst = max(worst, abs(mine - ref) / max(ref, mine))
        return worst
    finally:
        f.Close()


# ------------------------------------------------------------------------------------ shapes and widths
def delta_distribution(res: Residuals, pt_range, eta_range):
    """(edges, values, errors) of Delta summed over the pT and ref-eta intervals."""
    ps, es = pt_slice(res, pt_range), eta_slice(res, eta_range)
    y = res.values[:, ps, es].sum(axis=(1, 2))
    e = np.sqrt(res.sumw2[:, ps, es].sum(axis=(1, 2)))
    return res.delta_edges, y, e


def effective_entries(values, sumw2):
    s, s2 = float(np.sum(values)), float(np.sum(sumw2))
    return s * s / s2 if s2 > 0 else 0.0


@dataclass
class Width:
    n_eff: float
    mean: float
    rms: float
    core_mean: float = math.nan
    core_sigma: float = math.nan
    core_sigma_error: float = math.nan
    tail_fraction: float = math.nan      # weight fraction with |Delta - core_mean| > 3 core_sigma
    fit_ok: bool = False


def width(edges, y, e, min_effective_entries=100.0) -> Width:
    """Mean, RMS and the Gaussian core within +-2 RMS (smeared_gen_model.fit_gaussian_core)."""
    y, e = np.asarray(y, float), np.asarray(e, float)
    total = y.sum()
    n_eff = effective_entries(y, e * e)
    if total <= 0 or n_eff < min_effective_entries:
        return Width(n_eff, math.nan, math.nan)
    centres = 0.5 * (edges[1:] + edges[:-1])
    mean = float(np.sum(centres * y) / total)
    rms = float(math.sqrt(max(np.sum(y * (centres - mean) ** 2) / total, 0.0)))
    out = Width(n_eff, mean, rms)
    fit = sgm.fit_gaussian_core(edges, y, e)
    if fit is None:
        return out
    out.core_mean, out.core_sigma = float(fit.values[1]), abs(float(fit.values[2]))
    out.core_sigma_error = float(fit.errors[2])
    out.fit_ok = bool(fit.ok)
    outside = np.abs(centres - out.core_mean) > 3.0 * out.core_sigma
    out.tail_fraction = float(y[outside].sum() / total)
    return out


def width_vs_eta(res: Residuals, pt_range, eta_low=-3.0, eta_high=3.0, min_effective_entries=100.0):
    """Width per 0.1 ref-eta bin in [eta_low, eta_high)."""
    es = eta_slice(res, (eta_low, eta_high))
    ps = pt_slice(res, pt_range)
    edges = res.eta_edges[es.start:es.stop + 1]
    rows = []
    for k in range(es.start, es.stop):
        y = res.values[:, ps, k].sum(axis=1)
        e = np.sqrt(res.sumw2[:, ps, k].sum(axis=1))
        rows.append(width(res.delta_edges, y, e, min_effective_entries))
    return edges, rows


def width_vs_pt(res: Residuals, eta_range, pt_low=None, pt_high=None, min_effective_entries=100.0):
    """Width per native ref-pT bin, summed over the ref-eta interval."""
    es = eta_slice(res, eta_range)
    lo = 0 if pt_low is None else pt_slice(res, (pt_low, pt_high)).start
    hi = len(res.pt_edges) - 1 if pt_high is None else pt_slice(res, (pt_low, pt_high)).stop
    rows = []
    for j in range(lo, hi):
        y = res.values[:, j, es].sum(axis=1)
        e = np.sqrt(res.sumw2[:, j, es].sum(axis=1))
        rows.append(width(res.delta_edges, y, e, min_effective_entries))
    return res.pt_edges[lo:hi + 1], rows


# ------------------------------------------------------------------------------------ fold
@dataclass
class Fold:
    """Joint ref/reco distribution in the output binning, flow bins included (index 0 and n+1)."""
    edges: np.ndarray
    joint: np.ndarray            # [ref bin, reco bin], (n+2, n+2)
    joint_var: np.ndarray
    acceptance: dict = field(default_factory=dict)

    @property
    def ref(self):
        return self.joint.sum(axis=1)

    @property
    def reco(self):
        return self.joint.sum(axis=0)

    @property
    def ref_var(self):
        return self.joint_var.sum(axis=1)

    @property
    def reco_var(self):
        return self.joint_var.sum(axis=0)


def _sub_points(edges, nsub):
    """Mid-points of nsub equal sub-intervals of every bin, shape (nbins, nsub)."""
    lo, width_ = edges[:-1], np.diff(edges)
    return lo[:, None] + width_[:, None] * (np.arange(nsub) + 0.5)[None, :] / nsub


def fold(res: Residuals, pt_range, mapping, out_edges, nsub=10, acceptances=(1.9, 2.5)):
    """Ref and reco eta distributions of the same matched jets in the output frame and binning."""
    out_edges = np.asarray(out_edges, float)
    n = len(out_edges) - 1
    ps = pt_slice(res, pt_range)
    cells = res.values[:, ps, :].sum(axis=1)          # [delta, eta]
    cells_w2 = res.sumw2[:, ps, :].sum(axis=1)
    keep = cells != 0
    d_idx, k_idx = np.nonzero(keep)
    if d_idx.size == 0:
        raise ValueError(f"no entries for pT {pt_range}")
    eta_sub = _sub_points(res.eta_edges, nsub)[k_idx]            # (cells, nsub)
    delta_sub = _sub_points(res.delta_edges, nsub)[d_idx]        # (cells, nsub)
    ref_eta = np.repeat(eta_sub[:, :, None], nsub, axis=2)       # (cells, s, t)
    reco_eta = eta_sub[:, :, None] + delta_sub[:, None, :]
    weight = np.broadcast_to((cells[keep] / nsub ** 2)[:, None, None], ref_eta.shape).ravel()
    var = np.broadcast_to((cells_w2[keep] / nsub ** 2)[:, None, None], ref_eta.shape).ravel()
    ref_f = mapping(ref_eta.ravel())
    reco_f = mapping(reco_eta.ravel())
    # np.digitize: 0 = underflow, n + 1 = overflow, bins half-open [low, high)
    i_ref = np.digitize(ref_f, out_edges)
    i_reco = np.digitize(reco_f, out_edges)
    # Quadrature points must not sit on an output edge: there floating-point rounding alone would
    # decide the bin (e.g. NSUB = 10 in the CM frame puts every point on the 0.01 grid, so points
    # land exactly on symmetric 0.1 edges and the F/B alternates by +-10%).
    for name, x, idx in (("ref", ref_f, i_ref), ("reco", reco_f, i_reco)):
        lo = out_edges[np.clip(idx - 1, 0, n)]
        hi = out_edges[np.clip(idx, 0, n)]
        gap = np.minimum(np.abs(x - lo), np.abs(hi - x))
        if np.any(gap < 1e-9):
            raise ValueError(f"{name} quadrature points coincide with output edges for nsub={nsub}; "
                             "choose another nsub (20 and 40 are safe for the 0.465 CM shift)")
    flat = i_ref * (n + 2) + i_reco
    joint = np.bincount(flat, weights=weight, minlength=(n + 2) ** 2).reshape(n + 2, n + 2)
    joint_var = np.bincount(flat, weights=var, minlength=(n + 2) ** 2).reshape(n + 2, n + 2)
    acceptance = {}
    for a in acceptances:
        in_ref, in_reco = np.abs(ref_f) <= a, np.abs(reco_f) <= a      # producer cut is inclusive
        acceptance[a] = {
            "ref_in": float(weight[in_ref].sum()),
            "reco_in": float(weight[in_reco].sum()),
            "migrated_in": float(weight[in_reco & ~in_ref].sum()),     # reco inside, ref outside
            "migrated_out": float(weight[in_ref & ~in_reco].sum()),    # ref inside, reco outside
        }
    return Fold(out_edges, joint, joint_var, acceptance)


def _effective(values, variances):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(variances > 0, values ** 2 / variances, 0.0)


def migration_ratio(fd: Fold, min_effective_entries=0.0):
    """reco/ref per output bin with errors from the disjoint stay (S), in (I) and out (O) parts.

    Bins whose ref or reco side has fewer effective entries than ``min_effective_entries`` are NaN.
    """
    inner = slice(1, len(fd.edges))
    s = np.diag(fd.joint)[inner]
    vs = np.diag(fd.joint_var)[inner]
    col, colv = fd.reco[inner], fd.reco_var[inner]
    row, rowv = fd.ref[inner], fd.ref_var[inner]
    i, vi = col - s, colv - vs
    o, vo = row - s, rowv - vs
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(row > 0, col / row, np.nan)
        dr_ds = (o - i) / row ** 2
        dr_di = 1.0 / row
        dr_do = -col / row ** 2
        err = np.sqrt(dr_ds ** 2 * vs + dr_di ** 2 * np.clip(vi, 0, None) + dr_do ** 2 * np.clip(vo, 0, None))
    if min_effective_entries > 0:
        low = (_effective(row, rowv) < min_effective_entries) | (_effective(col, colv) < min_effective_entries)
        r, err = np.where(low, np.nan, r), np.where(low, np.nan, err)
    return r, err


def purity_stability(fd: Fold, min_effective_entries=0.0):
    """purity_j = M_jj / sum_i M_ij, stability_i = M_ii / sum_j M_ij (flow bins in the sums).

    Bins whose denominator has fewer effective entries than ``min_effective_entries`` are NaN.
    """
    inner = slice(1, len(fd.edges))
    s = np.diag(fd.joint)[inner]
    reco, ref = fd.reco[inner], fd.ref[inner]
    with np.errstate(divide="ignore", invalid="ignore"):
        purity = np.where(reco > 0, s / reco, np.nan)
        stability = np.where(ref > 0, s / ref, np.nan)
    if min_effective_entries > 0:
        purity = np.where(_effective(reco, fd.reco_var[inner]) < min_effective_entries, np.nan, purity)
        stability = np.where(_effective(ref, fd.ref_var[inner]) < min_effective_entries, np.nan, stability)
    return purity, stability


def forward_backward(edges, values, variances):
    """N(+|eta|)/N(-|eta|) for symmetric edges with 0 as an edge; independent-hemisphere errors."""
    edges = np.asarray(edges, float)
    n = len(edges) - 1
    half = n // 2
    if n % 2 or abs(edges[half]) > EDGE_TOLERANCE or not np.allclose(edges, -edges[::-1], atol=1e-9):
        raise ValueError("forward/backward needs symmetric eta edges with 0 as an edge")
    fwd, bwd = values[half:], values[:half][::-1]
    fv, bv = variances[half:], variances[:half][::-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where((fwd > 0) & (bwd > 0), fwd / bwd, np.nan)
        e = r * np.sqrt(fv / fwd ** 2 + bv / bwd ** 2)
    return edges[half:], r, e


def to_th1(name, title, edges, values, variances):
    """Detached TH1D (flow bins taken from length n+2 arrays when given)."""
    from array import array
    edges = np.asarray(edges, float)
    n = len(edges) - 1
    h = ROOT.TH1D(name, title, n, array("d", edges))
    h.SetDirectory(0)
    h.Sumw2()
    values, variances = np.asarray(values, float), np.asarray(variances, float)
    offset = 0 if len(values) == n + 2 else 1
    for b in range(len(values)):
        h.SetBinContent(b + offset, values[b])
        h.SetBinError(b + offset, math.sqrt(max(variances[b], 0.0)))
    return h
