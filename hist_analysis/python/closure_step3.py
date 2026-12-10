"""Closure revisit, Step 3: regularisation (number of D'Agostini iterations) for Options A and B.

Plan: ``review/Claude_closure_revisit_plan.md`` sections G and G2 (critique resolution). All models live on the
Step 2 extended layout (``closure_step2``):

- ``A_strict``  (outside text's Option A): free = kept reported cells only; every low column (gen < 40, gen 40-50
  fiducial and failing) is background. Nominal fake model ``purity``; ``fixed`` as cross-check.
- ``A_step04``  : Step 04 layout, one free eta-integrated fiducial 40-50 column.
- ``B_G4``      : Step 2 default (fiducial 40-50 in 4 eta groups, failing 40-50 and gen < 40 free).
- ``B_tie``     : as B_G4, but each fiducial 40-50 eta cell is merged with the kept 50-60 cell of the same gen eta
  into one free column (MC ratio fixed inside the column). Fiducial 40-50 cells whose 50-60 partner is masked form
  one eta-integrated free column. The 40-50 result of this model is MC-fixed relative to 50-60, not measured.

Quantities (per reported pT_ave interval I, on the kept reported cells):
- normalised eta shape s_j = u_j / sum_{j in I} u_j (the physics output), its bias against the scenario truth;
- total spread of s from paired replicas (each Poisson data-like toy unfolded with its own response replica, so
  the spread contains data and MC response statistics), plus the two components separately;
- figures of merit: chi2/ndf = b^T V^+ b / (n - 1) with V the paired covariance of s (rank n - 1 by construction,
  Moore-Penrose pseudo-inverse) and the relative MSE sum_j (b_j^2 + V_jj) / sum_j s_j^2;
- interval integrals (diagnostic) and a forward/backward ratio of the shape (regularisation diagnostic only; the
  reported F/B uncertainty keeps the independent-error prescription of ``forward_backward.py``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from hist_analysis.python import closure_step2 as S2
from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

MODELS = ("A_strict", "A_step04", "B_G4", "B_tie")
NOMINAL_FAKE = {"A_strict": "purity", "A_step04": "purity", "B_G4": "fixed", "B_tie": "fixed"}
K_GRID = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 30, 50, 100)   # user 2026-12-10: nothing above 100
LOW_KINDS = ("fid4050", "fail4050", "underflow")


# --------------------------------------------------------------------------------------------------
# Column definitions


def column_groups(name: str, lay: RB.ExtendedLayout, keep):
    """Free-column definition (kind, label, [layout columns]) of one Step 3 model."""
    if name == "B_G4":
        return S2.column_groups(lay, keep, eta_groups=4)
    if name == "A_step04":
        return S2.column_groups(lay, keep, eta_groups=1, free_fail=False, free_underflow=False)
    if name == "A_strict":
        return [g for g in S2.column_groups(lay, keep, eta_groups=1, free_fail=False, free_underflow=False)
                if g[0] == "reported"]
    if name == "B_tie":
        return tie_groups(lay, keep)
    raise ValueError(f"unknown model {name!r}")


def tie_groups(lay: RB.ExtendedLayout, keep):
    """B_tie: kept 50-60 cell (eta j) + fiducial 40-50 cell (eta j) in one column ('tied'); orphans merged."""
    lab, n = lay.column_labels, lay.n_eta
    keep = np.asarray(keep, bool)
    fid = [j for j, c in enumerate(lab) if c.startswith(S2.LOW_FID_PREFIX)]
    if len(fid) != n:
        raise ValueError(f"expected {n} fiducial gen 40-50 columns, found {len(fid)}")
    out, orphans = [], []
    for j in np.nonzero(keep)[0]:
        if j < n:                                     # first reported interval (50-60): reported cell j = eta j
            out.append(("tied", lab[j], [int(j), int(fid[j])]))
        else:
            out.append(("reported", lab[j], [int(j)]))
    orphans = [int(fid[e]) for e in range(n) if not keep[e]]
    if orphans:
        out.append(("fid4050", "gen 40-50 selected, eta of masked 50-60 cells", orphans))
    out.append(("fail4050", "gen 40-50 failing selection", [lab.index(S2.FAIL_4050_LABEL)]))
    out.append(("underflow", "gen <40 (underflow)", [lab.index(S2.UNDERFLOW_LABEL)]))
    return out


def build(name: str, lay: RB.ExtendedLayout, keep) -> S2.Step2Model:
    return S2.build_model(lay, keep, column_groups(name, lay, keep))


def reported_map(model: S2.Step2Model, lay: RB.ExtendedLayout):
    """(column index, fraction) for every kept reported cell, in model.kept order.

    A 'tied' column is split with the MC truth fraction of its 50-60 member (training truth of ``lay``).
    """
    t = lay.truth[0]
    col, frac = [], []
    lookup = {}
    for c, (kind, _, js) in enumerate(model.groups):
        if kind in ("reported", "tied"):
            lookup[js[0]] = (c, t[js[0]] / t[js].sum() if kind == "tied" else 1.0)
    for j in model.kept:
        c, f = lookup[int(j)]
        col.append(c)
        frac.append(f)
    return np.array(col), np.array(frac)


def reported_values(model, rmap, est):
    """Kept reported cell values from free-column estimates (last axis = free columns)."""
    col, frac = rmap
    return np.asarray(est)[..., col] * frac


def interval_index(model: S2.Step2Model, edges):
    """{'a-b': positions in model.kept (reported-cell order)}."""
    which = model.kept // model.n_eta
    return {f"{a:g}-{b:g}": np.nonzero(which == i)[0] for i, (a, b) in enumerate(zip(edges[:-1], edges[1:]))}


def fb_pairs(model: S2.Step2Model, cells):
    """Pairs (forward position, backward position) within one interval: eta bin e and its mirror n - 1 - e."""
    eta = model.kept[cells] % model.n_eta
    pos = {int(e): int(p) for e, p in zip(eta, cells)}
    n = model.n_eta
    return [(pos[e], pos[n - 1 - e]) for e in sorted(pos) if e >= n // 2 and (n - 1 - e) in pos]


# --------------------------------------------------------------------------------------------------
# Unfolding on the k grid


def unfold_grid(model, y, fake_model, k_grid=K_GRID, prior=None):
    """Estimates at the k grid, shape (len(k_grid), n_free)."""
    est, _, _ = S2.unfold(model, y, max(k_grid), fake_model, prior=prior)
    return est[np.asarray(k_grid) - 1]


def low_prior(model, factor):
    """Prior with the free low columns (fid4050, fail4050, underflow) scaled by ``factor``."""
    p = model.prior.copy()
    p[np.isin(model.kind, LOW_KINDS)] *= factor
    return p


def toy(y, weights, rng):
    """Data-like Poisson toy: w * Poisson(y / w) per row (trigger-stream weights)."""
    return weights * rng.poisson(np.maximum(y, 0) / weights)


@dataclass
class Spread:
    """Unfolded kept reported cells (n_pairs, len(k_grid), n_kept) for the three variance estimates."""
    total: np.ndarray      # toy i unfolded with replica i
    response: np.ndarray   # nominal y unfolded with replica i
    data: np.ndarray       # toy i unfolded with the nominal model


def paired_spread(name, fam, edges, keep, fake_model, weights, n, seed_replicas, seed_toys, k_grid=K_GRID):
    """Paired replica/toy spread for one model; the same seeds give the same replicas and toys for every model."""
    lay = RB.extended_flatten(fam, edges)
    nominal = build(name, lay, keep)
    rmap = reported_map(nominal, lay)
    rng_r, rng_t = np.random.default_rng(seed_replicas), np.random.default_rng(seed_toys)
    tot, resp, dat = [], [], []
    for _ in range(n):
        rl = RB.extended_flatten(MC.replica_family(fam, rng_r), edges)
        rm = build(name, rl, keep)
        rrmap = reported_map(rm, rl)
        yt = toy(nominal.measured, weights, rng_t)
        tot.append(reported_values(rm, rrmap, unfold_grid(rm, yt, fake_model, k_grid)))
        resp.append(reported_values(rm, rrmap, unfold_grid(rm, nominal.measured, fake_model, k_grid)))
        dat.append(reported_values(nominal, rmap, unfold_grid(nominal, yt, fake_model, k_grid)))
    return Spread(np.array(tot), np.array(resp), np.array(dat))


# --------------------------------------------------------------------------------------------------
# Metrics


def shape(values, cells):
    v = np.asarray(values)[..., cells]
    return v / v.sum(axis=-1, keepdims=True)


def shape_metrics(u, t, samples, cells, pairs=()):
    """Bias metrics of one interval at one k.

    ``u``: unfolded kept cells, ``t``: true kept cells, ``samples``: (n, n_kept) paired spread at this k.
    Returns chi2/ndf, relative MSE, max |b|/sigma, integral bias and the mean |F/B bias| (diagnostic).
    """
    s_u, s_t = shape(u, cells), shape(t, cells)
    b = s_u - s_t
    S = shape(samples, cells)
    V = np.cov(S, rowvar=False)
    ndf = len(cells) - 1
    # Hartlap et al. 2007 (A&A 464, 399): the inverse of a covariance estimated from N samples is biased high by
    # (N - 1) / (N - p - 2) for p dimensions; the factor below removes it (validation F1). p = ndf (shape has one
    # constraint).
    n_s = S.shape[0]
    hartlap = (n_s - ndf - 2) / (n_s - 1)
    if hartlap <= 0:
        raise ValueError(f"{n_s} samples are too few for a {ndf}-dimensional shape covariance")
    chi2 = hartlap * float(b @ np.linalg.pinv(V, rcond=1e-10, hermitian=True) @ b) / max(ndf, 1)
    var = np.diag(V)
    mse = float((b ** 2 + var).sum() / (s_t ** 2).sum())
    pull = float(np.max(np.abs(b) / np.sqrt(np.where(var > 0, var, np.inf))))
    integral = float(np.asarray(u)[cells].sum() / np.asarray(t)[cells].sum() - 1)
    fb = np.nan
    if pairs:
        uu, tt = np.asarray(u), np.asarray(t)
        fb = float(np.mean([abs(uu[f] / uu[bk] / (tt[f] / tt[bk]) - 1) for f, bk in pairs]))
    return dict(chi2_ndf=chi2, mse_rel=mse, max_pull=pull, integral_bias=integral, fb_bias=fb,
                sigma_shape_rel=float(np.sqrt(var.sum() / (s_t ** 2).sum())))


# --------------------------------------------------------------------------------------------------
# Data-driven truth reweighting (acceptance scenario, plan G2 item 2)


def data_equivalent_reco(fam: RB.Family, data_paths: dict, key=f"hRecoDijetPtEtaCM_{RB.CUT}", low_reco=(40.0, 50.0),
                         window=RB.FIDUCIAL_ETA):
    """Native (pT, eta) data reco array (flow included) stitched by trigger stream and normalised per stream to
    the MC measured yield in the stream's range (same rule as ``mc_closure.stream_weights``), with its variance.

    Returns (data_equivalent, variance, mc_measured, pt_edges, eta_edges); cells outside the streams are 0.
    """
    import ROOT
    mc = fam.measured.w
    pe, ee = np.asarray(fam.measured.xedges, float), np.asarray(fam.measured.yedges, float)
    out, var = np.zeros_like(mc), np.zeros_like(mc)
    pc = 0.5 * (pe[1:] + pe[:-1])
    ec = 0.5 * (ee[1:] + ee[:-1])
    in_eta = np.zeros(len(ee) + 1, bool)
    in_eta[1:-1] = (ec > window[0]) & (ec < window[1])
    for s, lo, hi in MC.TRIGGER_STREAMS:
        f = ROOT.TFile.Open(str(data_paths[s]), "READ")
        try:
            h = f.Get(key)
            if not h:
                raise KeyError(f"{data_paths[s]}: missing {key}")
            d = np.array([[h.GetBinContent(i, j) for j in range(len(ee) + 1)] for i in range(len(pe) + 1)])
        finally:
            f.Close()
        lo_pt = low_reco[0] if s == "MinimumBias" else lo
        in_pt = np.zeros(len(pe) + 1, bool)
        in_pt[1:-1] = (pc > lo_pt) & (pc < hi)
        sel = np.outer(in_pt, in_eta)
        scale = mc[sel].sum() / d[sel].sum()
        out[sel] = d[sel] * scale
        var[sel] = d[sel] * scale ** 2
    return out, var, mc, pe, ee


def smooth_ratio_function(data_eq, var, mc, pt_edges, eta_edges, *, mc_var=None, window=RB.FIDUCIAL_ETA, order=2,
                          pt_min=40.0):
    # pt_min=40 keeps the native reco 40-50 bin (pairs at 45-50 GeV after the selection), so the fitted ratio carries
    # the data/MC eta slope down to the lowest measured reco bin (validation F2, review/Claude_step3_validation.md).
    """w(pT, eta, cat): smoothed data/MC reco ratio, applied at gen coordinates to every category.

    Per 0.1 eta bin inside the window: weighted polynomial fit (``order``) of ln(ratio) in ln pT over the measured
    cells, weights 1 / var(ln ratio) = 1 / (var_data / d^2 + var_MC / m^2); the MC term is included when ``mc_var``
    (MC Sumw2) is given (user request 2026-12-09: account for the statistics of each orientation, data and MC).
    Outside the fitted pT range the fit is held at its end values; gen eta outside the window uses the nearest window
    bin. Renormalise the reweighting (truth total kept) when using it.
    """
    return joint_smooth_ratio_function([(data_eq, var, mc, mc_var)], pt_edges, eta_edges, window=window, order=order,
                                       pt_min=pt_min)


def joint_smooth_ratio_function(inputs, pt_edges, eta_edges, *, window=RB.FIDUCIAL_ETA, order=2, pt_min=40.0):
    """One smoothed data/MC reco ratio fitted to several orientations at once.

    ``inputs``: list of (data_equivalent, data variance, MC measured, MC Sumw2 or None), one per orientation, all on
    the same native (pT, eta_CM) binning (``data_equivalent_reco``; each orientation's data are normalised per
    trigger stream to its own MC, and both MCs share one cross-section scale). The cells of all orientations enter
    one weighted fit per 0.1 eta bin with their own 1 / var(ln ratio), so each orientation pulls in proportion to
    its data and MC statistics. With one input this is ``smooth_ratio_function``.
    """
    pe, ee = np.asarray(pt_edges, float), np.asarray(eta_edges, float)
    pc, ec = 0.5 * (pe[1:] + pe[:-1]), 0.5 * (ee[1:] + ee[:-1])
    eta_bins = [j for j in range(len(ec)) if window[0] < ec[j] < window[1]]
    coef, lo_hi = {}, {}
    for j in eta_bins:
        xs, ys, ws = [], [], []
        for data_eq, var, mc, mc_var in inputs:
            d, m, v = data_eq[1:-1, j + 1], mc[1:-1, j + 1], var[1:-1, j + 1]
            ok = (d > 0) & (m > 0) & (v > 0) & (pc > pt_min)
            rel2 = v[ok] / d[ok] ** 2
            if mc_var is not None:
                rel2 = rel2 + mc_var[1:-1, j + 1][ok] / m[ok] ** 2
            xs.append(np.log(pc[ok]))
            ys.append(np.log(d[ok] / m[ok]))
            ws.append(1.0 / np.sqrt(rel2))           # polyfit weight = 1 / sigma(ln ratio)
        x, yv, w = np.concatenate(xs), np.concatenate(ys), np.concatenate(ws)
        coef[j] = np.polyfit(x, yv, order, w=w)
        lo_hi[j] = (x.min(), x.max())
    first, last = eta_bins[0], eta_bins[-1]

    def fn(pt, eta, cat):
        pt, eta = np.asarray(pt, float), np.asarray(eta, float)
        j = np.clip(np.searchsorted(ee, eta, side="right") - 1, first, last)
        out = np.empty(pt.shape)
        for jj in np.unique(j):
            sel = j == jj
            lo, hi = lo_hi[jj]
            x = np.clip(np.log(np.maximum(pt[sel], 1e-3)), lo, hi)
            out[sel] = np.exp(np.polyval(coef[jj], x))
        return out

    return fn


def binned_pt_ratio_function(inputs, pt_edges, eta_edges, report_edges, *, window=RB.FIDUCIAL_ETA, low=(40.0, 50.0)):
    """Nominal data-driven weight (user decision 2026-12-09): one data/MC ratio per reported pT_ave bin, integrated
    over eta_CM inside the window (eta migrations are negligible, so the response depends on the MC pT_ave spectrum,
    not on its eta shape; the low-pT eta shape is covered by the tilt systematic).

    ``inputs``: list of (data_equivalent, data variance, MC measured, MC Sumw2 or None) per orientation on the native
    (pT, eta) binning (``data_equivalent_reco``). Per bin and orientation r_d = D / M with
    var(r_d) = r_d^2 (var_D / D^2 + var_M / M^2); with several orientations the bin's ratio is the inverse-variance
    mean, so each orientation counts with its data + MC statistics. Bins: ``low`` (reco 40-50, used for every gen
    pT_ave below report_edges[0]) and the reported bins; above the last edge the last bin is used.

    Returns (fn, table) with fn(pt, eta, cat) -> weight (renormalise when used) and table = list of
    (lo, hi, ratio, sigma, per-orientation [(r_d, sigma_d)]).
    """
    pe, ee = np.asarray(pt_edges, float), np.asarray(eta_edges, float)
    pc, ec = 0.5 * (pe[1:] + pe[:-1]), 0.5 * (ee[1:] + ee[:-1])
    in_eta = np.zeros(len(ee) + 1, bool)
    in_eta[1:-1] = (ec > window[0]) & (ec < window[1])
    bins = [tuple(low)] + list(zip(report_edges[:-1], report_edges[1:]))
    table = []
    for lo, hi in bins:
        in_pt = np.zeros(len(pe) + 1, bool)
        in_pt[1:-1] = (pc > lo) & (pc < hi)
        sel = np.outer(in_pt, in_eta)
        per = []
        for data_eq, var, mc, mc_var in inputs:
            D, vD, M = data_eq[sel].sum(), var[sel].sum(), mc[sel].sum()
            vM = mc_var[sel].sum() if mc_var is not None else 0.0
            if D <= 0 or M <= 0:
                raise ValueError(f"no data or MC in reco pT_ave {lo:g}-{hi:g}")
            r = D / M
            per.append((r, r * np.sqrt(vD / D ** 2 + vM / M ** 2)))
        w = np.array([1.0 / s ** 2 for _, s in per])
        r = float((w * np.array([x for x, _ in per])).sum() / w.sum())
        table.append((lo, hi, r, float(np.sqrt(1.0 / w.sum())), per))
    los = np.array([t[0] for t in table[1:]])
    ratios = np.array([t[2] for t in table])

    def fn(pt, eta, cat):
        pt = np.asarray(pt, float)
        i = np.clip(np.searchsorted(los, pt, side="right"), 0, len(los))   # 0 = below report_edges[0] (low bin)
        return ratios[i]

    return fn, table


def step3_scenarios(stress: dict, data_fn, c=0.3, b=1.0):
    """Step 2 stress set + 'data_driven' (acceptance) + 'eta_slope' (B_tie risk, plan G2 item 3)."""
    s = dict(stress)
    s["data_driven"] = (data_fn, True)
    s["eta_slope"] = (lambda pt, eta, cat: (np.maximum(pt, 5.0) / 100.0) ** (-c * b * eta), True)
    return s


# --------------------------------------------------------------------------------------------------
# Data-motivated low-pT eta tilt (user decision 2026-12-09: a 50-60 GeV systematic with a taken from data)


def data_low_tilt(data_eq, var, mc, pt_edges, eta_edges, *, mc_var=None, low=(40.0, 50.0), ref=(50.0, 60.0),
                  window=RB.FIDUCIAL_ETA):
    """Slope a of the tilt 1 + a*eta for gen pT_ave < 50 GeV suggested by data.

    In each native reco pT bin (``low`` and ``ref``), fit ln(data/MC) = c0 + s*eta by weighted least squares over the
    fiducial eta bins (weights 1/var of ln ratio from the data variance). a = s_low - s_ref: the eta slope that the
    reco 40-50 bin (pairs at 45-50 GeV) has on top of 50-60. Attributing it entirely to gen < 50 GeV pairs is an
    assumption (other detector effects could produce it); it sets the size of the systematic, not a correction.
    Returns (a, sigma_a).
    """
    pe, ee = np.asarray(pt_edges, float), np.asarray(eta_edges, float)
    ec = 0.5 * (ee[1:] + ee[:-1])
    js = [j for j in range(len(ec)) if window[0] < ec[j] < window[1]]

    def slope(iv):
        i = int(np.argmin(np.abs(pe - iv[0])))          # native bin starting at iv[0] (ROOT bin i + 1)
        if not np.isclose(pe[i + 1], iv[1]):
            raise ValueError(f"{iv} is not one native pT bin")
        d, m, v = data_eq[i + 1, [j + 1 for j in js]], mc[i + 1, [j + 1 for j in js]], var[i + 1, [j + 1 for j in js]]
        ok = (d > 0) & (m > 0) & (v > 0)
        # w = 1 / var(ln d/m): data variance, plus the MC Sumw2 when given (MC cells have n_eff ~ 200 at reco 40-50,
        # so MC statistics dominate; validation F1, review/Claude_step3_final_validation.md)
        rel2 = v[ok] / d[ok] ** 2
        if mc_var is not None:
            mv = mc_var[i + 1, [j + 1 for j in js]]
            rel2 = rel2 + mv[ok] / m[ok] ** 2
        x, y, w = ec[js][ok], np.log(d[ok] / m[ok]), 1.0 / rel2
        A = np.vstack([np.ones_like(x), x]).T
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        coef = cov @ A.T @ (w * y)
        return coef[1], np.sqrt(cov[1, 1])

    (s_low, e_low), (s_ref, e_ref) = slope(low), slope(ref)
    return float(s_low - s_ref), float(np.hypot(e_low, e_ref))


def calibrated_low_tilt(fam: RB.Family, data_eq, var, *, a_probe=0.1, **kw):
    """Gen-level tilt a (weight 1 + a*eta for gen pT_ave < 50) that reproduces the observed reco slope difference.

    A gen tilt shows up diluted at reco level (reco 45-50 holds gen >= 50 pairs too, and eta is smeared): the MC
    family reweighted with ``a_probe`` gives the reco response r = delta_s(a_probe) / a_probe from the same fit as the
    data (``data_low_tilt`` with the data variance as weights), so a = delta_s(data) / r (validation item c,
    review/Claude_step3_validation.md, found r ~ 0.4). Returns (a, sigma_a, r, delta_s_data).
    """
    mc = fam.measured.w
    pe, ee = fam.measured.xedges, fam.measured.yedges
    ds, eds = data_low_tilt(data_eq, var, mc, pe, ee, mc_var=fam.measured.w2, **kw)
    probe = MC.reweight_family(fam, lambda pt, eta, cat: np.where(pt < 50, 1 + a_probe * eta, 1.0), renormalise=False)
    dp, _ = data_low_tilt(probe.measured.w, var, mc, pe, ee, **kw)
    r = dp / a_probe
    return float(ds / r), float(eds / abs(r)), float(r), float(ds)


def regularization_mse(u, t, samples):
    """Absolute global MSE per k (regularization criterion of hist_analysis/README.md, 'absolute' mode):
    sum over the kept reported cells of bias^2 + variance. ``u`` (n_k, n_kept) unfolded expectation, ``t`` (n_kept)
    true values, ``samples`` (n_pairs, n_k, n_kept) paired spread. Returns (mse, bias2, variance) arrays over k."""
    b2 = ((np.asarray(u) - np.asarray(t)[None, :]) ** 2).sum(axis=1)
    var = np.var(samples, axis=0, ddof=1).sum(axis=1)
    return b2 + var, b2, var


# --------------------------------------------------------------------------------------------------
# Response matrix in pT_ave blocks for presentation (user request 2026-12-09)


def block_response(fam: RB.Family, truth_blocks, reco_blocks, *, categories=(2,), window=RB.FIDUCIAL_ETA):
    """Migration matrix of the extended family in (pT_ave block x eta) cells on both axes.

    ``truth_blocks`` / ``reco_blocks``: list of (low, high) GeV; each block holds the native 0.1 eta bins of the
    window. ``categories``: truth categories (2 = passes the gen dijet selection, 1 = fails it). Gen pairs whose gen
    eta lies outside the window, and reco pairs outside the reco blocks or window, are not shown. The first block
    starting at 0 also takes the ROOT underflow bin. Returns (migration w, truth w per column, n_eta), migration
    shape (n_reco_blocks * n_eta, n_truth_blocks * n_eta); P(reco | truth) = migration / truth.
    """
    r = fam.response
    pe, ee = r.edges[0], r.edges[1]
    eta_bins = RB.fiducial_eta_bins(ee, window)
    n_eta = len(eta_bins)
    eta_lut = -np.ones(len(ee) + 1, dtype=np.int64)
    eta_lut[eta_bins] = np.arange(n_eta)

    def lut(blocks):
        out = -np.ones(len(pe) + 1, dtype=np.int64)
        for i, (lo, hi) in enumerate(blocks):
            out[RB.bins_of(pe, (lo, hi))] = i
            if lo <= pe[0]:
                out[0] = i                       # underflow joins the first block
        return out

    tl, rl = lut(truth_blocks), lut(reco_blocks)
    cat_ok = np.isin(r.coords[:, 4], list(categories))    # category axis: bin 1 = category 1, bin 2 = category 2
    col = np.where((tl[r.coords[:, 0]] >= 0) & (eta_lut[r.coords[:, 1]] >= 0),
                   tl[r.coords[:, 0]] * n_eta + eta_lut[r.coords[:, 1]], -1)
    row = np.where((rl[r.coords[:, 2]] >= 0) & (eta_lut[r.coords[:, 3]] >= 0),
                   rl[r.coords[:, 2]] * n_eta + eta_lut[r.coords[:, 3]], -1)
    ok = cat_ok & (col >= 0) & (row >= 0)
    mig = np.zeros((len(reco_blocks) * n_eta, len(truth_blocks) * n_eta))
    np.add.at(mig, (row[ok], col[ok]), r.w[ok])
    t = fam.truth
    tcol = np.where((tl[t.coords[:, 0]] >= 0) & (eta_lut[t.coords[:, 1]] >= 0),
                    tl[t.coords[:, 0]] * n_eta + eta_lut[t.coords[:, 1]], -1)
    tok = np.isin(t.coords[:, 2], list(categories)) & (tcol >= 0)
    truth = np.bincount(tcol[tok], t.w[tok], len(truth_blocks) * n_eta)
    return mig, truth, n_eta
