"""Step 1 of the unfolding revisit: benchmarked technical closure of the 2D (pTave, eta_CM) dijet unfolding.

Plan, critique and its resolution: ``review/Claude_step1_technical_closure_plan.md``.

What is compared (same input file, same events, same grid)
---------------------------------------------------------
Grid: one 45-50 GeV block (native 40-50 GeV bin; pTave >= 45 by selection) followed by the reported pTave
intervals, each x 38 eta_CM bins of 0.1 in |eta_CM| <= 1.9. Global grid index g = interval * 38 + eta_bin, with
interval 0 = 45-50 GeV. This is the row numbering of ``response_binning.extended_flatten`` and the (zero-based)
global-bin numbering of ``unfolding.FlattenedBinning`` when the first pT interval is (40, 50).

Methods:
- ``M1``  closure-notebook model (``mc_closure.build_model`` with an eta-binned 45-50 truth): extended family
          (event-level pairing, truth category axis), free columns = kept truth cells, MC-fixed background b
          (out-of-selection truth, gen < 40 / >= 1000, flow, masked cells, fakes). numpy D'Agostini.
- ``M3-RooUnfold``  ``05_unfold2D_basics`` inclusive method: matched family (geometric dR matching, Miss/Fake),
          RooUnfoldBayes with fakes from marginals and ``handle_fakes=True`` (fakes become one iterated truth bin,
          RooUnfoldBayes.cxx l. 196-206), default prior = response truth.
- ``M3-factorised``  ``05_unfold2D_basics`` default result: purity x reco -> matched-only RooUnfoldBayes ->
          / efficiency.
- ``M3-fixed``  matched family, numpy D'Agostini with the effective fakes as a fixed background (the M1
          convention applied to the matched family).

Tests:
- TC1 (identity): pseudo-data = the training reco, prior = the training truth. Because K = migration / truth and
  reco = sum(migration) + background exactly, every method starts at its fixed point: TC1 is a bookkeeping smoke
  test only.
- TC2 (known different truth, same response): t' = w(pT, eta) * t on the grid, pseudo-data y' = K t' + b'. Two
  conventions for the reco background b' (fakes, and for M1 also out-of-selection and other MC-fixed columns):
  ``fake_model='fixed'``: b' = b (the background does not follow the truth; exactly consistent with M1 and
  M3-fixed, which subtract a fixed background); ``fake_model='proportional'``: b'_i = b_i (K t')_i / (K t)_i (the
  background keeps its fraction of every reco cell; exactly consistent with the factorised purity method).
  Which of the two describes real fakes is a physics question; the technical test only asks whether each method
  recovers t' when its own assumption holds, and how far it is off when it does not. The
  unfolding starts from the nominal truth (the default prior). The test shows how fast unfolded -> t' and
  refolded -> y' as the iterations grow. It is report-only on the analysis grid (ill-conditioned; D'Agostini
  increases the likelihood monotonically, not |u - t'|).

All functions return plain numpy arrays on the grid (NaN where a method has no value) so that the benchmark
histograms of all methods share one layout.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

N_ETA = 38                       # 0.1 bins in |eta_CM| <= 1.9 (response_binning.FIDUCIAL_ETA)
ETA_EDGES = np.round(np.linspace(-1.9, 1.9, N_ETA + 1), 10)
LOW_BLOCK = (45.0, 50.0)         # physical range of the native 40-50 GeV block (pTave >= 45 by selection)

# Matched-family keys per JER variant; both filled in processForestSimple.C by prepareUnfolding with the same
# smeared momenta as the extended family of that variant (iScale 4 nominal: l. 4221-4235; iScale 7 JerDefExtra:
# l. 4252-4261). Truth is common.
MATCHED_KEYS = {
    "nominal": dict(response="hGenDijetPtEtaCMVsRecoPtEtaCM_{c}", miss="hGenDijetPtEtaCMMiss_{c}",
                    fake="hRecoDijetPtEtaCMFake_{c}", measured="hRecoDijetPtEtaCMJerDefUnfold_{c}",
                    truth="hGenDijetPtEtaCM_{c}"),
    "jer_def_extra": dict(response="hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCM_{c}",
                          miss="hGenDijetPtEtaCMMissJerDefExtra_{c}", fake="hRecoDijetPtEtaCMFakeJerDefExtra_{c}",
                          measured="hRecoDijetPtEtaCMJerDefExtraUnfold_{c}", truth="hGenDijetPtEtaCM_{c}"),
}


# --------------------------------------------------------------------------------------------------
# Grid helpers


def grid_intervals(edges):
    """[(45, 50), (e0, e1), ...]: the low block (physical 45-50) followed by the reported intervals."""
    return [LOW_BLOCK] + [(float(a), float(b)) for a, b in zip(edges[:-1], edges[1:])]


def grid_centres(edges):
    """pT and eta centres of every grid cell (length (n_intervals + 1) * N_ETA), in grid order."""
    iv = grid_intervals(edges)
    pt = np.repeat([0.5 * (a + b) for a, b in iv], N_ETA)
    eta = np.tile(0.5 * (ETA_EDGES[1:] + ETA_EDGES[:-1]), len(iv))
    return pt, eta


def n_grid(edges):
    return (len(edges)) * N_ETA      # (len(edges) - 1) reported intervals + 1 low block


# --------------------------------------------------------------------------------------------------
# Pseudo-truth reweighting for TC2 (applied to the truth on the grid only; the background is not changed)

SCENARIOS = {
    # name: (weight w(pT, eta), description)
    "identity": (lambda pt, eta: np.ones_like(pt), "TC1: pseudo-data = training reco, truth = training truth"),
    "eta_tilt": (lambda pt, eta: 1.0 + 0.3 * eta, "TC2: truth x (1 + 0.3 eta_CM)"),
    "pt_slope": (lambda pt, eta: (pt / 100.0) ** -0.3, "TC2: truth x (pTave / 100 GeV)^-0.3"),
}


# --------------------------------------------------------------------------------------------------
# Result container


@dataclass
class Trajectory:
    """One method, one scenario: grid arrays per iteration count.

    ``gen``: the truth the unfolding should recover (t' for TC2); ``reco``: the pseudo-data; ``unfolded[k]`` and
    ``refolded[k]``: the method's estimate and its own forward folding at k iterations. NaN = no value for this
    method (masked or unsupported cell).
    """

    method: str
    scenario: str                 # '<scenario>/<fake_model>'
    gen: np.ndarray
    reco: np.ndarray
    gen_err: np.ndarray
    reco_err: np.ndarray
    unfolded: dict = field(default_factory=dict)
    refolded: dict = field(default_factory=dict)
    extra_refolded: dict = field(default_factory=dict)    # e.g. basics' forward_fold_truth (training fakes)
    prior: np.ndarray = None      # starting point of the iterations (the nominal truth) on the grid
    crosscheck: dict = None       # M3 only: k -> max |numpy replica / RooUnfold - 1|


def pseudo_data(kernel, t_nominal, t_true, background, fake_model):
    """Exactly folded pseudo-data K t' + b' (see the module docstring for the two background conventions)."""
    sig_true = kernel @ t_true
    if fake_model == "fixed":
        return sig_true + background
    if fake_model == "proportional":
        sig_nom = kernel @ t_nominal
        scale = np.divide(sig_true, sig_nom, out=np.ones_like(sig_nom), where=sig_nom > 0)
        return sig_true + background * scale
    raise ValueError(f"unknown fake_model {fake_model!r}")


# --------------------------------------------------------------------------------------------------
# M1: closure-notebook model on the extended family


def m1_model(fam: RB.Family, edges, keep):
    """``mc_closure.build_model`` with the eta-binned 45-50 truth, plus the grid index of every free column."""
    m = MC.build_model(fam, edges, keep, low_eta_binned=True)
    # free columns: kept reported cells (cell = interval * N_ETA + eta) -> grid N_ETA + cell; low columns are in
    # eta order (column labels 'gen 40-50 eta{j}') -> grid j
    col_grid = np.concatenate([N_ETA + m.kept, np.arange(m.n_low_free)])
    return m, col_grid


def m1_trajectory(fam, edges, keep, scenario, ks, fake_model="fixed"):
    """Unfold M1 pseudo-data of ``scenario`` for every k in ``ks`` (one call; D'Agostini keeps the trajectory)."""
    m, col_grid = m1_model(fam, edges, keep)
    pt, eta = grid_centres(edges)
    w = SCENARIOS[scenario][0](pt, eta)
    t_true = m.prior * w[col_grid]                         # t' on the free columns
    y = pseudo_data(m.kernel, m.prior, t_true, m.background, fake_model)
    # same call as the notebook (mc_closure.unfold_model at exposure 1): fixed background, prior = training truth
    est, _ = MC.unfold(m.kernel, y, m.background, m.prior, max(ks))
    ng = n_grid(edges)
    tr = Trajectory("M1", f"{scenario}/{fake_model}", *(np.full(ng, np.nan) for _ in range(4)))
    tr.prior = np.full(ng, np.nan)
    tr.prior[col_grid] = m.prior
    tr.gen[col_grid] = t_true
    tr.gen_err[col_grid] = np.sqrt(m.truth_sumw2) * w[col_grid]
    tr.reco[m.rows] = y
    tr.reco_err[m.rows] = np.sqrt(m.measured_sumw2)       # MC statistics of the nominal reco (for scale only)
    for k in ks:
        u = est[k - 1]
        tr.unfolded[k] = np.full(ng, np.nan)
        tr.unfolded[k][col_grid] = u
        tr.refolded[k] = np.full(ng, np.nan)
        tr.refolded[k][m.rows] = m.kernel @ u + m.background
    return tr, m


# --------------------------------------------------------------------------------------------------
# M3: basics-notebook model on the matched family


@dataclass
class MatchedGrid:
    """Matched family on the grid (ROOT histograms for RooUnfold and numpy copies)."""

    h_truth: object
    h_reco: object
    h_resp: object
    h_miss: object
    h_fake: object
    layout: object
    truth: np.ndarray
    truth_w2: np.ndarray
    reco: np.ndarray
    reco_w2: np.ndarray
    migration: np.ndarray       # [reco g, truth g]
    explicit_miss: np.ndarray
    explicit_fake: np.ndarray

    @property
    def kernel(self):
        t = self.truth
        return np.divide(self.migration, t[None, :], out=np.zeros_like(self.migration), where=t[None, :] > 0)

    @property
    def effective_fake(self):
        """reco - matched reco on the grid = explicit fakes + matched pairs whose truth is off the grid."""
        return self.reco - self.migration.sum(1)


def _th1_values(h, n):
    return (np.array([h.GetBinContent(i + 1) for i in range(n)]),
            np.array([h.GetBinError(i + 1) ** 2 for i in range(n)]))


def load_matched_grid(path, edges, variant="nominal", cut=RB.CUT):
    """Project the matched family on the grid with the same ``unfolding.py`` calls as 05_unfold2D_basics."""
    from hist_analysis.python.histogram_io import load_histogram
    from hist_analysis.python.unfolding import flatten_pt_eta_projections, flatten_sparse_response, project_eta_by_pt
    keys = {k: v.format(c=cut) for k, v in MATCHED_KEYS[variant].items()}
    # basics uses pt bin (40, 50) for the low block: its content is pTave 45-50 by selection
    bins = [(40.0, 50.0)] + [(float(a), float(b)) for a, b in zip(edges[:-1], edges[1:])]
    eta_range = (-1.9, 1.9)
    hs = {k: load_histogram(str(path), v) for k, v in keys.items()}
    flat = {}
    layout = None
    for name in ("truth", "measured", "miss", "fake"):
        proj = project_eta_by_pt(hs[name], bins, name_prefix=f"tc_{variant}_{name}", eta_range=eta_range)
        flat[name], layout = flatten_pt_eta_projections(proj, name=f"tc_{variant}_{name}_flat", layout=layout,
                                                        pt_bins=bins)
    resp, _ = flatten_sparse_response(hs["response"], bins, name=f"tc_{variant}_response", layout=layout,
                                      eta_range=eta_range)
    n = layout.n_global_bins
    if n != len(bins) * N_ETA:
        raise ValueError(f"unexpected grid size {n}")
    t, t2 = _th1_values(flat["truth"], n)
    y, y2 = _th1_values(flat["measured"], n)
    # TH2 response: x = reco global bin, y = truth global bin (RooUnfold convention, unfolding.py l. 497-500)
    mig = np.array([[resp.GetBinContent(i + 1, j + 1) for j in range(n)] for i in range(n)])
    return MatchedGrid(flat["truth"], flat["measured"], resp, flat["miss"], flat["fake"], layout, t, t2, y, y2,
                       mig, _th1_values(flat["miss"], n)[0], _th1_values(flat["fake"], n)[0])


def _new_trajectory(method, scenario, mg: MatchedGrid, w, fake_model):
    t_true = mg.truth * w
    y = pseudo_data(mg.kernel, mg.truth, t_true, mg.effective_fake, fake_model)
    tr = Trajectory(method, f"{scenario}/{fake_model}", t_true, y, np.sqrt(mg.truth_w2) * w, np.sqrt(mg.reco_w2),
                    prior=_nan_unsupported(mg.truth, mg.kernel))
    return tr, t_true, y


def m3_fixed_trajectory(mg: MatchedGrid, edges, scenario, ks, fake_model="fixed"):
    """numpy D'Agostini on the matched inclusive kernel K = M / t, effective fakes as a fixed background."""
    pt, eta = grid_centres(edges)
    w = SCENARIOS[scenario][0](pt, eta)
    tr, t_true, y = _new_trajectory("M3-fixed", scenario, mg, w, fake_model)
    k_mat, b = mg.kernel, mg.effective_fake
    est, _ = MC.unfold(k_mat, y, b, mg.truth, max(ks))
    for k in ks:
        tr.unfolded[k] = _nan_unsupported(est[k - 1], k_mat)
        tr.refolded[k] = k_mat @ est[k - 1] + b
    return tr


def fake_bin_unfold(mg: MatchedGrid, y, iterations):
    """numpy replica of RooUnfoldBayes with handle_fakes: the effective fakes are one extra iterated truth column.

    Column n of the extended kernel is fake_i / N_fake (efficiency 1), its prior is N_fake (RooUnfoldBayes.cxx
    l. 196-206). Returns (estimates[k-1] incl. the fake column, extended kernel).
    """
    f = mg.effective_fake
    nf = f.sum()
    k_ext = np.column_stack([mg.kernel, f / nf])
    prior = np.concatenate([mg.truth, [nf]])
    est, _ = MC.unfold(k_ext, y, np.zeros_like(y), prior, iterations)
    return est, k_ext


def _bayes(bundle, h_measured, k, handle_fakes, name):
    """RooUnfoldBayes as ``unfolding.unfold_bayes`` (same response bundle and scale handling), but read with
    ``Hunfold(kNoError)``: the default ``Hunfold()`` computes the error propagation (kErrors), which dominates the
    run time for large k and is not needed for a technical closure. Returns the unscaled unfolded contents."""
    import ROOT
    hm = h_measured.Clone(f"{name}_scaled")
    hm.SetDirectory(0)
    hm.Scale(bundle.scale)
    alg = ROOT.RooUnfoldBayes(bundle.response, hm, k, False, handle_fakes)
    alg.SetVerbose(-1)
    h = alg.Hunfold(ROOT.RooUnfolding.kNoError)
    return np.array([h.GetBinContent(i + 1) for i in range(h.GetNbinsX())]) / bundle.scale


def m3_roounfold_trajectories(roounfold, mg: MatchedGrid, edges, scenario, ks, *, fake_model="fixed", scale=1.0e12,
                              roounfold_k_max=10):
    """05_unfold2D_basics methods on pseudo-data: RooUnfold inclusive (handle_fakes) and factorised.

    RooUnfoldBayes recomputes the full error-propagation recursion in every iteration even when the result is read
    without errors (RooUnfoldBayes.cxx l. 312-357; ``IncludeSystematics`` cannot switch it off), which makes
    k >= 50 take minutes on this grid. Therefore every k is computed with exact numpy replicas of the two
    RooUnfold recursions (inclusive: one extra iterated fake column, ``fake_bin_unfold``; factorised: matched-only
    kernel M / t_matched), and RooUnfoldBayes itself is run for k <= ``roounfold_k_max`` to check the replicas.
    ``unfolded`` holds the RooUnfold value where it was run, the replica otherwise; ``crosscheck[k]`` holds
    max |replica / RooUnfold - 1|.

    Refolds (each method's own model prediction):
    - inclusive: K u + iterated fake bin (``K_ext @ estimate``);
    - factorised: (K u) / P per reco cell, P = training purity (fakes restored as a fraction of the reco cell; rows
      with P = 0 get K u + training fakes).
    ``extra_refolded['basics_forward_fold']``: basics' ``forward_fold_truth`` with its default
    ``fake_normalization='training_yield'``, i.e. K u + training effective fakes, for both methods.
    """
    from hist_analysis.python.unfolding import build_roounfold_response, calculate_response_diagnostics
    pt, eta = grid_centres(edges)
    w = SCENARIOS[scenario][0](pt, eta)
    tr, t_true, y = _new_trajectory("M3-RooUnfold", scenario, mg, w, fake_model)
    trf, _, _ = _new_trajectory("M3-factorised", scenario, mg, w, fake_model)
    tr.crosscheck, trf.crosscheck = {}, {}
    n = len(y)
    k_mat, f = mg.kernel, mg.effective_fake
    # training purity and efficiency exactly as prepare_factorized_corrections (unfolding.py l. 852-925)
    matched_reco, matched_truth = mg.migration.sum(1), mg.migration.sum(0)
    purity = np.clip(np.divide(matched_reco, mg.reco, out=np.zeros(n), where=mg.reco > 0), 0, 1)
    eff = np.clip(np.divide(matched_truth, mg.truth, out=np.zeros(n), where=mg.truth > 0), 0, 1)
    # numpy replicas for every k
    est_incl, k_ext = fake_bin_unfold(mg, y, max(ks))
    k_matched_only = np.divide(mg.migration, matched_truth[None, :], out=np.zeros_like(mg.migration),
                               where=matched_truth[None, :] > 0)
    est_matched, _ = MC.unfold(k_matched_only, y * purity, np.zeros(n), matched_truth, max(ks))
    # RooUnfold objects (same calls as 05_unfold2D_basics cell 17)
    roo_ks = [k for k in ks if k <= roounfold_k_max]
    if roo_ks:
        diag = calculate_response_diagnostics(mg.h_resp, mg.h_truth, mg.h_reco, explicit_miss=mg.h_miss,
                                              explicit_fake=mg.h_fake, tolerance=1e-5)
        incl = build_roounfold_response(roounfold, mg.h_truth, mg.h_reco, mg.h_resp, diagnostics=diag, scale=scale,
                                        require_fakes=True, validation_tolerance=1e-5, name=f"tcIncl{scenario}")
        matched = build_roounfold_response(roounfold, diag.matched_truth, diag.matched_measured, mg.h_resp,
                                           scale=scale, require_fakes=False, matched_only=True,
                                           name=f"tcMatched{scenario}")
        h_y, h_sig = (mg.h_reco.Clone(f"tc_{lab}_{scenario}_{fake_model}") for lab in ("pseudo", "signal"))
        for h, v in ((h_y, y), (h_sig, y * purity)):
            h.SetDirectory(0)
            for i in range(n):
                h.SetBinContent(i + 1, v[i])
    for k in ks:
        u_incl = est_incl[k - 1][:n]
        u_fact = np.divide(est_matched[k - 1], eff, out=np.zeros(n), where=eff > 0)
        if k in roo_ks:
            u_roo = _bayes(incl, h_y, k, True, f"tc_u_{scenario}_{k}")
            um_roo = _bayes(matched, h_sig, k, False, f"tc_um_{scenario}_{k}")
            uf_roo = np.divide(um_roo, eff, out=np.zeros(n), where=eff > 0)
            tr.crosscheck[k] = _max_rel(u_incl, u_roo)
            trf.crosscheck[k] = _max_rel(u_fact, uf_roo)
            u_incl, u_fact = u_roo, uf_roo
        tr.unfolded[k] = _nan_unsupported(u_incl, k_mat)
        tr.refolded[k] = k_ext @ est_incl[k - 1]
        trf.unfolded[k] = _nan_unsupported(u_fact, k_mat)
        ku = k_mat @ u_fact
        trf.refolded[k] = np.where(purity > 0, np.divide(ku, purity, out=np.zeros(n), where=purity > 0), ku + f)
        tr.extra_refolded.setdefault("basics_forward_fold", {})[k] = k_mat @ u_incl + f
        trf.extra_refolded.setdefault("basics_forward_fold", {})[k] = ku + f
    return tr, trf


def _max_rel(a, b):
    ok = np.abs(b) > 0
    return float(np.max(np.abs(a[ok] / b[ok] - 1))) if ok.any() else float("nan")


def _nan_unsupported(u, kernel):
    """NaN for truth columns without reco support (D'Agostini leaves them at 0; they carry no information)."""
    out = np.array(u, float)
    out[kernel.sum(0) <= 0] = np.nan
    return out


# --------------------------------------------------------------------------------------------------
# Cross-checks


def condition_numbers(m1, mg: MatchedGrid):
    """Ratio of the largest to the smallest non-zero singular value of each kernel (rows with support)."""
    def cond(k):
        k = k[k.sum(1) > 0][:, k.sum(0) > 0]
        s = np.linalg.svd(k, compute_uv=False)
        return float(s[0] / s[-1]), s
    c1, s1 = cond(m1.kernel)
    c3, s3 = cond(mg.kernel)
    return dict(M1=c1, M3=c3), dict(M1=s1, M3=s3)


# --------------------------------------------------------------------------------------------------
# Metrics


def metrics(tr: Trajectory, cells=None, min_gen_neff_cells=None):
    """Per k: yield-weighted L1 |u - t'| / sum t', max |u/t' - 1|, max |interval integral ratio - 1| and the same
    for the refold (vs pseudo-data). ``cells``: grid cells to use (default: finite in both u and t', t' > 0).
    ``min_gen_neff_cells``: optional boolean grid mask restricting the max-ratio metrics (edge cells with very few
    MC entries otherwise dominate a maximum)."""
    rows = []
    for k in sorted(tr.unfolded):
        u, r = tr.unfolded[k], tr.refolded[k]
        sel = np.isfinite(u) & np.isfinite(tr.gen) & (tr.gen > 0)
        if cells is not None:
            sel &= cells
        selr = np.isfinite(r) & np.isfinite(tr.reco) & (tr.reco > 0)
        selm = sel if min_gen_neff_cells is None else sel & min_gen_neff_cells
        iv_u, iv_r = _interval_ratios(u, tr.gen, sel), _interval_ratios(r, tr.reco, selr)
        start = (float(np.abs(tr.prior[sel] - tr.gen[sel]).sum() / tr.gen[sel].sum())
                 if tr.prior is not None else np.nan)
        rows.append(dict(
            method=tr.method, scenario=tr.scenario, k=k, start_l1=start,
            unf_l1=float(np.abs(u[sel] - tr.gen[sel]).sum() / tr.gen[sel].sum()),
            unf_max=float(np.max(np.abs(u[selm] / tr.gen[selm] - 1))) if selm.any() else np.nan,
            unf_interval_max=_nanmax_abs_dev(iv_u),
            refold_l1=float(np.abs(r[selr] - tr.reco[selr]).sum() / tr.reco[selr].sum()),
            refold_max=float(np.max(np.abs(r[selr] / tr.reco[selr] - 1))),
            refold_interval_max=_nanmax_abs_dev(iv_r)))
    return rows


def _nanmax_abs_dev(r):
    """max |r - 1| over finite entries (NaN if there are none)."""
    r = np.asarray(r, float)
    return float(np.max(np.abs(r[np.isfinite(r)] - 1))) if np.isfinite(r).any() else float("nan")


def _interval_ratios(x, ref, sel):
    nb = len(x) // N_ETA
    out = np.full(nb, np.nan)
    for i in range(nb):
        s = slice(i * N_ETA, (i + 1) * N_ETA)
        d = ref[s][sel[s]].sum()
        if d > 0:
            out[i] = x[s][sel[s]].sum() / d
    return out


# --------------------------------------------------------------------------------------------------
# Benchmark histograms (ROOT)


def write_trajectory(directory, tr: Trajectory, edges, ks_eta):
    """Write the benchmark set of one trajectory into a TDirectory.

    Flattened (global grid bin) TH1D: gen, reco and, for every k, unfolded_k, refolded_k and the ratios
    reco/gen, unfolded/gen, refolded/reco. Per interval (eta_CM TH1D) for the k in ``ks_eta``. Masked or
    unsupported cells are written as 0 content (ratios 0).
    """
    n = len(tr.gen)
    gedges = np.arange(n + 1) - 0.5

    def put(name, title, values, variances=None):
        h = RB.to_th1(name, title, gedges, values, variances)
        directory.WriteObject(h, name)

    def ratio(a, b):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(np.isfinite(a) & np.isfinite(b) & (b != 0), a / b, np.nan)

    put("gen", f"{tr.method} {tr.scenario} gen;global grid bin", tr.gen, tr.gen_err ** 2)
    put("reco", f"{tr.method} {tr.scenario} reco;global grid bin", tr.reco, tr.reco_err ** 2)
    put("reco_over_gen", "reco / gen;global grid bin", ratio(tr.reco, tr.gen))
    for k in sorted(tr.unfolded):
        put(f"unfolded_k{k}", f"unfolded, k = {k};global grid bin", tr.unfolded[k])
        put(f"refolded_k{k}", f"refolded, k = {k};global grid bin", tr.refolded[k])
        put(f"unfolded_over_gen_k{k}", f"unfolded / gen, k = {k};global grid bin", ratio(tr.unfolded[k], tr.gen))
        put(f"refolded_over_reco_k{k}", f"refolded / reco, k = {k};global grid bin", ratio(tr.refolded[k], tr.reco))
    for lab, d in tr.extra_refolded.items():
        for k in sorted(d):
            put(f"{lab}_k{k}", f"{lab}, k = {k};global grid bin", d[k])
    for i, (a, b) in enumerate(grid_intervals(edges)):
        s = slice(i * N_ETA, (i + 1) * N_ETA)
        tag = f"pt{a:g}_{b:g}"
        for name, vals in (("gen", tr.gen), ("reco", tr.reco)):
            h = RB.to_th1(f"{name}_{tag}", f"{name} {a:g}-{b:g} GeV;#eta_{{CM}}", ETA_EDGES, vals[s])
            directory.WriteObject(h, f"{name}_{tag}")
        for k in ks_eta:
            for name, vals in (("unfolded", tr.unfolded[k]), ("refolded", tr.refolded[k])):
                h = RB.to_th1(f"{name}_k{k}_{tag}", f"{name} k = {k} {a:g}-{b:g} GeV;#eta_{{CM}}", ETA_EDGES, vals[s])
                directory.WriteObject(h, f"{name}_k{k}_{tag}")
