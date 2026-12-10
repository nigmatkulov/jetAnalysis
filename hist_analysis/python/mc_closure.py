"""Step 05: MC unfolding closure on the Step 04 layout.

Plan, critique and user decisions: ``review/Claude_step05_mc_closure_plan.md``.

Model. Rows are the reco 45-50 GeV block and the kept reported reco cells; free columns are the kept reported
truth cells and one eta-integrated fiducial gen 40-50 GeV column (``response_binning.free_kernel``). Everything
else (masked cells, out-of-selection truth, gen < 40 GeV, gen >= 1000 GeV, flow, fakes) is an MC-fixed background
taken from the training sample. D'Agostini iterations without smoothing, as in
``dijet_eta_unfolding.iterate``. The training-to-test exposure is the design value (1 - f)/f with f = 0.6.

Uncertainties of the unfolded vector u:
- measurement: J V_y J^T with J = du/dy (exact recursion of the Jacobian);
- response statistics: replicas of the nominal training family; every Response, Miss and Fake cell is redrawn as
  a scaled Poisson with its effective count n_eff = w^2/w2 (nominal cells are independent: one fill per event and
  object); Truth and Measured are rebuilt from the replicated cells; the prior and the background follow the
  replica;
- exposure: binomial uncertainty of the split fraction, propagated by a finite difference.
For a comparison with the same-event studied truth t, Var(u - t) = J V_y J^T + V_t - J C - C^T J^T + V_R + V_e,
with C the studied migration Sumw2 between measured rows and free truth columns.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from hist_analysis.python import response_binning as RB

# Low (gen 40-50 GeV, i.e. pTave 45-50) truth: False = one eta-integrated free column (Step 04 decision);
# True = one free column per eta bin (trial requested 2026-12-02). Read by build_model when its argument is None,
# so replicas, stress scenarios and scans built inside this module follow the notebook's choice.
LOW_ETA_BINNED = False

SPLIT_FRACTION = RB.SPLIT_FRACTION
DESIGN_EXPOSURE = (1.0 - SPLIT_FRACTION) / SPLIT_FRACTION     # controlled -> studied
TRIGGER_STREAMS = (("MinimumBias", 0.0, 80.0), ("Jet60", 80.0, 100.0), ("Jet80", 100.0, 120.0),
                   ("Jet100", 120.0, 1000.0))                   # dijet_unfolding_workflow.stitched_data


# --------------------------------------------------------------------------------------------------
# Mask


def symmetric_mask(keep: np.ndarray, n_eta: int) -> np.ndarray:
    """Mask the eta mirror partner of every masked cell (user decision B, 2026-11-29)."""
    k = np.asarray(keep, bool).reshape(-1, n_eta)
    return (k & k[:, ::-1]).ravel()


# --------------------------------------------------------------------------------------------------
# Model


@dataclass
class Model:
    """Unfolding model built from one family on fixed edges and a fixed mask."""

    kernel: np.ndarray            # rows x free columns
    background: np.ndarray        # rows, at the family's own exposure
    prior: np.ndarray             # free columns, at the family's own exposure (truth of the free columns)
    measured: np.ndarray          # rows (w)
    measured_sumw2: np.ndarray    # rows
    truth_sumw2: np.ndarray       # free columns
    migration_sumw2: np.ndarray   # rows x free columns (C for the same-event comparison)
    rows: np.ndarray
    n_eta: int
    n_reported_free: int          # free columns that are reported cells (the low gen 40-50 columns follow)
    kept: np.ndarray              # reported cell indices of the free columns
    layout: RB.ExtendedLayout = field(repr=False, default=None)
    n_low_free: int = 1           # low gen 40-50 free columns: 1 (eta integrated) or n_eta (eta binned)


def build_model(fam: RB.Family, edges, keep, low_eta_binned: bool | None = None) -> Model:
    eta_binned = LOW_ETA_BINNED if low_eta_binned is None else bool(low_eta_binned)
    lay = RB.extended_flatten(fam, edges)
    fk = RB.free_kernel(lay, keep, low_eta_binned=eta_binned)
    n, nr = lay.n_eta, lay.n_reported
    kept = np.nonzero(keep)[0]
    low = [j for j, c in enumerate(lay.column_labels) if c.startswith("gen 40-50")]
    t, t2 = lay.truth
    mig2 = lay.migration[1][fk.rows]
    if eta_binned:
        prior = np.concatenate([t[kept], t[low]])
        t2f = np.concatenate([t2[kept], t2[low]])
        c = np.column_stack([mig2[:, kept], mig2[:, low]])
    else:
        prior = np.concatenate([t[kept], [t[low].sum()]])
        t2f = np.concatenate([t2[kept], [t2[low].sum()]])
        c = np.column_stack([mig2[:, kept], mig2[:, low].sum(1)])
    m, m2 = lay.measured
    return Model(fk.kernel, fk.background, prior, m[fk.rows], m2[fk.rows], t2f, c, fk.rows, n, len(kept), kept, lay,
                 n_low_free=len(low) if eta_binned else 1)


def low_free_block(model: Model):
    """Free-column indices of the low gen 40-50 GeV truth (pTave 45-50): one column or one per eta bin."""
    return np.arange(model.n_reported_free, model.n_reported_free + model.n_low_free)


# --------------------------------------------------------------------------------------------------
# D'Agostini with a trajectory and the exact data Jacobian


def unfold(kernel, measured, background, prior, iterations: int, *, jacobian_at=(), strict: bool = True):
    """D'Agostini iterations 1..iterations; returns (estimates[k-1], {k: J_k}) for k in ``jacobian_at``.

    Same recursion as ``dijet_eta_unfolding.iterate`` (fixed background, no smoothing). Works on a batch of
    measured vectors (shape (n_toys, rows)) when no Jacobian is requested. With ``strict=False`` (response replicas,
    where a sparse row can fluctuate to an empty kernel row) a populated row with zero prediction is ignored.
    """
    k = np.asarray(kernel, float)
    y = np.asarray(measured, float)
    b = np.asarray(background, float)
    eff = k.sum(0)
    support = eff > 0
    inv_eff = np.divide(1.0, eff, out=np.zeros_like(eff), where=support)
    x = np.where(support, np.asarray(prior, float), 0.0)
    if y.ndim == 2:
        x = np.broadcast_to(x, (y.shape[0], x.size)).copy()
        if jacobian_at:
            raise ValueError("Jacobians are computed for a single measured vector only")
    track = sorted(set(jacobian_at))
    jac = np.zeros((k.shape[1], k.shape[0])) if track else None
    out, jacs = [], {}
    for it in range(1, iterations + 1):
        pred = x @ k.T + b
        if strict and np.any((pred <= 0) & (y > 0)):
            raise ValueError("A populated reco row has zero prediction")
        inv = np.divide(1.0, pred, out=np.zeros_like(pred), where=pred > 0)
        ratio = y * inv
        corr = (ratio @ k) * inv_eff
        if track:
            step = ((x * inv_eff)[:, None] * k.T) * inv
            slope = step * ratio
            jac = corr[:, None] * jac + step - slope @ (k @ jac)
            if it in track:
                jacs[it] = jac.copy()
        x = x * corr
        out.append(x.copy())
    return np.array(out), jacs


# --------------------------------------------------------------------------------------------------
# Replicas of the nominal response (response statistics)


def _scaled_poisson(w, w2, rng):
    neff = np.divide(w * w, w2, out=np.zeros_like(w), where=w2 > 0)
    scale = np.divide(w2, w, out=np.zeros_like(w), where=w > 0)
    return rng.poisson(neff) * scale, np.where(neff > 0, w2, 0.0)


def replica_family(fam: RB.Family, rng) -> RB.Family:
    """Redraw Response, Miss and Fake cells; rebuild Truth (= proj Response + Miss) and Measured.

    Sumw2 of the replica keeps the original per-cell Sumw2 (only the contents fluctuate).
    """
    r = fam.response
    rw, _ = _scaled_poisson(r.w, r.w2, rng)
    mw, _ = _scaled_poisson(fam.miss.w, fam.miss.w2, rng)
    fw = rng.poisson(np.divide(fam.fake.w ** 2, fam.fake.w2, out=np.zeros_like(fam.fake.w), where=fam.fake.w2 > 0)) \
        * np.divide(fam.fake.w2, fam.fake.w, out=np.zeros_like(fam.fake.w), where=fam.fake.w > 0)
    resp = RB.Sparse(r.coords, rw, r.w2, r.edges)
    miss = RB.Sparse(fam.miss.coords, mw, fam.miss.w2, fam.miss.edges)
    # Truth = MatchedTruth + Miss with MatchedTruth = projection of the response on (gen pT, gen eta, category)
    tcoords = np.concatenate([r.coords[:, [0, 1, 4]], fam.miss.coords])
    tw = np.concatenate([rw, mw])
    tw2 = np.concatenate([r.w2, fam.miss.w2])
    dims = [len(e) + 1 for e in fam.truth.edges]
    flat = np.ravel_multi_index(tuple(tcoords.T), dims)
    uniq, inv = np.unique(flat, return_inverse=True)
    w, w2 = np.bincount(inv, tw, len(uniq)), np.bincount(inv, tw2, len(uniq))
    truth = RB.Sparse(np.array(np.unravel_index(uniq, dims)).T, w, w2, fam.truth.edges)
    mm = RB.project(resp, (2, 3), fam.measured.w.shape)
    measured = RB.Dense2(mm[0] + fw, mm[1] + fam.fake.w2, fam.measured.xedges, fam.measured.yedges)
    fake = RB.Dense2(fw, fam.fake.w2, fam.fake.xedges, fam.fake.yedges)
    return replace(fam, response=resp, miss=miss, truth=truth, measured=measured, fake=fake,
                   matched_truth=truth, matched_measured=measured, partition=fam.partition + "_replica")


def replica_spread(fam: RB.Family, edges, keep, ys: dict, iterations: int, exposure: float, n: int, seed: int,
                   *, last_only: bool = False) -> dict:
    """Unfold every vector in ``ys`` with n replica models of ``fam`` (models are not kept in memory).

    Returns {name: array (n, iterations, n_free)} or (n, n_free) with ``last_only``. The same seed gives the same
    replicas, so separate passes (scan, then the selected k) see identical response fluctuations.
    """
    rng = np.random.default_rng(seed)
    out = {name: [] for name in ys}
    for _ in range(n):
        m = build_model(replica_family(fam, rng), edges, keep)
        for name, y in ys.items():
            est = unfold_model(m, y, iterations, exposure, strict=False)[0]
            out[name].append(est[-1] if last_only else est)
    return {name: np.array(v) for name, v in out.items()}


# --------------------------------------------------------------------------------------------------
# Covariances and comparisons


def exposure_sigma(fam_full: RB.Family, f: float = SPLIT_FRACTION) -> float:
    """Binomial uncertainty of the studied/controlled exposure from the effective number of events.

    N_eff = (sum w)^2 / sum w^2 of all truth (every event fills Truth once); var(f_hat) = f(1-f)/N_eff;
    e = (1-f)/f, de/df = -1/f^2.
    """
    w, w2 = fam_full.truth.w.sum(), fam_full.truth.w2.sum()
    neff = w * w / w2
    return float(np.sqrt(f * (1 - f) / neff) / f ** 2)


def unfold_model(model: Model, y, iterations, exposure, *, jacobian_at=(), strict: bool = True):
    return unfold(model.kernel, y, exposure * model.background, exposure * model.prior, iterations,
                  jacobian_at=jacobian_at, strict=strict)


def exposure_derivative(model: Model, y, k, exposure, rel=1e-4):
    up = unfold_model(model, y, k, exposure * (1 + rel))[0][-1]
    dn = unfold_model(model, y, k, exposure * (1 - rel))[0][-1]
    return (up - dn) / (2 * rel * exposure)


@dataclass
class Unfolded:
    k: int
    u: np.ndarray
    jacobian: np.ndarray
    v_meas: np.ndarray
    v_resp: np.ndarray
    v_exp: np.ndarray

    @property
    def v_total(self):
        return self.v_meas + self.v_resp + self.v_exp


def unfold_with_covariance(model: Model, y, y_sumw2, k, exposure, sigma_exposure, replica_estimates=None) -> Unfolded:
    """``replica_estimates``: (n_rep, n_free) unfolded results of the same y with replica models at this k."""
    est, jacs = unfold_model(model, y, k, exposure, jacobian_at=(k,))
    u, j = est[-1], jacs[k]
    v_meas = (j * y_sumw2) @ j.T
    if replica_estimates is not None:
        v_resp = np.cov(np.asarray(replica_estimates), rowvar=False)
    else:
        v_resp = np.zeros_like(v_meas)
    d = exposure_derivative(model, y, k, exposure)
    v_exp = np.outer(d, d) * sigma_exposure ** 2
    return Unfolded(k, u, j, v_meas, v_resp, v_exp)


def difference_covariance(unf: Unfolded, test: Model, *, same_events: bool):
    """Covariance of u - t (t = test truth of the free columns, same-event correlation if requested)."""
    v = unf.v_total + np.diag(test.truth_sumw2)
    if same_events:
        jc = unf.jacobian @ test.migration_sumw2
        v = v - jc - jc.T
    return v


def interval_blocks(model: Model, edges):
    """Free-column indices per analysis interval (kept reported cells only)."""
    n = model.n_eta
    iv = model.kept // n
    return [np.nonzero(iv == i)[0] for i in range(len(edges) - 1)]


def chi2(d, v, ndf_reduce=0):
    from scipy import stats
    w, u = np.linalg.eigh(0.5 * (v + v.T))
    keep = w > w.max() * 1e-12
    z = (u[:, keep].T @ d) / np.sqrt(w[keep])
    c = float(z @ z)
    ndf = int(keep.sum()) - ndf_reduce
    return c, ndf, float(stats.chi2.sf(c, ndf)) if ndf > 0 else float("nan")


def normalised(x, idx):
    """Self-normalised shape over the cells ``idx`` and its Jacobian with respect to x[idx]."""
    s = x[idx].sum()
    shape = x[idx] / s
    jac = (np.eye(len(idx)) - shape[:, None]) / s
    return shape, jac


def shape_comparison(u, t, v_diff, idx):
    """Normalised shapes of u and t over idx; covariance of the difference to first order (common Jacobian)."""
    su, ju = normalised(u, idx)
    st, _ = normalised(t, idx)
    vs = ju @ v_diff[np.ix_(idx, idx)] @ ju.T
    return su, st, vs


def forward_backward(model: Model, x, idx, v=None):
    """F/B per |eta| bin: x(+eta)/x(-eta) over the mirrored kept cells of one interval (symmetric mask).

    ``idx``: free-column indices of the interval; positive eta_CM is "forward" in the stored CM convention.
    """
    n_eta = model.n_eta
    eta = model.kept[np.asarray(idx)] % n_eta
    pos = {e: i for i, e in zip(idx, eta) if e >= n_eta // 2}
    neg = {e: i for i, e in zip(idx, eta) if e < n_eta // 2}
    pairs = [(pos[e], neg[n_eta - 1 - e]) for e in sorted(pos) if (n_eta - 1 - e) in neg]
    fb = np.array([x[p] / x[m] for p, m in pairs])
    if v is None:
        return fb, None, pairs
    jac = np.zeros((len(pairs), len(x)))
    for r, (p, m) in enumerate(pairs):
        jac[r, p] = 1 / x[m]
        jac[r, m] = -x[p] / x[m] ** 2
    return fb, jac @ v @ jac.T, pairs


# --------------------------------------------------------------------------------------------------
# Stress tests (native-cell reweighting of a family)


def _centres(edges):
    e = np.asarray(edges, float)
    c = np.concatenate([[e[0] - 0.5 * (e[1] - e[0])], 0.5 * (e[1:] + e[:-1]), [e[-1] + 0.5 * (e[-1] - e[-2])]])
    return c                       # index = ROOT bin number (0 underflow, n+1 overflow)


def reweight_family(fam: RB.Family, weight_fn, *, renormalise: bool) -> RB.Family:
    """Scale every Response, Truth, MatchedTruth and Miss cell by weight_fn(gen pT, gen eta, category).

    Fakes are unchanged. Sumw2 scales with the square of the weight. With ``renormalise`` the total Truth weight
    is kept.
    """
    r = fam.response
    pc, ec = _centres(r.edges[0]), _centres(r.edges[1])

    def wts(coords, d_pt, d_eta, d_cat):
        return weight_fn(pc[coords[:, d_pt]], ec[coords[:, d_eta]], coords[:, d_cat])

    wr = wts(r.coords, 0, 1, 4)
    wt = wts(fam.truth.coords, 0, 1, 2)
    wm = wts(fam.miss.coords, 0, 1, 2)
    wmt = wts(fam.matched_truth.coords, 0, 1, 2)
    scale = 1.0
    if renormalise:
        scale = fam.truth.w.sum() / (fam.truth.w * wt).sum()
    s = lambda sp, w: RB.Sparse(sp.coords, sp.w * w * scale, sp.w2 * (w * scale) ** 2, sp.edges)
    resp = s(r, wr)
    mm = RB.project(resp, (2, 3), fam.measured.w.shape)
    measured = RB.Dense2(mm[0] + fam.fake.w, mm[1] + fam.fake.w2, fam.measured.xedges, fam.measured.yedges)
    matched_measured = RB.Dense2(mm[0], mm[1], fam.measured.xedges, fam.measured.yedges)
    return replace(fam, response=resp, truth=s(fam.truth, wt), miss=s(fam.miss, wm),
                   matched_truth=s(fam.matched_truth, wmt), measured=measured, matched_measured=matched_measured)


def stress_functions(a=0.1, b=0.05, c=0.2, d=0.2):
    """Standard stress set (user decision F, 2026-11-29)."""
    return {
        "eta_tilt_up": (lambda pt, eta, cat: 1 + a * eta, True),
        "eta_tilt_down": (lambda pt, eta, cat: 1 - a * eta, True),
        "fb_up": (lambda pt, eta, cat: 1 + b * np.sign(eta), True),
        "fb_down": (lambda pt, eta, cat: 1 - b * np.sign(eta), True),
        "pt_tilt_up": (lambda pt, eta, cat: (np.maximum(pt, 5.0) / 100.0) ** c, True),
        "pt_tilt_down": (lambda pt, eta, cat: (np.maximum(pt, 5.0) / 100.0) ** (-c), True),
        "gen_below_40_up": (lambda pt, eta, cat: np.where(pt < 40, 1 + d, 1.0), False),
        "gen_below_40_down": (lambda pt, eta, cat: np.where(pt < 40, 1 - d, 1.0), False),
        "out_of_selection_up": (lambda pt, eta, cat: np.where((cat == 1) & (pt >= 40), 1 + d, 1.0), False),
        "out_of_selection_down": (lambda pt, eta, cat: np.where((cat == 1) & (pt >= 40), 1 - d, 1.0), False),
    }


def ratio_function(numerator, denominator, pt_edges, eta_edges, *, categories=(2,)):
    """Cell-wise ratio of two native (pT, eta) TH2 arrays (flow included) as a weight function.

    Applied only to the given truth categories and where both are positive; 1 elsewhere. The ratio is normalised
    so that the denominator-weighted mean over the applied cells is 1.
    """
    num, den = np.asarray(numerator, float), np.asarray(denominator, float)
    ok = (num > 0) & (den > 0)
    r = np.where(ok, np.divide(num, den, out=np.ones_like(num), where=den > 0), 1.0)
    r = np.where(ok, r * den[ok].sum() / num[ok].sum(), 1.0)
    pe, ee = np.asarray(pt_edges, float), np.asarray(eta_edges, float)

    def fn(pt, eta, cat):
        i = np.digitize(pt, pe)
        j = np.digitize(eta, ee)
        return np.where(np.isin(cat, categories), r[i, j], 1.0)

    return fn


# --------------------------------------------------------------------------------------------------
# Toys, risk and the regularisation rule


def stream_weights(model: Model, expected, edges, data_counts: dict):
    """Per-row toy weights: each trigger stream's expected MC yield divided by its data count (integrals only).

    ``data_counts``: {stream: raw data count in the stream's pT range and |eta_CM| <= 1.9}. The reco 45-50 GeV
    block belongs to MinimumBias. Returns (weights per row, {stream: weight}).
    """
    n = model.n_eta
    row_pt = np.concatenate([np.full(n, 45.0), np.repeat([lo for lo, hi in zip(edges[:-1], edges[1:])], n)])
    row_pt = row_pt[model.rows]
    w, per = np.zeros(len(model.rows)), {}
    for s, lo, hi in TRIGGER_STREAMS:
        sel = (row_pt >= lo) & (row_pt < hi)
        if not sel.any():
            continue
        per[s] = float(expected[sel].sum() / data_counts[s])
        w[sel] = per[s]
    if np.any(w <= 0):
        raise ValueError("A reco row has no trigger stream")
    return w, per


def poisson_toys(expected, weights, count, rng):
    return rng.poisson(expected / weights, size=(count, expected.size)) * weights


@dataclass
class ScanResult:
    iterations: np.ndarray
    loss: np.ndarray              # scaled MSE incl. response variance, per k
    loss_meas_only: np.ndarray
    paired_se: np.ndarray
    minimum: int
    candidate: int
    bias2: np.ndarray
    var_meas: np.ndarray
    var_resp: np.ndarray
    pull_mean: np.ndarray         # per k, per free column
    pull_width: np.ndarray
    coverage68: np.ndarray
    coverage95: np.ndarray
    toys: np.ndarray = field(repr=False, default=None)


def scale_and_weights(model: Model, truth, edges):
    """Equal weight per analysis interval and the mean truth per cell of each interval as scale."""
    blocks = interval_blocks(model, edges)
    scale = np.zeros(len(truth))
    wts = np.zeros(len(truth))
    nb = sum(1 for b in blocks if len(b))
    for b in blocks:
        if len(b):
            scale[b] = truth[b].mean()
            wts[b] = 1.0 / (nb * len(b))
    return scale, wts


def training_expectation(model: Model, exposure):
    truth = exposure * model.prior
    return truth, model.kernel @ truth + exposure * model.background


def regularisation_scan(model: Model, replica_estimates, edges, exposure, weights_row, *, k_max: int, count: int,
                        seed: int, scenarios: dict | None = None):
    """Toy MSE scan; the loss includes the replica variance and is averaged over truth scenarios.

    ``scenarios``: {name: (truth, expected)} at the test exposure (truth on the free columns, expected on the rows),
    e.g. native-cell reweightings of the training family folded through the full layout. Truths that equal the
    prior have zero regularisation bias by construction (D'Agostini fixed point), so the scenarios define what
    "bias" the rule guards against. Default: the training expectation only.
    ``replica_estimates``: (n_rep, k_max, n_free) from ``replica_spread`` of the training expectation; the
    response variance is taken as common to all scenarios.
    """
    if scenarios is None:
        scenarios = {"training": training_expectation(model, exposure)}
    truth0, expected0 = training_expectation(model, exposure)
    _, jacs_all = unfold_model(model, expected0, k_max, exposure, jacobian_at=tuple(range(1, k_max + 1)))
    var_resp = (np.asarray(replica_estimates).var(axis=0, ddof=1) if replica_estimates is not None
                else np.zeros((k_max, truth0.size)))
    scale, w = scale_and_weights(model, truth0, edges)
    rep = model.n_reported_free
    valid = np.zeros(truth0.size, bool)
    valid[:rep] = scale[:rep] > 0
    sc = np.where(valid, scale, 1.0)
    ks = np.arange(1, k_max + 1)
    rng = np.random.default_rng(seed)
    risks, per_scenario = [], {}
    bias2_all, var_meas_all, pm_all, pw_all, c68_all, c95_all = [], [], [], [], [], []
    for name, (truth, expected) in scenarios.items():
        toys = poisson_toys(expected, weights_row, count, rng)
        est, _ = unfold_model(model, toys, k_max, exposure)                   # (K, count, n)
        risk, bias2, var_meas, pm, pw, c68, c95 = [], [], [], [], [], [], []
        for k in ks:
            j = jacs_all[k]
            sig2 = ((j * (weights_row * expected0)) * j).sum(1) + var_resp[k - 1]
            e = est[k - 1]
            bias2.append((e.mean(0) - truth) ** 2)
            var_meas.append(e.var(0))
            risk.append((((e - truth) / sc) ** 2 + var_resp[k - 1] / sc ** 2)[:, valid] @ w[valid])
            pulls = (e - truth) / np.sqrt(sig2)
            pm.append(pulls.mean(0))
            pw.append(pulls.std(0))
            c68.append(np.mean(np.abs(e - truth) <= np.sqrt(sig2), 0))
            c95.append(np.mean(np.abs(e - truth) <= 1.959964 * np.sqrt(sig2), 0))
        risk = np.array(risk).T                                               # (count, K)
        per_scenario[name] = risk.mean(0)
        risks.append(risk)
        bias2_all.append(bias2); var_meas_all.append(var_meas); pm_all.append(pm); pw_all.append(pw)
        c68_all.append(c68); c95_all.append(c95)
    risk = np.mean(risks, axis=0)                                             # toys paired across scenarios
    loss = risk.mean(0)
    best = int(np.argmin(loss))
    se = (risk - risk[:, best, None]).std(0, ddof=1) / np.sqrt(count)
    candidate = int(np.flatnonzero(loss <= loss[best] + se)[0]) + 1
    bias2 = np.mean(bias2_all, axis=0)
    var_meas = np.mean(var_meas_all, axis=0)
    meas_only = np.array([((bias2[i] + var_meas[i]) / sc ** 2)[valid] @ w[valid] for i in range(k_max)])
    res = ScanResult(ks, loss, meas_only, se, best + 1, candidate, bias2, var_meas, var_resp,
                     np.mean(pm_all, axis=0), np.mean(pw_all, axis=0), np.mean(c68_all, axis=0),
                     np.mean(c95_all, axis=0))
    res.per_scenario = per_scenario
    return res


def scenario(model_train: Model, fam_train: RB.Family, edges, keep, weight_fn, renormalise, exposure):
    """Truth and expectation of a reweighted training family, folded through its own full layout."""
    m = build_model(reweight_family(fam_train, weight_fn, renormalise=renormalise), edges, keep)
    return exposure * m.prior, exposure * m.measured


# --------------------------------------------------------------------------------------------------
# Bottom-line test


def deviance(observed, expected, weights):
    from scipy.special import xlogy
    on, en = observed / weights, expected / weights
    return 2 * np.sum(xlogy(on, on) - xlogy(on, en) - on + en, axis=-1)


def bottom_line(model: Model, truth0, truth1, background, weights_row, k, *, count: int, seed: int, blocks=None):
    """Calibrated toy tests of H0 (truth0) against H1 (truth1) in reco and unfolded space.

    For each space the statistic of H0 is calibrated on H0 toys (95% empirical threshold) and its rejection rate
    on independent H1 toys is the power. Reco: Poisson deviance against the H0 expectation. Unfolded: chi2 of the
    unfolded vector against truth0 with the H0 measurement covariance (pseudo-inverse with an eigenvalue cutoff);
    optionally per block of free columns.
    """
    mu0 = model.kernel @ truth0 + background
    mu1 = model.kernel @ truth1 + background
    rng = np.random.default_rng(seed)
    cal, t0, t1 = (poisson_toys(m, weights_row, count, rng) for m in (mu0, mu0, mu1))
    _, jacs = unfold(model.kernel, mu0, background, truth0, k, jacobian_at=(k,))
    j = jacs[k]
    cov = (j * (weights_row * mu0)) @ j.T
    wv, uv = np.linalg.eigh(0.5 * (cov + cov.T))
    keep = wv > wv.max() * len(wv) * np.finfo(float).eps
    white = uv[:, keep] / np.sqrt(wv[keep])
    res = {}
    stat_reco = {n: deviance(x, mu0, weights_row) for n, x in (("cal", cal), ("t0", t0), ("t1", t1))}
    unf = {n: unfold(model.kernel, x, background, truth0, k)[0][-1] for n, x in (("cal", cal), ("t0", t0), ("t1", t1))}
    stat_unf = {n: np.sum(((x - truth0) @ white) ** 2, axis=1) for n, x in unf.items()}

    def power(stat):
        cut = np.quantile(stat["cal"], 0.95, method="higher")
        p1 = float(np.mean(stat["t1"] > cut))
        return dict(null_rejection=float(np.mean(stat["t0"] > cut)), power=p1,
                    power_se=float(np.sqrt(max(p1 * (1 - p1), 1e-12) / count)))

    res["reco"] = power(stat_reco)
    res["unfolded"] = power(stat_unf)
    res["rank"] = int(keep.sum())
    if blocks is not None:
        per = []
        for b in blocks:
            if len(b) == 0:
                per.append(None)
                continue
            c = cov[np.ix_(b, b)]
            wb, ub = np.linalg.eigh(0.5 * (c + c.T))
            kb = wb > wb.max() * len(wb) * np.finfo(float).eps
            wh = ub[:, kb] / np.sqrt(wb[kb])
            st = {n: np.sum(((x[:, b] - truth0[b]) @ wh) ** 2, axis=1) for n, x in unf.items()}
            per.append(power(st))
        res["per_block_unfolded"] = per
    return res


# --------------------------------------------------------------------------------------------------
# Bin-by-bin diagnostic


def bin_by_bin(train: Model, y):
    """Diagonal correction factors (training truth / training measured) for reported cells (diagnostic)."""
    n = train.n_eta
    rows_reported = train.rows - n                     # row index into reported reco cells (-ve: low block)
    pos = {c: i for i, c in enumerate(rows_reported) if c >= 0}
    out = np.full(train.n_reported_free, np.nan)
    for j, cell in enumerate(train.kept):
        i = pos.get(cell)
        if i is not None and train.measured[i] > 0:
            out[j] = y[i] * train.prior[j] / train.measured[i]
    return out


# --------------------------------------------------------------------------------------------------
# Data integrals for the toy statistics (decision C: integrals only, no per-cell data counts)


def data_stream_counts(paths: dict, *, key: str = f"hRecoDijetPtEtaCM_{RB.CUT}", low_reco=(40.0, 50.0),
                       high=1000.0, window=RB.FIDUCIAL_ETA) -> dict:
    """Raw data counts per trigger stream, integrated over the stream's pT range and |eta_CM| <= 1.9.

    ``paths``: {stream: data file}. MinimumBias includes the reco 45-50 GeV block (native bin 40-50). Only one
    number per stream is read back to the caller.
    """
    import ROOT
    out = {}
    for s, lo, hi in TRIGGER_STREAMS:
        f = ROOT.TFile.Open(str(paths[s]), "READ")
        try:
            h = f.Get(key)
            if not h:
                raise KeyError(f"{paths[s]}: missing {key}")
            lo_pt = low_reco[0] if s == "MinimumBias" else lo
            hi_pt = min(hi, high)
            x0, x1 = h.GetXaxis().FindFixBin(lo_pt + 1e-6), h.GetXaxis().FindFixBin(hi_pt - 1e-6)
            y0, y1 = h.GetYaxis().FindFixBin(window[0] + 1e-6), h.GetYaxis().FindFixBin(window[1] - 1e-6)
            out[s] = float(h.Integral(x0, x1, y0, y1))
        finally:
            f.Close()
    return out


# --------------------------------------------------------------------------------------------------
# Suite driver (one direction)


@dataclass
class SuiteConfig:
    k_max: int = 30
    n_replicas: int = 1000
    n_toys: int = 1000
    seed_replicas: int = 20261129
    seed_toys: int = 5
    seed_bottom_line: int = 77
    k_limit: int = 200                         # "matrix-inversion" limiting case
    bottom_line_target_power: float = 0.5
    selected_k: int | None = None              # common k (set after both directions are scanned)


def block_comparison(u, t, v_diff, b, interval, cells):
    """Yield chi2, normalised-shape chi2 (ndf - 1), shape ratios and pulls over the free columns ``b``."""
    c_y, n_y, p_y = chi2(u[b] - t[b], v_diff[np.ix_(b, b)])
    su, st, vs = shape_comparison(u, t, v_diff, b)
    c_s, n_s, p_s = chi2(su - st, vs, ndf_reduce=1)
    sig = np.sqrt(np.clip(np.diag(vs), 0, None))
    integral = (u[b].sum() - t[b].sum()) / np.sqrt(v_diff[np.ix_(b, b)].sum())
    return dict(interval=interval, chi2_yield=c_y, ndf_yield=n_y, p_yield=p_y,
                chi2_shape=c_s, ndf_shape=n_s, p_shape=p_s,
                shape_pull_rms=float(np.sqrt(np.mean(((su - st) / np.where(sig > 0, sig, 1)) ** 2))),
                shape_pull_max=float(np.max(np.abs((su - st) / np.where(sig > 0, sig, 1)))),
                integral_pull=float(integral), ratio=su / st,
                ratio_err=np.where(st > 0, sig / st, 0), cells=cells)


def interval_comparison(model: Model, edges, u, t, v_diff):
    """Per interval: yield chi2 and normalised-shape chi2 (ndf - 1), shape ratios and pulls."""
    return [block_comparison(u, t, v_diff, b, (edges[i], edges[i + 1]), model.kept[b])
            for i, b in enumerate(interval_blocks(model, edges)) if len(b)]


def low_block_comparison(model: Model, u, t, v_diff):
    """The same comparison for the eta-binned low truth (pTave 45-50 GeV); None if it is eta integrated."""
    if model.n_low_free < 2:
        return None
    b = low_free_block(model)
    b = b[(t[b] > 0) & (model.kernel[:, b].sum(0) > 0)]     # filled in the test truth and in the training kernel
    return block_comparison(u, t, v_diff, b, (45.0, 50.0), b - model.n_reported_free)


def refold_check(model: Model, u, y, y_sumw2, exposure, n_eta):
    """Chi2 of the refolded vector against the measured reco 45-50 GeV block (diagonal measured variance)."""
    pred = model.kernel @ u + exposure * model.background
    low = np.arange(len(model.rows))[model.rows < n_eta]
    r = (y[low] - pred[low]) / np.sqrt(np.where(y_sumw2[low] > 0, y_sumw2[low], 1))
    return float(r @ r), len(low), r


def refold_blocks(model: Model, edges):
    """Row positions of each reco block: ('45-50', low block) then one entry per reported pT interval.

    Reco row ids follow ``response_binning.extended_flatten``: ids < n_eta are the low reco block, id
    n_eta * (1 + i) + j is eta bin j of interval i. Masked cells are absent from ``model.rows``.
    """
    n = model.n_eta
    pos = np.arange(len(model.rows))
    out = [("45-50 (reco low block)", pos[model.rows < n])]    # native bin 40-50; pTave >= 45 by selection
    iv = (model.rows - n) // n
    for i in range(len(edges) - 1):
        out.append((f"{edges[i]:g}-{edges[i + 1]:g}", pos[(model.rows >= n) & (iv == i)]))
    return out


def refold_residuals(model: Model, u, y, y_sumw2, exposure):
    """Refolded prediction K u + e b (fakes and MC-fixed columns included) and diagonal-variance residuals."""
    pred = model.kernel @ u + exposure * model.background
    sig = np.sqrt(np.where(y_sumw2 > 0, y_sumw2, 1))
    return pred, (np.asarray(y) - pred) / sig


def refold_table(model: Model, edges, u, y, y_sumw2, exposure, toy_u, toy_y, toy_sumw2):
    """Refold test in every reco block and over all rows, calibrated with toys.

    The statistic per block is the diagonal-variance chi2 of (y - K u - e b). Because u is estimated from y,
    the statistic is not chi2-distributed; its null distribution is taken from toys (``toy_y``: toy measured
    vectors around the training expectation, ``toy_u``: their unfolded vectors at the same k, ``toy_sumw2``: the
    variance used for every toy). p = (1 + #toys with chi2 >= observed) / (n_toys + 1).
    Returns (rows, residuals): one dict per block plus 'all rows', and the per-row observed residuals.
    """
    pred, r = refold_residuals(model, u, y, y_sumw2, exposure)
    toy_pred = np.asarray(toy_u) @ model.kernel.T + exposure * model.background
    toy_r = (np.asarray(toy_y) - toy_pred) / np.sqrt(np.where(toy_sumw2 > 0, toy_sumw2, 1))
    rows = []
    blocks = refold_blocks(model, edges) + [("all rows", np.arange(len(model.rows)))]
    for label, b in blocks:
        if len(b) == 0:
            continue
        c = float(r[b] @ r[b])
        cal = np.einsum("ij,ij->i", toy_r[:, b], toy_r[:, b])
        y_b = float(np.sum(np.asarray(y)[b]))
        rows.append(dict(block=label, chi2=c, ndf=len(b), toy_median=float(np.median(cal)),
                         p_toy=float((1 + np.sum(cal >= c)) / (len(cal) + 1)),
                         integral_ratio=float(pred[b].sum() / y_b) if y_b > 0 else np.nan,
                         max_abs_residual=float(np.max(np.abs(r[b])))))
    return rows, r


# --------------------------------------------------------------------------------------------------
# Paired replica-toy scan (supersedes regularisation_scan for the pulls: each toy is unfolded with its own
# response replica, so the toy spread contains measurement and response statistics)


@dataclass
class PairedScan:
    iterations: np.ndarray
    loss: np.ndarray
    paired_se: np.ndarray
    minimum: int
    candidate: int
    per_scenario: dict
    bias2: np.ndarray             # (K, n) scenario average
    var_total: np.ndarray         # (K, n) toy variance incl. response, scenario average
    var_meas: np.ndarray          # (K, n) Jacobian measurement variance at the training expectation
    var_resp: np.ndarray          # (K, n) replica variance of the training expectation
    pull_mean: np.ndarray         # (K, n) scenario average, sigma^2 = var_meas + var_resp
    pull_width: np.ndarray
    coverage68: np.ndarray        # (k_store, n)
    coverage95: np.ndarray


def paired_scan(model: Model, fam_train: RB.Family, edges, keep, exposure, weights_row, scenarios: dict, *,
                k_max: int, n: int, seed_replicas: int, seed_toys: int, k_store: int = 5) -> PairedScan:
    """Toy i of every scenario is unfolded with response replica i (same replica seed as ``replica_spread``)."""
    truth0, expected0 = training_expectation(model, exposure)
    _, jacs = unfold_model(model, expected0, k_max, exposure, jacobian_at=tuple(range(1, k_max + 1)))
    var_meas = np.array([((jacs[k] * (weights_row * expected0)) * jacs[k]).sum(1) for k in range(1, k_max + 1)])
    scale, w = scale_and_weights(model, truth0, edges)
    valid = np.zeros(truth0.size, bool)
    valid[:model.n_reported_free] = scale[:model.n_reported_free] > 0
    sc = np.where(valid, scale, 1.0)
    rng_t = np.random.default_rng(seed_toys)
    toys = {s: poisson_toys(x, weights_row, n, rng_t) for s, (_, x) in scenarios.items()}
    rng_r = np.random.default_rng(seed_replicas)
    nf = truth0.size
    s1 = {s: np.zeros((k_max, nf)) for s in scenarios}
    s2 = {s: np.zeros((k_max, nf)) for s in scenarios}
    risk = {s: np.zeros((n, k_max)) for s in scenarios}
    store = {s: np.zeros((n, k_store, nf), np.float32) for s in scenarios}
    exp_est = np.zeros((n, k_max, nf))
    for i in range(n):
        m = build_model(replica_family(fam_train, rng_r), edges, keep)
        exp_est[i] = unfold_model(m, expected0, k_max, exposure, strict=False)[0]
        for s, (truth, _) in scenarios.items():
            e = unfold_model(m, toys[s][i], k_max, exposure, strict=False)[0] - truth     # (K, nf)
            s1[s] += e
            s2[s] += e * e
            risk[s][i] = ((e / sc) ** 2)[:, valid] @ w[valid]
            store[s][i] = e[:k_store]
    var_resp = exp_est.var(axis=0, ddof=1)
    sig = np.sqrt(var_meas + var_resp)
    bias2, var_tot, pm, pw, c68, c95, per = [], [], [], [], [], [], {}
    for s in scenarios:
        mean = s1[s] / n
        var = s2[s] / n - mean ** 2
        bias2.append(mean ** 2)
        var_tot.append(var)
        pm.append(mean / sig)
        pw.append(np.sqrt(np.clip(var, 0, None)) / sig)
        c68.append(np.mean(np.abs(store[s]) <= sig[:k_store], axis=0))
        c95.append(np.mean(np.abs(store[s]) <= 1.959964 * sig[:k_store], axis=0))
        per[s] = risk[s].mean(0)
    r = np.mean([risk[s] for s in scenarios], axis=0)
    loss = r.mean(0)
    best = int(np.argmin(loss))
    se = (r - r[:, best, None]).std(0, ddof=1) / np.sqrt(n)
    cand = int(np.flatnonzero(loss <= loss[best] + se)[0]) + 1
    return PairedScan(np.arange(1, k_max + 1), loss, se, best + 1, cand, per, np.mean(bias2, 0), np.mean(var_tot, 0),
                      var_meas, var_resp, np.mean(pm, 0), np.mean(pw, 0), np.mean(c68, 0), np.mean(c95, 0))


# --------------------------------------------------------------------------------------------------
# Noise-free stress tests and refold check (expectations of reweighted training samples)


def noise_free_bias(model: Model, scenarios: dict, k: int, exposure, v_total, edges, weights_row):
    """Bias of the unfolded expectation of each scenario against its truth, in units of the total uncertainty.

    Per interval: integral bias / sigma(integral) and the RMS and maximum over cells of the normalised-shape bias /
    sigma(shape), with v_total the total covariance of the nominal split closure scaled to the training exposure.
    T5: lambda = refold chi2 of the reco 45-50 block with data-like variances (weights_row * expectation).
    """
    rows, refold = [], {}
    low = np.arange(len(model.rows))[model.rows < model.n_eta]
    for s, (truth, expected) in scenarios.items():
        u = unfold_model(model, expected, k, exposure)[0][-1]
        pred = model.kernel @ u + exposure * model.background
        refold[s] = float(np.sum((expected[low] - pred[low]) ** 2 / (weights_row[low] * expected[low])))
        for i, b in enumerate(interval_blocks(model, edges)):
            if not len(b):
                continue
            su, ju = normalised(u, b)
            st, _ = normalised(truth, b)
            vs = ju @ v_total[np.ix_(b, b)] @ ju.T
            ss = np.sqrt(np.clip(np.diag(vs), 1e-300, None))
            z = (su - st) / ss
            rows.append(dict(sample=s, interval=f'{edges[i]:g}-{edges[i + 1]:g}',
                             integral_bias=float(u[b].sum() / truth[b].sum() - 1),
                             integral_pull=float((u[b].sum() - truth[b].sum()) / np.sqrt(v_total[np.ix_(b, b)].sum())),
                             shape_bias_rms=float(np.sqrt(np.mean(z ** 2))), shape_bias_max=float(np.max(np.abs(z)))))
    return rows, refold
