"""Option B with reco control regions (B_CR): layout, models and pseudo-data on the ``hUnfoldingRegion*`` family.

Producer contract (``unfoldingRegionContract``, ``AnalysisContract.h::dijetRegion``): the same pair, weight and
momenta as the extended family, classified at gen and reco level into regions
0 none, 1 signal (lead >= 50, sub >= 40), 2 lead >= 50 & 35 <= sub < 40, 3 lead >= 50 & 30 <= sub < 35,
4 40 <= lead < 50 & sub >= 35, 5 40 <= lead < 50 & 30 <= sub < 35 (same |eta_CM| <= 1.9 and dphi as the signal).
Axes (ROOT bin numbers, flow included): response = gen pT, gen eta, gen region (bin = region + 1), reco pT, reco eta,
reco region (bin = region); truth/miss = gen pT, gen eta, gen region; measured/fake TH3 = reco pT, reco eta, region.

Layout (plan H, analysis follow-up):
- rows: the Step 2 signal rows (reco region 1: native 40-50 GeV x 38 eta, then the kept reported cells), followed
  by control-region rows (reco region in ``cr_regions`` x merged reco pT bins ``cr_pt_edges`` x eta merged by
  ``cr_eta_merge`` inside |eta_CM| < 1.9); CR rows with no MC entry are dropped;
- fine truth columns, from which the free columns are grouped:
  reported cells (gen region 1, reported interval x eta), gen 40-50 region 1 per eta, and "out-of-signal" columns
  per (gen pT class, gen region class) with pT classes <30, 30-40, 40-50, each reported interval, >= last edge and
  region classes r0 (region 0), r23 (regions 2, 3), r45 (regions 4, 5), plus one 'signal other' column (gen region 1
  outside the reported grid).

With ``cr_regions=()`` and the Step 2 grouping (``groups(..., split=False)``) the model equals
``closure_step2.build_model`` on ``extended_flatten`` of the extended family (checked in the notebook and tests).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from hist_analysis.python import closure_step2 as S2
from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

REGION_CLASSES = {0: "r0", 1: "sig", 2: "r23", 3: "r23", 4: "r45", 5: "r45"}
CLASS_ORDER = ("r0", "r23", "r45")
LOW_PT_CLASSES = ((0.0, 30.0), (30.0, 40.0), (40.0, 50.0))
OOS_ETA_GROUPS = 4             # fine eta groups of out-of-signal columns (np.array_split of the 38 window bins;
                               # gen eta outside the window goes to the nearest edge group)
CR_PT_EDGES = (30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 100.0, 120.0, 1000.0)   # stream-aligned (80, 100, 120)


@dataclass
class Dense3:
    w: np.ndarray
    w2: np.ndarray
    edges: tuple


@dataclass
class RegionFamily:
    response: RB.Sparse
    truth: RB.Sparse
    miss: RB.Sparse
    measured: Dense3
    fake: Dense3
    source: str = ""


def _dense3(hist) -> Dense3:
    nx, ny, nz = hist.GetNbinsX(), hist.GetNbinsY(), hist.GetNbinsZ()
    w = np.zeros((nx + 2, ny + 2, nz + 2))
    w2 = np.zeros_like(w)
    for i in range(nx + 2):
        for j in range(ny + 2):
            for k in range(nz + 2):
                b = hist.GetBin(i, j, k)
                w[i, j, k] = hist.GetBinContent(b)
                w2[i, j, k] = hist.GetBinError(b) ** 2
    ax = (hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis())
    return Dense3(w, w2, tuple(RB._axis_edges(a) for a in ax))


def load_region_family(path, suffix: str = "JerDefExtra", cut: int = RB.CUT) -> RegionFamily:
    """``hUnfoldingRegion{Response,Truth,Miss,Measured,Fake}<suffix>_<cut>`` of one producer output."""
    import ROOT
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise OSError(path)
    try:
        get = lambda o: f.Get(f"hUnfoldingRegion{o}{suffix}_{cut}") or (_ for _ in ()).throw(
            KeyError(f"{path}: missing hUnfoldingRegion{o}{suffix}_{cut}"))
        fam = RegionFamily(RB.sparse_cells(get("Response")), RB.sparse_cells(get("Truth")),
                           RB.sparse_cells(get("Miss")), _dense3(get("Measured")), _dense3(get("Fake")), str(path))
    finally:
        f.Close()
    if fam.response.coords.shape[1] != 6:
        raise ValueError("expected a 6D region response")
    return fam


# --------------------------------------------------------------------------------------------------
# Layout


@dataclass
class RegionLayout:
    """Same fields as ``response_binning.ExtendedLayout`` plus the control-region rows (after the signal rows)."""
    migration: tuple
    truth: tuple
    measured: tuple
    fake: tuple
    row_labels: list
    column_labels: list
    n_reported: int
    n_eta: int
    n_signal_rows: int            # n_eta (40-50 block) + n_reported
    cr_rows: np.ndarray           # (n_cr, 3): region, CR pT bin, CR eta group
    cr_pt_edges: tuple
    fine: dict                    # fine column name -> index
    cr_select: np.ndarray         # mask over all CR rows (see region_flatten)


def region_flatten(fam: RegionFamily, pt_edges, *, cr_regions=(2, 3, 4, 5), cr_pt_edges=CR_PT_EDGES,
                   cr_eta_merge=2, window=RB.FIDUCIAL_ETA, cr_select=None) -> RegionLayout:
    """``cr_select``: boolean mask over all CR rows to keep (default: rows with MC entries). Pass the nominal
    layout's ``cr_select`` when flattening replicas or reweighted families so that every layout has the same rows."""
    r = fam.response
    pe, ee = r.edges[0], r.edges[1]
    nb_pt = len(pe) + 1
    eta_bins = RB.fiducial_eta_bins(ee, window)
    n_eta = len(eta_bins)
    eta_lut = -np.ones(len(ee) + 1, dtype=np.int64)
    eta_lut[eta_bins] = np.arange(n_eta)
    intervals = list(zip(pt_edges[:-1], pt_edges[1:]))
    n_int = len(intervals)
    n_rep = n_int * n_eta

    # ---- fine truth columns
    rep_pt = -np.ones(nb_pt, dtype=np.int64)
    for i, iv in enumerate(intervals):
        rep_pt[RB.bins_of(pe, iv)] = i
    low_pt = -np.ones(nb_pt, dtype=np.int64)
    low_pt[RB.bins_of(pe, (40.0, 50.0))] = 0
    # pT classes of out-of-signal columns: low classes, reported intervals, >= last edge (incl. overflow)
    pt_class = np.full(nb_pt, -1, dtype=np.int64)
    pt_class[: RB.bins_of(pe, LOW_PT_CLASSES[1])[0]] = 0                    # underflow .. 30
    for c, iv in enumerate(LOW_PT_CLASSES[1:], start=1):
        pt_class[RB.bins_of(pe, iv)] = c
    for i, iv in enumerate(intervals):
        pt_class[RB.bins_of(pe, iv)] = len(LOW_PT_CLASSES) + i
    above = int(np.argmin(np.abs(pe - intervals[-1][1]))) + 1
    pt_class[above:] = len(LOW_PT_CLASSES) + n_int
    n_pc = len(LOW_PT_CLASSES) + n_int + 1
    pc_label = ([f"<{LOW_PT_CLASSES[0][1]:g}"] + [f"{a:g}-{b:g}" for a, b in LOW_PT_CLASSES[1:]]
                + [f"{a:g}-{b:g}" for a, b in intervals] + [f">={intervals[-1][1]:g}"])
    base_low = n_rep
    base_oos = base_low + n_eta
    G = OOS_ETA_GROUPS
    col_other = base_oos + n_pc * len(CLASS_ORDER) * G
    n_cols = col_other + 1
    # eta group of every gen eta bin (window bins split as np.array_split; outside: nearest edge group)
    grp_of_window = np.concatenate([np.full(len(a), i) for i, a in enumerate(np.array_split(np.arange(n_eta), G))])
    ec_all = 0.5 * (ee[1:] + ee[:-1])
    eta_grp = np.zeros(len(ee) + 1, dtype=np.int64)
    for b in range(1, len(ee)):
        eta_grp[b] = grp_of_window[eta_lut[b]] if eta_lut[b] >= 0 else (0 if ec_all[b - 1] < 0 else G - 1)
    eta_grp[0], eta_grp[-1] = 0, G - 1
    labels = ([f"gen {a:g}-{b:g} eta{j}" for a, b in intervals for j in range(n_eta)]
              + [f"gen 40-50 eta{j}" for j in range(n_eta)]
              + [f"out-of-signal gen {pc_label[p]} {cl} e{q}" for p in range(n_pc) for cl in CLASS_ORDER
                 for q in range(G)]
              + ["signal other (flow)"])
    fine = {lab: i for i, lab in enumerate(labels)}
    cls_index = {c: i for i, c in enumerate(CLASS_ORDER)}
    region_cls = np.array([cls_index.get(REGION_CLASSES[g], -1) for g in range(6)])   # region -> class index

    def column(pt_bin, eta_bin, gen_region_bin):
        g = gen_region_bin - 1                                   # bin -> region
        e = eta_lut[eta_bin]
        rp, lf = rep_pt[pt_bin], low_pt[pt_bin]
        oos = base_oos + (pt_class[pt_bin] * len(CLASS_ORDER) + region_cls[np.clip(g, 0, 5)]) * G + eta_grp[eta_bin]
        sig = g == 1
        return np.where(~sig, oos,
               np.where((rp >= 0) & (e >= 0), rp * n_eta + e,
               np.where((lf >= 0) & (e >= 0), base_low + e, col_other)))

    # ---- rows: signal (reco region 1) then control regions
    reco_pt_sig = -np.ones(nb_pt, dtype=np.int64)
    reco_pt_sig[RB.bins_of(pe, (40.0, 50.0))] = 0
    for i, iv in enumerate(intervals):
        reco_pt_sig[RB.bins_of(pe, iv)] = i + 1
    n_sig = (n_int + 1) * n_eta
    cr_pt = -np.ones(nb_pt, dtype=np.int64)
    for i, iv in enumerate(zip(cr_pt_edges[:-1], cr_pt_edges[1:])):
        cr_pt[RB.bins_of(pe, iv)] = i
    n_crpt = len(cr_pt_edges) - 1
    n_ceta = int(np.ceil(n_eta / cr_eta_merge))
    reg_idx = -np.ones(7, dtype=np.int64)
    for i, g in enumerate(cr_regions):
        reg_idx[g] = i                                           # reco region bin == region
    n_cr_all = len(cr_regions) * n_crpt * n_ceta

    def row(pt_bin, eta_bin, reco_region_bin):
        e = eta_lut[eta_bin]
        sig = np.where((reco_region_bin == 1) & (reco_pt_sig[pt_bin] >= 0) & (e >= 0),
                       reco_pt_sig[pt_bin] * n_eta + e, -1)
        ri = reg_idx[np.clip(reco_region_bin, 0, 6)]
        cr = np.where((reco_region_bin != 1) & (ri >= 0) & (cr_pt[pt_bin] >= 0) & (e >= 0),
                      n_sig + (ri * n_crpt + cr_pt[pt_bin]) * n_ceta + e // cr_eta_merge, -1)
        return np.where(sig >= 0, sig, cr)

    n_rows_all = n_sig + n_cr_all
    rows = row(r.coords[:, 3], r.coords[:, 4], r.coords[:, 5])
    cols = column(r.coords[:, 0], r.coords[:, 1], r.coords[:, 2])
    ok = rows >= 0
    mig = (np.zeros((n_rows_all, n_cols)), np.zeros((n_rows_all, n_cols)))
    np.add.at(mig[0], (rows[ok], cols[ok]), r.w[ok])
    np.add.at(mig[1], (rows[ok], cols[ok]), r.w2[ok])
    t = fam.truth
    tc = column(t.coords[:, 0], t.coords[:, 1], t.coords[:, 2])
    tr = (np.bincount(tc, t.w, n_cols), np.bincount(tc, t.w2, n_cols))

    def rows_of(d: Dense3):
        xs, ys, zs = np.meshgrid(*(np.arange(s) for s in d.w.shape), indexing="ij")
        rr = row(xs.ravel(), ys.ravel(), zs.ravel())
        k = rr >= 0
        return (np.bincount(rr[k], d.w.ravel()[k], n_rows_all), np.bincount(rr[k], d.w2.ravel()[k], n_rows_all))

    meas, fake = rows_of(fam.measured), rows_of(fam.fake)
    # keep signal rows as they are (masking is done by the model); drop empty CR rows
    # CR rows: keep rows with MC n_eff >= RB.MIN_CELL_NEFF (the user's mask rule for 2D cells, 2026-11-29), so that
    # response replicas never leave a populated row with zero prediction
    neff = np.divide(meas[0][n_sig:] ** 2, meas[1][n_sig:], out=np.zeros(n_cr_all), where=meas[1][n_sig:] > 0)
    cr_keep = (neff >= RB.MIN_CELL_NEFF) if cr_select is None else np.asarray(cr_select, bool)
    sel = np.concatenate([np.ones(n_sig, bool), cr_keep])
    meta = np.array([(g, p, e) for g in cr_regions for p in range(n_crpt) for e in range(n_ceta)], dtype=np.int64)
    row_labels = ([f"reco 40-50 eta{j}" for j in range(n_eta)]
                  + [f"reco {a:g}-{b:g} eta{j}" for a, b in intervals for j in range(n_eta)]
                  + [f"CR{g} reco {cr_pt_edges[p]:g}-{cr_pt_edges[p + 1]:g} etagroup{e}" for g, p, e in meta])
    return RegionLayout((mig[0][sel], mig[1][sel]), tr, (meas[0][sel], meas[1][sel]), (fake[0][sel], fake[1][sel]),
                        [l for l, s in zip(row_labels, sel) if s], labels, n_rep, n_eta, n_sig,
                        meta.reshape(-1, 3)[cr_keep], tuple(cr_pt_edges), fine, cr_keep)


# --------------------------------------------------------------------------------------------------
# Free columns and model


def groups(lay: RegionLayout, keep, *, eta_groups=4, split=True, free_high=True, low_eta=False):
    """Free columns of B_CR. ``split=False`` reproduces the Step 2 G-layout (one failing 40-50, one gen<40).

    ``low_eta=True``: the failing 40-50 classes and the gen 30-40 r45 column are free per out-of-signal eta group
    (``OOS_ETA_GROUPS``) instead of eta-integrated, so the control-region rows can constrain their eta shape.
    """
    n, f = lay.n_eta, lay.fine
    kept = np.nonzero(np.asarray(keep, bool))[0]
    out = [("reported", lay.column_labels[j], [int(j)]) for j in kept]
    fid = [f[f"gen 40-50 eta{j}"] for j in range(n)]
    for members in np.array_split(np.array(fid), eta_groups):
        e0, e1 = members[0] - fid[0], members[-1] - fid[0] + 1
        lo, hi = RB.FIDUCIAL_ETA[0] + 0.1 * e0, RB.FIDUCIAL_ETA[0] + 0.1 * e1
        out.append(("fid4050", f"gen 40-50 selected, eta [{lo:.2f},{hi:.2f}]", [int(m) for m in members]))
    G = OOS_ETA_GROUPS
    one = lambda pc, cl, q: f[f"out-of-signal gen {pc} {cl} e{q}"]
    oos_list = lambda pc, cl: [one(pc, cl, q) for q in range(G)]      # eta-integrated
    if split:
        for cl in CLASS_ORDER:
            if low_eta:
                for q in range(G):
                    out.append(("fail4050", f"gen 40-50 {cl} e{q}", [one("40-50", cl, q)]))
            else:
                out.append(("fail4050", f"gen 40-50 {cl}", oos_list("40-50", cl)))
        if low_eta:
            for q in range(G):
                out.append(("underflow", f"gen 30-40 r45 e{q}", [one("30-40", "r45", q)]))
        else:
            out.append(("underflow", "gen 30-40 r45", oos_list("30-40", "r45")))
        out.append(("underflow", "gen 30-40 r0+r23", oos_list("30-40", "r0") + oos_list("30-40", "r23")))
        out.append(("underflow", "gen <30", [j for cl in CLASS_ORDER for j in oos_list("<30", cl)]))
        if free_high:
            # failing pairs with gen >= 50 that sit in the CR phase space at gen level (regions 2, 3)
            ivs = list(dict.fromkeys(l.split(" ")[2] for l in lay.column_labels
                                     if l.startswith("out-of-signal gen ") and " r23 " in l))
            ivs = [iv for iv in ivs if iv not in ("<30", "30-40", "40-50")]
            blocks = [("50-60",), ("60-70",), ("70-80",), ("80-90", "90-100"), None]
            used = set()
            for b in blocks:
                members = [iv for iv in ivs if (b is None and iv not in used) or (b is not None and iv in b)]
                used.update(members)
                if members:
                    out.append(("failhigh", f"gen {members[0].split('-')[0]}+ r23" if b is None else
                                f"gen {'+'.join(members)} r23", [j for iv in members for j in oos_list(iv, "r23")]))
    else:
        out.append(("fail4050", "gen 40-50 failing selection", [j for cl in CLASS_ORDER for j in oos_list("40-50", cl)]))
        out.append(("underflow", "gen <40 (underflow)",
                    [j for pc in ("<30", "30-40") for cl in CLASS_ORDER for j in oos_list(pc, cl)]))
    return out


def build_model(lay: RegionLayout, keep, grp, *, use_cr=True) -> S2.Step2Model:
    """Same construction as ``closure_step2.build_model``; rows = signal rows (+ CR rows when ``use_cr``)."""
    n = lay.n_eta
    kept = np.nonzero(np.asarray(keep, bool))[0]
    rows = np.concatenate([np.arange(n), n + kept]
                          + ([lay.n_signal_rows + np.arange(len(lay.cr_rows))] if use_cr else []))
    mig, t = lay.migration[0], lay.truth[0]
    free = [j for _, _, js in grp for j in js]
    if len(set(free)) != len(free):
        raise ValueError("a fine column is used by two free columns")
    fixed = [j for j in range(mig.shape[1]) if j not in set(free)]
    kernel = np.zeros((len(rows), len(grp)))
    prior = np.zeros(len(grp))
    for c, (_, _, js) in enumerate(grp):
        prior[c] = t[js].sum()
        if prior[c] > 0:
            kernel[:, c] = mig[np.ix_(rows, js)].sum(1) / prior[c]
    background = mig[np.ix_(rows, fixed)].sum(1) + lay.fake[0][rows]
    return S2.Step2Model(kernel, background, prior, lay.measured[0][rows], lay.measured[1][rows], rows, grp,
                         np.array([k for k, _, _ in grp]), [l for _, l, _ in grp], kept, n, fixed)


def row_weights(model: S2.Step2Model, lay: RegionLayout, edges, data_counts):
    """Per-row data-like weights (rule of ``mc_closure.stream_weights``): w_s = MC expected yield of the signal rows
    in stream s / data count of stream s, assigned by the row's reco pT_ave. CR rows take the weight of the stream
    containing their reco pT (the ratio is a luminosity ratio; CR data counts are not needed)."""
    rows = np.asarray(model.rows)
    sig = rows < lay.n_signal_rows
    n = model.n_eta
    pt = np.empty(len(rows))
    pt[sig] = np.where(rows[sig] < n, 40.0, np.asarray(edges, float)[np.maximum(rows[sig] - n, 0) // n])
    cr = lay.cr_rows[rows[~sig] - lay.n_signal_rows]
    pt[~sig] = np.asarray(lay.cr_pt_edges)[cr[:, 1]]
    w = np.full(len(rows), np.nan)
    for s, lo, hi in MC.TRIGGER_STREAMS:
        in_s = (pt >= lo) & (pt < hi)
        per = model.measured[in_s & sig].sum() / data_counts[s]
        w[in_s] = per
    if not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError("a row has no trigger stream")
    return w


# --------------------------------------------------------------------------------------------------
# Pseudo-data


def _centres(edges):
    return MC._centres(edges)


def reweight(fam: RegionFamily, weight_fn, *, renormalise: bool) -> RegionFamily:
    """Pair-by-pair reweighting as ``mc_closure.reweight_family``: w(gen pT centre, gen eta centre, category) with
    category 2 = gen region 1 (fiducial), 1 otherwise. Fakes unchanged; measured rebuilt from the response."""
    r = fam.response
    pc, ec = _centres(r.edges[0]), _centres(r.edges[1])
    cat = lambda gbin: np.where(gbin - 1 == 1, 2, 1)
    wr = weight_fn(pc[r.coords[:, 0]], ec[r.coords[:, 1]], cat(r.coords[:, 2]))
    wt = weight_fn(pc[fam.truth.coords[:, 0]], ec[fam.truth.coords[:, 1]], cat(fam.truth.coords[:, 2]))
    wm = weight_fn(pc[fam.miss.coords[:, 0]], ec[fam.miss.coords[:, 1]], cat(fam.miss.coords[:, 2]))
    scale = fam.truth.w.sum() / (fam.truth.w * wt).sum() if renormalise else 1.0
    s = lambda sp, w: RB.Sparse(sp.coords, sp.w * w * scale, sp.w2 * (w * scale) ** 2, sp.edges)
    resp = s(r, wr)
    mw, mw2 = RB.project(resp, (3, 4, 5), fam.measured.w.shape)
    meas = Dense3(mw + fam.fake.w, mw2 + fam.fake.w2, fam.measured.edges)
    return RegionFamily(resp, s(fam.truth, wt), s(fam.miss, wm), meas, fam.fake, fam.source)


def replica(fam: RegionFamily, rng) -> RegionFamily:
    """Response-statistics replica (as ``mc_closure.replica_family``): response, miss and fake cells redrawn."""
    r = fam.response
    rw, _ = MC._scaled_poisson(r.w, r.w2, rng)
    mw, _ = MC._scaled_poisson(fam.miss.w, fam.miss.w2, rng)
    fw = rng.poisson(np.divide(fam.fake.w ** 2, fam.fake.w2, out=np.zeros_like(fam.fake.w), where=fam.fake.w2 > 0)) \
        * np.divide(fam.fake.w2, fam.fake.w, out=np.zeros_like(fam.fake.w), where=fam.fake.w > 0)
    resp = RB.Sparse(r.coords, rw, r.w2, r.edges)
    miss = RB.Sparse(fam.miss.coords, mw, fam.miss.w2, fam.miss.edges)
    tcoords = np.concatenate([r.coords[:, [0, 1, 2]], fam.miss.coords])
    tw, tw2 = np.concatenate([rw, mw]), np.concatenate([r.w2, fam.miss.w2])
    dims = [len(e) + 1 for e in fam.truth.edges]
    flat = np.ravel_multi_index(tuple(tcoords.T), dims)
    uniq, inv = np.unique(flat, return_inverse=True)
    truth = RB.Sparse(np.array(np.unravel_index(uniq, dims)).T, np.bincount(inv, tw, len(uniq)),
                      np.bincount(inv, tw2, len(uniq)), fam.truth.edges)
    mm = RB.project(resp, (3, 4, 5), fam.measured.w.shape)
    fake = Dense3(fw, fam.fake.w2, fam.fake.edges)
    return RegionFamily(resp, truth, miss, Dense3(mm[0] + fw, mm[1] + fam.fake.w2, fam.measured.edges), fake,
                        fam.source)


# --------------------------------------------------------------------------------------------------
# Step 3 interface: the control-region model 'B_CR' (eta-resolved low columns, signal + CR rows)

B_CR_GROUPS = dict(split=True, low_eta=True, free_high=True)


def build_b_cr(rl: RegionLayout, keep) -> S2.Step2Model:
    return build_model(rl, keep, groups(rl, keep, **B_CR_GROUPS), use_cr=True)


def pseudo_y(model: S2.Step2Model, rf: RegionFamily, edges, weight_fn, renormalise, cr_select):
    """Measured rows of the pseudo-data (region family reweighted pair by pair) on ``model``'s rows."""
    pl = region_flatten(reweight(rf, weight_fn, renormalise=renormalise), edges, cr_select=cr_select)
    return pl.measured[0][model.rows]


def paired_spread(rf: RegionFamily, rl: RegionLayout, edges, keep, fake_model, weights, n, seed_replicas, seed_toys,
                  k_grid):
    """As ``closure_step3.paired_spread`` for B_CR: region-family response replicas (same seeds, but a different
    random stream than the extended-family replicas of the other models) and data-like toys on the B_CR rows."""
    from hist_analysis.python import closure_step3 as S3
    nominal = build_b_cr(rl, keep)
    rmap = S3.reported_map(nominal, rl)
    rng_r, rng_t = np.random.default_rng(seed_replicas), np.random.default_rng(seed_toys)
    tot, resp, dat = [], [], []
    for _ in range(n):
        rr = region_flatten(replica(rf, rng_r), edges, cr_select=rl.cr_select)
        rm = build_b_cr(rr, keep)
        rrmap = S3.reported_map(rm, rr)
        yt = S3.toy(nominal.measured, weights, rng_t)
        tot.append(S3.reported_values(rm, rrmap, S3.unfold_grid(rm, yt, fake_model, k_grid)))
        resp.append(S3.reported_values(rm, rrmap, S3.unfold_grid(rm, nominal.measured, fake_model, k_grid)))
        dat.append(S3.reported_values(nominal, rmap, S3.unfold_grid(nominal, yt, fake_model, k_grid)))
    return S3.Spread(np.array(tot), np.array(resp), np.array(dat))


# --------------------------------------------------------------------------------------------------
# Data control-region rows (B_CR on data; user 2026-12-10: "Add required changes")


DATA_REGION_KEY = "hRecoDijetPtEtaCMRegion"


def has_data_regions(data_paths: dict, key: str = DATA_REGION_KEY) -> bool:
    """True if every trigger-stream data file holds the data-only region histogram (producer, data path)."""
    import ROOT
    for p in data_paths.values():
        f = ROOT.TFile.Open(str(p), "READ")
        try:
            if not f or f.IsZombie() or not f.Get(key):
                return False
        finally:
            if f:
                f.Close()
    return True


def data_stream_scales(fam: RB.Family, data_paths: dict, key=f"hRecoDijetPtEtaCM_{RB.CUT}", low_reco=(40.0, 50.0),
                       window=RB.FIDUCIAL_ETA):
    """{stream: MC measured / data yield} in the stream's (pT_ave, eta) range: the per-stream factor of
    ``closure_step3.data_equivalent_reco`` (same key, ranges and eta window), so CR rows share the signal rows' scale."""
    import ROOT
    mc = fam.measured.w
    pe, ee = np.asarray(fam.measured.xedges, float), np.asarray(fam.measured.yedges, float)
    pc, ec = 0.5 * (pe[1:] + pe[:-1]), 0.5 * (ee[1:] + ee[:-1])
    in_eta = np.zeros(len(ee) + 1, bool)
    in_eta[1:-1] = (ec > window[0]) & (ec < window[1])
    out = {}
    for s, lo, hi in MC.TRIGGER_STREAMS:
        f = ROOT.TFile.Open(str(data_paths[s]), "READ")
        try:
            h = f.Get(key)
            d = np.array([[h.GetBinContent(i, j) for j in range(len(ee) + 1)] for i in range(len(pe) + 1)])
        finally:
            f.Close()
        lo_pt = low_reco[0] if s == "MinimumBias" else lo
        in_pt = np.zeros(len(pe) + 1, bool)
        in_pt[1:-1] = (pc > lo_pt) & (pc < hi)
        sel = np.outer(in_pt, in_eta)
        out[s] = float(mc[sel].sum() / d[sel].sum())
    return out


def data_region_family(rf: RegionFamily, fam: RB.Family, data_paths: dict, key: str = DATA_REGION_KEY) -> RegionFamily:
    """``rf`` with its measured TH3 replaced by the trigger-stitched data (pT_ave, eta_CM, reco region) in MC units.

    Each stream contributes its pT_ave range (``mc_closure.TRIGGER_STREAMS``, by bin centre; MinimumBias from 0 so the
    30-40 GeV CR rows come from MinimumBias) scaled by ``data_stream_scales`` -- the same factor as the signal rows of
    ``closure_step3.data_equivalent_reco``. Variance = sumw2 x scale^2. Region 1 of the data histogram equals
    hRecoDijetPtEtaCM (producer contract, tests/test_unfolding_region.C), so the signal rows of the result reproduce
    the signal-row data input (checked by the caller)."""
    import ROOT
    scales = data_stream_scales(fam, data_paths)
    ref = rf.measured
    w, w2 = np.zeros_like(ref.w), np.zeros_like(ref.w2)
    pe = np.asarray(ref.edges[0], float)
    pc = np.concatenate([[-np.inf], 0.5 * (pe[1:] + pe[:-1]), [np.inf]])
    for s, lo, hi in MC.TRIGGER_STREAMS:
        f = ROOT.TFile.Open(str(data_paths[s]), "READ")
        try:
            h = f.Get(key)
            if not h:
                raise KeyError(f"{data_paths[s]}: missing {key}")
            d = _dense3(h)
        finally:
            f.Close()
        if d.w.shape != ref.w.shape or not all(np.allclose(a, b) for a, b in zip(d.edges, ref.edges)):
            raise ValueError(f"{data_paths[s]}: {key} binning differs from the MC region measured histogram")
        sel = (pc >= lo) & (pc < hi)
        w[sel] = d.w[sel] * scales[s]
        w2[sel] = d.w2[sel] * scales[s] ** 2
    return RegionFamily(rf.response, rf.truth, rf.miss, Dense3(w, w2, ref.edges), rf.fake, f"data:{key}")
