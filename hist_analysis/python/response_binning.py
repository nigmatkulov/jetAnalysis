"""Step 04: response bookkeeping, purity/stability, pT_ave merging rule and split-half errors (R1).

Inputs are the extended same-event objects written by ``processForestSimple.C``
(``hUnfoldingExtended{Response,Truth,MatchedTruth,Miss,Measured,MatchedMeasured,Fake}<suffix>_<cut>``)
for the nominal response (suffix ``""``, ``ControlledSample``, ``StudiedSample``) and the smeared-gen
response (``SmearedGen``, ``SmearedGenControlledSample``, ``SmearedGenStudiedSample``).
The 5D response axes are (gen pT_ave, gen eta_CM, reco pT_ave, reco eta_CM, truth category), with
category 1 = gen pair outside the selection and 2 = gen pair selected (fiducial).

Definitions (plan ``review/Claude_step04_response_binning_plan.md``, sections 3, 12, 13):

- purity(I)    = R_II / M_I, with M_I the full measured yield in reco interval I (``Measured``: every
  selected reco pair, including category-1 truth and gen sideband inflow);
- stability(I) = R_II / sum_i R_iI, migration-only (all reco cells of fiducial truth in I, flow included);
- efficiency(I) = sum_i R_iI / T_I; category-1 inflow(I) = R(cat 1 -> I) / M_I;
- R_II: fiducial truth with gen in I and reco in I, both eta_CM inside the fiducial eta range.

The smeared-gen objects are filled with w*k/20 per measured cell, while Truth (w), MatchedTruth
(w*nPass/20) and Miss (w*(20-nPass)/20) are separate fills (``processForestSimple.C`` fill of the
smeared-gen response). Their contents obey the exact identities, but their Sumw2 obey inequalities only.

Split-half (R1). With the producer's per-event Bernoulli split (design probability f = 0.6, all replicas
of one event in the same half) and a linear statistic Y = A + B, D = A/f - B/(1-f) satisfies
E[f(1-f) D^2 | events] = sum_e y_e^2 exactly for any weights, where y_e is the event's total contribution
to Y. This is the variance including the replica cross terms. It needs the design f, not the realised
fraction.
"""

from __future__ import annotations

import hashlib
from array import array
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

CUT = 4                       # processForestSimple.C etaCuts index for |eta_CM| <= 1.9
FIDUCIAL_ETA = (-1.9, 1.9)
SPLIT_FRACTION = 0.60         # processForestSimple.C: std::bernoulli_distribution fillControlledSample(0.60)
REPLICAS = 20
SUFFIXES = {
    ("nominal", "full"): "", ("nominal", "controlled"): "ControlledSample",
    ("nominal", "studied"): "StudiedSample",
    ("smeared_gen", "full"): "SmearedGen", ("smeared_gen", "controlled"): "SmearedGenControlledSample",
    ("smeared_gen", "studied"): "SmearedGenStudiedSample",
    # Eta-dependent-resolution companion of the standard family. The 60/40 split copies exist only in productions
    # from 2026-12-10 on (same per-event flag as the nominal split, processForestSimple.C).
    ("jer_def_extra", "full"): "JerDefExtra", ("jer_def_extra", "controlled"): "JerDefExtraControlledSample",
    ("jer_def_extra", "studied"): "JerDefExtraStudiedSample",
}
OBJECTS = ("Response", "Truth", "MatchedTruth", "Miss", "Measured", "MatchedMeasured", "Fake")
PAIR_KEYS = ("hRecoDijetPtEtaCMMatchedGenSelected", "hRecoDijetPtEtaCMMatchedGenFound",
             "hRecoDijetPtEtaCMSelectedGenNotFound", "hGenDijetPtEtaCMMatchedRecoSelected",
             "hGenDijetPtEtaCMSelectedRecoFound", "hGenDijetPtEtaCMSelectedRecoNotFound")


@dataclass(frozen=True)
class Thresholds:
    """User decisions of 2026-11-29 (plan sections 13-14).

    The first-interval category-1 inflow cap (initially 10%) cannot be met with the edge at 50 GeV
    (native 50-60 GeV inflow 30.5%); the user chose no cap (1.0). Inflow is reported per interval.
    """

    purity: float = 0.5
    stability: float = 0.5
    max_relative_stat: float = 0.01
    first_low_edge: float = 50.0
    first_max_category1_inflow: float = 1.0
    high_edge: float = 1000.0
    # Data trigger-stream boundaries (MB < 80, Jet60 80-100, Jet80 100-120, Jet100 >= 120 GeV;
    # dijet_unfolding_workflow.stitched_data): intervals never cross them (user decision 2026-11-29).
    forced_edges: tuple = (80.0, 100.0, 120.0)


# --------------------------------------------------------------------------------------------------
# Loading


@dataclass
class Sparse:
    """Filled cells of a THnSparse: integer bin coordinates (ROOT numbering, flow included), w, w2."""

    coords: np.ndarray        # (n_cells, n_dim) int
    w: np.ndarray
    w2: np.ndarray
    edges: tuple              # per axis, numpy edges


@dataclass
class Dense2:
    """TH2 contents and Sumw2 including flow bins, shape (nx + 2, ny + 2)."""

    w: np.ndarray
    w2: np.ndarray
    xedges: np.ndarray
    yedges: np.ndarray


@dataclass
class Family:
    """All extended objects of one response kind and partition."""

    kind: str
    partition: str
    response: Sparse
    truth: Sparse
    matched_truth: Sparse
    miss: Sparse
    measured: Dense2
    matched_measured: Dense2
    fake: Dense2
    source: str = ""


def _axis_edges(axis):
    return np.array([axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)], float)


def sparse_cells(hist) -> Sparse:
    """Every filled cell of a THnSparse, with its Sumw2 (``GetBinError2``)."""
    if not hist.InheritsFrom("THnSparse") or not hist.GetCalculateErrors():
        raise ValueError(f"{hist.GetName()}: expected a THnSparse with Sumw2")
    ndim = hist.GetNdimensions()
    for i in range(ndim):
        if hist.GetAxis(i).TestBit(hist.GetAxis(i).kAxisRange):
            raise ValueError(f"{hist.GetName()}: active axis range on axis {i}")
    n = hist.GetNbins()
    coords = np.zeros((n, ndim), dtype=np.int64)
    w, w2 = np.zeros(n), np.zeros(n)
    c = array("i", [0] * ndim)
    for i in range(n):
        w[i] = hist.GetBinContent(i, c)
        w2[i] = hist.GetBinError2(i)
        coords[i] = c
    if not (np.isfinite(w).all() and np.isfinite(w2).all()) or np.any(w2 < 0):
        raise ValueError(f"{hist.GetName()}: non-finite or negative cells")
    return Sparse(coords, w, w2, tuple(_axis_edges(hist.GetAxis(i)) for i in range(ndim)))


def dense2(hist) -> Dense2:
    nx, ny = hist.GetNbinsX(), hist.GetNbinsY()
    if not hist.GetSumw2N():
        raise ValueError(f"{hist.GetName()}: expected Sumw2")
    w = np.array([[hist.GetBinContent(i, j) for j in range(ny + 2)] for i in range(nx + 2)])
    w2 = np.array([[hist.GetBinError(i, j) ** 2 for j in range(ny + 2)] for i in range(nx + 2)])
    return Dense2(w, w2, _axis_edges(hist.GetXaxis()), _axis_edges(hist.GetYaxis()))


def key(obj: str, kind: str, partition: str, cut: int = CUT) -> str:
    return f"hUnfoldingExtended{obj}{SUFFIXES[(kind, partition)]}_{cut}"


def load_family(path, kind: str, partition: str, cut: int = CUT) -> Family:
    import ROOT
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise OSError(path)
    try:
        objs = {}
        for name in OBJECTS:
            k = key(name, kind, partition, cut)
            h = f.Get(k)
            if not h:
                raise KeyError(f"{path}: missing {k}")
            objs[name] = h
        fam = Family(
            kind, partition, sparse_cells(objs["Response"]), sparse_cells(objs["Truth"]),
            sparse_cells(objs["MatchedTruth"]), sparse_cells(objs["Miss"]), dense2(objs["Measured"]),
            dense2(objs["MatchedMeasured"]), dense2(objs["Fake"]), str(path))
    finally:
        f.Close()
    r = fam.response
    if r.coords.shape[1] != 5 or len(r.edges[4]) != 3:
        raise ValueError("Expected a 5D response with two truth categories")
    for s in (fam.truth, fam.matched_truth, fam.miss):
        for a, b in zip(s.edges, (r.edges[0], r.edges[1], r.edges[4])):
            np.testing.assert_array_equal(a, b)
    for d in (fam.measured, fam.matched_measured, fam.fake):
        np.testing.assert_array_equal(d.xedges, r.edges[2])
        np.testing.assert_array_equal(d.yedges, r.edges[3])
    return fam


def load_pair_diagnostics(path, cut: int = CUT, suffix: str = "") -> dict:
    import ROOT
    f = ROOT.TFile.Open(str(path), "READ")
    try:
        out = {}
        for k in PAIR_KEYS:
            h = f.Get(f"{k}{suffix}_{cut}")
            if not h:
                raise KeyError(f"{path}: missing {k}{suffix}_{cut}")
            out[k] = dense2(h)
        cls = f.Get(f"hUnfoldingPairClassification_{cut}")
        out["classification"] = ({cls.GetXaxis().GetBinLabel(i): cls.GetBinContent(i)
                                  for i in range(1, cls.GetNbinsX() + 1)} if cls else {})
        return out
    finally:
        f.Close()


def sha256(path, chunk=1 << 24) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while block := fh.read(chunk):
            h.update(block)
    return h.hexdigest()


# --------------------------------------------------------------------------------------------------
# Dense projections


def project(sparse: Sparse, dims, shape=None):
    """Sum w and w2 of a sparse object onto the given axes (flow bins included)."""
    dims = tuple(dims)
    if shape is None:
        shape = tuple(len(sparse.edges[d]) + 1 for d in dims)
    w, w2 = np.zeros(shape), np.zeros(shape)
    idx = tuple(sparse.coords[:, d] for d in dims)
    np.add.at(w, idx, sparse.w)
    np.add.at(w2, idx, sparse.w2)
    return w, w2


def fiducial_eta_bins(edges, window=FIDUCIAL_ETA) -> np.ndarray:
    """ROOT bin numbers whose full width lies inside the window."""
    low, high = edges[:-1], edges[1:]
    inside = (low >= window[0] - 1e-9) & (high <= window[1] + 1e-9)
    return np.nonzero(inside)[0] + 1


# --------------------------------------------------------------------------------------------------
# Bookkeeping identities


@dataclass
class Check:
    name: str
    value: float
    tolerance: float
    kind: str = "max relative difference"

    @property
    def passed(self) -> bool:
        return bool(np.isfinite(self.value) and self.value <= self.tolerance)


def _relative(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    scale = np.maximum(np.abs(a), np.abs(b))
    if not np.any(scale > 0):
        return 0.0
    return float(np.max(np.where(scale > 0, np.abs(a - b) / np.where(scale > 0, scale, 1), 0)))


def _deficit(larger, smaller):
    """Largest relative amount by which ``larger`` falls below ``smaller`` (0 if the inequality holds)."""
    larger, smaller = np.asarray(larger, float), np.asarray(smaller, float)
    scale = np.maximum(np.abs(larger), np.abs(smaller))
    d = np.where(scale > 0, (smaller - larger) / np.where(scale > 0, scale, 1), 0)
    return float(max(0.0, np.max(d)))


def identities(fam: Family, rtol: float = 1e-12) -> list[Check]:
    """B1/B2 (and SG variants) for one family. Contents exact; SG Sumw2 as inequalities."""
    r = fam.response
    t = project(fam.truth, (0, 1, 2))
    mt = project(fam.matched_truth, (0, 1, 2))
    miss = project(fam.miss, (0, 1, 2))
    shape3 = t[0].shape
    rt = project(r, (0, 1, 4), shape3)
    rm = project(r, (2, 3), fam.measured.w.shape)
    p = f"{fam.kind}/{fam.partition}"
    checks = [
        Check(f"{p} B1 Truth = MatchedTruth + Miss (w)", _relative(t[0], mt[0] + miss[0]), rtol),
        Check(f"{p} B1 MatchedTruth = proj(Response) (w)", _relative(mt[0], rt[0]), rtol),
        Check(f"{p} B2 Measured = MatchedMeasured + Fake (w)",
              _relative(fam.measured.w, fam.matched_measured.w + fam.fake.w), rtol),
        Check(f"{p} B2 MatchedMeasured = proj(Response) (w)", _relative(fam.matched_measured.w, rm[0]), rtol),
        Check(f"{p} B2 Measured = MatchedMeasured + Fake (Sumw2)",
              _relative(fam.measured.w2, fam.matched_measured.w2 + fam.fake.w2), rtol),
        Check(f"{p} B2 MatchedMeasured = proj(Response) (Sumw2)",
              _relative(fam.matched_measured.w2, rm[1]), rtol),
    ]
    if fam.kind in ("nominal", "jer_def_extra"):
        checks += [
            Check(f"{p} B1 Truth = MatchedTruth + Miss (Sumw2)", _relative(t[1], mt[1] + miss[1]), rtol),
            Check(f"{p} B1 MatchedTruth = proj(Response) (Sumw2)", _relative(mt[1], rt[1]), rtol),
        ]
    else:
        checks += [
            Check(f"{p} B5 Sumw2(Truth) >= Sumw2(MatchedTruth) + Sumw2(Miss)",
                  _deficit(t[1], mt[1] + miss[1]), rtol, "max relative violation"),
            Check(f"{p} B5 Sumw2(MatchedTruth) >= sum Sumw2(Response)",
                  _deficit(mt[1], rt[1]), rtol, "max relative violation"),
            Check(f"{p} B5 Fake is empty", float(np.max(np.abs(fam.fake.w))) if fam.fake.w.size else 0.0,
                  0.0, "max |content|"),
        ]
    return checks


def partition_checks(full: Family, controlled: Family, studied: Family, rtol: float = 1e-12) -> list[Check]:
    """B3: full = controlled + studied for every object (contents and Sumw2)."""
    out = []
    p = f"{full.kind}"
    # The 5D response is compared cell by cell (a dense 5D array would be too large).
    out += _sparse_sum_check(p, full.response, controlled.response, studied.response, rtol)
    for attr in ("truth", "matched_truth", "miss"):
        dims = (0, 1, 2)
        a = project(getattr(full, attr), dims)
        b = project(getattr(controlled, attr), dims, a[0].shape)
        c = project(getattr(studied, attr), dims, a[0].shape)
        out.append(Check(f"{p} B3 {attr} full = controlled + studied (w)", _relative(a[0], b[0] + c[0]), rtol))
        out.append(Check(f"{p} B3 {attr} full = controlled + studied (Sumw2)", _relative(a[1], b[1] + c[1]), rtol))
    for attr in ("measured", "matched_measured", "fake"):
        a, b, c = getattr(full, attr), getattr(controlled, attr), getattr(studied, attr)
        out.append(Check(f"{p} B3 {attr} full = controlled + studied (w)", _relative(a.w, b.w + c.w), rtol))
        out.append(Check(f"{p} B3 {attr} full = controlled + studied (Sumw2)", _relative(a.w2, b.w2 + c.w2), rtol))
    return out


def _flat(s: Sparse):
    dims = [len(e) + 1 for e in s.edges]
    return np.ravel_multi_index(tuple(s.coords.T), dims)


def _sparse_sum_check(p, full: Sparse, a: Sparse, b: Sparse, rtol):
    keys = np.concatenate([_flat(full), _flat(a), _flat(b)])
    uniq, inv = np.unique(keys, return_inverse=True)
    n0, n1 = len(full.w), len(full.w) + len(a.w)
    out = []
    for label, arr in (("w", (full.w, a.w, b.w)), ("Sumw2", (full.w2, a.w2, b.w2))):
        f, s = np.zeros(len(uniq)), np.zeros(len(uniq))
        np.add.at(f, inv[:n0], arr[0])
        np.add.at(s, inv[n0:n1], arr[1])
        np.add.at(s, inv[n1:], arr[2])
        out.append(Check(f"{p} B3 response full = controlled + studied ({label})", _relative(f, s), rtol))
    return out


def truth_equality(nominal: Family, smeared: Family) -> list[Check]:
    """B4: smeared-gen Truth equals nominal Truth, and SG MatchedTruth + Miss = nominal Truth (contents)."""
    a = project(nominal.truth, (0, 1, 2))
    b = project(smeared.truth, (0, 1, 2), a[0].shape)
    mt = project(smeared.matched_truth, (0, 1, 2), a[0].shape)
    ms = project(smeared.miss, (0, 1, 2), a[0].shape)
    p = f"{smeared.partition}"
    return [Check(f"{p} B4 SG Truth = nominal Truth (w)", _relative(a[0], b[0]), 0.0),
            Check(f"{p} B4 SG Truth = nominal Truth (Sumw2)", _relative(a[1], b[1]), 0.0),
            Check(f"{p} B4 SG MatchedTruth + SG Miss = nominal Truth (w)", _relative(a[0], mt[0] + ms[0]), 1e-12)]


def pair_checks(pairs: dict, nominal: Family, rtol: float = 1e-12) -> list[Check]:
    """B7: the pair-diagnostic partitions add up to the selected reco and gen pairs."""
    reco = sum(pairs[k].w for k in PAIR_KEYS[:3])
    gen = sum(pairs[k].w for k in PAIR_KEYS[3:])
    t = project(nominal.truth, (0, 1, 2))[0][:, :, 2]
    return [Check(f"{nominal.partition} B7 reco pair classes = Measured (w)", _relative(reco, nominal.measured.w), rtol),
            Check(f"{nominal.partition} B7 gen pair classes = Truth category 2 (w)", _relative(gen, t), rtol)]


def direct_fill_checks(path, nominal: Family, cut: int = CUT, rtol: float = 2e-7) -> list[Check]:
    """B6: extended projections against the direct-fill 2D histograms (nominal only, existing 2e-7).

    The standard extended family (suffix "") pairs with ``hRecoDijetPtEtaCMJerDefUnfold`` for either
    value of ``useEtaDependentJER`` (README: the switch sets the resolution of the standard family).
    """
    import ROOT
    f = ROOT.TFile.Open(str(path), "READ")
    try:
        gen, reco = f.Get(f"hGenDijetPtEtaCM_{cut}"), f.Get(f"hRecoDijetPtEtaCMJerDefUnfold_{cut}")
        if not gen or not reco:
            raise KeyError(f"{path}: direct-fill histograms missing")
        g, r = dense2(gen), dense2(reco)
    finally:
        f.Close()
    t = project(nominal.truth, (0, 1, 2))
    out = []
    if g.w.shape == t[0][:, :, 2].shape and np.array_equal(g.xedges, nominal.truth.edges[0]):
        out.append(Check("B6 Truth category 2 = hGenDijetPtEtaCM (w)", _relative(g.w, t[0][:, :, 2]), rtol))
    if r.w.shape == nominal.measured.w.shape and np.array_equal(r.xedges, nominal.measured.xedges):
        out.append(Check("B6 Measured = hRecoDijetPtEtaCMJerDefUnfold (w)", _relative(r.w, nominal.measured.w), rtol))
    if not out:
        raise ValueError("Direct-fill histograms have different binning; B6 not evaluated")
    return out


# --------------------------------------------------------------------------------------------------
# Native pT tables (eta integrated inside the fiducial eta range)


@dataclass
class NativeTables:
    """Eta-integrated tables on the native pT axis (ROOT bin numbers, flow included).

    rr[g, r]: fiducial truth (category 2), gen eta and reco eta fiducial; c1[r]: category-1 inflow
    into reco eta fiducial; column[g]: all reco cells of fiducial truth (migration-stability denominator);
    truth[g]: fiducial truth incl. misses; measured[r]: Measured, reco eta fiducial; fake[r]: Fake.
    Each entry is (w, w2).
    """

    pt_edges: np.ndarray
    rr: tuple
    column: tuple
    truth: tuple
    measured: tuple
    category1: tuple
    fake: tuple


def native_tables(fam: Family, window=FIDUCIAL_ETA) -> NativeTables:
    r = fam.response
    ptn = len(r.edges[0]) + 1
    gen_eta = np.isin(r.coords[:, 1], fiducial_eta_bins(r.edges[1], window))
    reco_eta = np.isin(r.coords[:, 3], fiducial_eta_bins(r.edges[3], window))
    cat2 = r.coords[:, 4] == 2
    cat1 = r.coords[:, 4] == 1

    def acc(mask, dims, shape):
        w, w2 = np.zeros(shape), np.zeros(shape)
        idx = tuple(r.coords[mask, d] for d in dims)
        np.add.at(w, idx, r.w[mask])
        np.add.at(w2, idx, r.w2[mask])
        return w, w2

    rr = acc(cat2 & gen_eta & reco_eta, (0, 2), (ptn, ptn))
    column = acc(cat2 & gen_eta, (0,), (ptn,))
    c1 = acc(cat1 & reco_eta, (2,), (ptn,))
    t = fam.truth
    tmask = (t.coords[:, 2] == 2) & np.isin(t.coords[:, 1], fiducial_eta_bins(t.edges[1], window))
    tw, tw2 = np.zeros(ptn), np.zeros(ptn)
    np.add.at(tw, t.coords[tmask, 0], t.w[tmask])
    np.add.at(tw2, t.coords[tmask, 0], t.w2[tmask])
    ye = fiducial_eta_bins(fam.measured.yedges, window)
    meas = (fam.measured.w[:, ye].sum(1), fam.measured.w2[:, ye].sum(1))
    fake = (fam.fake.w[:, ye].sum(1), fam.fake.w2[:, ye].sum(1))
    return NativeTables(r.edges[0], rr, column, (tw, tw2), meas, c1, fake)


def bins_of(edges, interval) -> np.ndarray:
    """ROOT bin numbers of the native bins exactly covering ``interval``; raises if misaligned."""
    lo, hi = interval
    i0 = int(np.argmin(np.abs(edges - lo)))
    i1 = int(np.argmin(np.abs(edges - hi)))
    if abs(edges[i0] - lo) > 1e-9 or abs(edges[i1] - hi) > 1e-9 or i1 <= i0:
        raise ValueError(f"Interval {interval} is not aligned with the native pT edges")
    return np.arange(i0 + 1, i1 + 1)


@dataclass
class IntervalMetrics:
    interval: tuple
    purity: float
    stability: float
    efficiency: float
    category1_inflow: float
    fake_fraction: float
    relative_stat: float          # sqrt(Sumw2(R_II)) / R_II
    diagonal: float
    measured: float
    truth: float


def interval_metrics(tab: NativeTables, interval) -> IntervalMetrics:
    b = bins_of(tab.pt_edges, interval)
    d = tab.rr[0][np.ix_(b, b)].sum()
    d2 = tab.rr[1][np.ix_(b, b)].sum()
    m = tab.measured[0][b].sum()
    col = tab.column[0][b].sum()
    t = tab.truth[0][b].sum()

    def ratio(a, c):
        return float(a / c) if c > 0 else float("nan")

    return IntervalMetrics(tuple(interval), ratio(d, m), ratio(d, col), ratio(col, t),
                           ratio(tab.category1[0][b].sum(), m), ratio(tab.fake[0][b].sum(), m),
                           ratio(np.sqrt(d2), d), float(d), float(m), float(t))


def passes(m: IntervalMetrics, th: Thresholds, first: bool) -> bool:
    ok = (m.purity >= th.purity and m.stability >= th.stability and m.relative_stat <= th.max_relative_stat)
    if first:
        ok = ok and m.category1_inflow <= th.first_max_category1_inflow
    return bool(ok)


@dataclass
class MergeResult:
    edges: list
    metrics: dict                 # label -> list[IntervalMetrics] for the final edges
    tail_merged: bool
    tail_passes: bool
    trace: list = field(default_factory=list)


def _greedy_segment(tables, native, th, first_segment, trace):
    """Greedy merge of the native edges of one segment; returns (edges, tail_merged)."""
    edges = [float(native[0])]
    lo_i, tail_merged = 0, False
    while lo_i < len(native) - 1:
        closed = False
        for hi_i in range(lo_i + 1, len(native)):
            interval = (float(native[lo_i]), float(native[hi_i]))
            first = first_segment and len(edges) == 1
            ok = all(passes(interval_metrics(t, interval), th, first) for t in tables.values())
            trace.append((interval, ok))
            if ok:
                edges.append(interval[1])
                lo_i = hi_i
                closed = True
                break
        if not closed:
            if len(edges) > 1:
                edges[-1] = float(native[-1])
                tail_merged = True
            else:
                edges.append(float(native[-1]))
            break
    return edges, tail_merged


def merge_intervals(tables: dict, th: Thresholds = Thresholds()) -> MergeResult:
    """Greedy left-to-right merge on native bins; every table in ``tables`` must pass (shared edges).

    ``tables``: {label: NativeTables}, e.g. the Pb-going and p-going nominal embedding responses.
    The range [first_low_edge, high_edge] is cut at ``th.forced_edges`` (trigger boundaries) into
    segments; the greedy rule runs inside each segment, so no interval crosses a forced edge. The first
    interval of the first segment also requires the category-1 inflow cap. A remainder of a segment that
    cannot pass is merged into the previous interval of the same segment; ``tail_passes`` reports whether
    every final interval passes.
    """
    pt = next(iter(tables.values())).pt_edges
    for t in tables.values():
        np.testing.assert_array_equal(t.pt_edges, pt)
    cuts = [th.first_low_edge] + [e for e in sorted(th.forced_edges)
                                  if th.first_low_edge < e < th.high_edge] + [th.high_edge]
    edges, trace, tail_merged = [float(cuts[0])], [], False
    for k, (lo, hi) in enumerate(zip(cuts[:-1], cuts[1:])):
        native = pt[(pt >= lo - 1e-9) & (pt <= hi + 1e-9)]
        if abs(native[0] - lo) > 1e-9 or abs(native[-1] - hi) > 1e-9:
            raise ValueError(f"Forced edge segment {(lo, hi)} is not aligned with the native pT edges")
        seg, merged = _greedy_segment(tables, native, th, k == 0, trace)
        edges += seg[1:]
        tail_merged |= merged
    intervals = list(zip(edges[:-1], edges[1:]))
    metrics = {k: [interval_metrics(t, iv) for iv in intervals] for k, t in tables.items()}
    all_ok = all(passes(m, th, i == 0) for ms in metrics.values() for i, m in enumerate(ms))
    return MergeResult(edges, metrics, tail_merged, all_ok, trace)


# --------------------------------------------------------------------------------------------------
# 2D cells for final edges


def cell_maps(fam: Family, pt_edges, window=FIDUCIAL_ETA):
    """Map native (pT bin, eta bin) to a global cell index i_pt * n_eta + i_eta for the final edges.

    Returns (gen_map, reco_map, n_pt, n_eta): dense lookup arrays over ROOT bin numbers with -1 for
    cells outside the final pT intervals or the fiducial eta range.
    """
    r = fam.response
    intervals = list(zip(pt_edges[:-1], pt_edges[1:]))
    maps = []
    for d in (0, 2):
        pt_lut = -np.ones(len(r.edges[d]) + 1, dtype=np.int64)
        for i, iv in enumerate(intervals):
            pt_lut[bins_of(r.edges[d], iv)] = i
        eta_bins = fiducial_eta_bins(r.edges[d + 1], window)
        eta_lut = -np.ones(len(r.edges[d + 1]) + 1, dtype=np.int64)
        eta_lut[eta_bins] = np.arange(len(eta_bins))
        maps.append((pt_lut, eta_lut))
    n_eta = int((maps[0][1] >= 0).sum())
    return maps[0], maps[1], len(intervals), n_eta


def global_index(pt_lut, eta_lut, pt_bin, eta_bin, n_eta):
    i, j = pt_lut[pt_bin], eta_lut[eta_bin]
    return np.where((i >= 0) & (j >= 0), i * n_eta + j, -1)


def unravel(index, n_eta):
    """Inverse of ``global_index`` for valid indices: (interval index, eta index)."""
    index = np.asarray(index)
    return index // n_eta, index % n_eta


@dataclass
class FlatResponse:
    """Final-binning flattened objects (fiducial truth): migration[reco, gen] (w, w2), measured, truth."""

    migration: tuple
    measured: tuple
    truth: tuple
    category1: tuple
    n_pt: int
    n_eta: int
    pt_edges: list
    eta_edges: np.ndarray


def flatten(fam: Family, pt_edges, window=FIDUCIAL_ETA) -> FlatResponse:
    (gp, ge), (rp, re), n_pt, n_eta = cell_maps(fam, pt_edges, window)
    n = n_pt * n_eta
    r = fam.response
    gi = global_index(gp, ge, r.coords[:, 0], r.coords[:, 1], n_eta)
    ri = global_index(rp, re, r.coords[:, 2], r.coords[:, 3], n_eta)
    cat2, cat1 = r.coords[:, 4] == 2, r.coords[:, 4] == 1
    mig = (np.zeros((n, n)), np.zeros((n, n)))
    m = cat2 & (gi >= 0) & (ri >= 0)
    np.add.at(mig[0], (ri[m], gi[m]), r.w[m])
    np.add.at(mig[1], (ri[m], gi[m]), r.w2[m])
    c1 = (np.zeros(n), np.zeros(n))
    m1 = cat1 & (ri >= 0)
    np.add.at(c1[0], ri[m1], r.w[m1])
    np.add.at(c1[1], ri[m1], r.w2[m1])
    t = fam.truth
    ti = global_index(gp, ge, t.coords[:, 0], t.coords[:, 1], n_eta)
    tm = (t.coords[:, 2] == 2) & (ti >= 0)
    tr = (np.zeros(n), np.zeros(n))
    np.add.at(tr[0], ti[tm], t.w[tm])
    np.add.at(tr[1], ti[tm], t.w2[tm])
    meas = (np.zeros(n), np.zeros(n))
    xs, ys = np.meshgrid(np.arange(fam.measured.w.shape[0]), np.arange(fam.measured.w.shape[1]), indexing="ij")
    mi = global_index(rp, re, xs.ravel(), ys.ravel(), n_eta)
    ok = mi >= 0
    np.add.at(meas[0], mi[ok], fam.measured.w.ravel()[ok])
    np.add.at(meas[1], mi[ok], fam.measured.w2.ravel()[ok])
    eta_edges = r.edges[1][np.concatenate([fiducial_eta_bins(r.edges[1], window) - 1,
                                           [fiducial_eta_bins(r.edges[1], window)[-1]]])]
    return FlatResponse(mig, meas, tr, c1, n_pt, n_eta, list(pt_edges), eta_edges)


def cell_purity_stability(flat: FlatResponse):
    d = np.diag(flat.migration[0])
    col = flat.migration[0].sum(0)
    with np.errstate(divide="ignore", invalid="ignore"):
        purity = np.where(flat.measured[0] > 0, d / flat.measured[0], np.nan)
        stability = np.where(col > 0, d / col, np.nan)
        efficiency = np.where(flat.truth[0] > 0, col / flat.truth[0], np.nan)
    return purity, stability, efficiency


def condition_number(flat: FlatResponse):
    """2-norm condition number of the probability kernel K = migration / truth on populated columns."""
    k = np.divide(flat.migration[0], flat.truth[0][None, :], out=np.zeros_like(flat.migration[0]),
                  where=flat.truth[0][None, :] > 0)
    keep_c = k.sum(0) > 0
    keep_r = k.sum(1) > 0
    s = np.linalg.svd(k[np.ix_(keep_r, keep_c)], compute_uv=False)
    return float(s[0] / s[-1]) if s[-1] > 0 else float("inf"), s


# --------------------------------------------------------------------------------------------------
# Split-half (R1)


@dataclass
class SplitHalf:
    label: str
    kappa2: float                 # sum V_hat / sum Sumw2
    kappa2_rel_unc: float         # sqrt(2 / n_eff)
    n_cells: int
    n_eff: float                  # (sum S)^2 / sum S^2
    max_share: float              # max single-cell share of sum V_hat
    pull_mean: float              # mean of D * sqrt(f(1-f)/S), expected 0
    pull_rms: float


def split_half(full_w2, a, b, label: str, f: float = SPLIT_FRACTION, min_sumw2: float = 0.0) -> SplitHalf:
    """Pooled split-half variance ratio over a group of cells of one linear statistic.

    ``full_w2``: Sumw2 of the full sample per cell; ``a``, ``b``: contents of the controlled and studied
    halves. V_hat = f(1-f) (a/f - b/(1-f))^2 per cell (unbiased for sum_e y_e^2, design f).
    """
    s, a, b = (np.asarray(x, float).ravel() for x in (full_w2, a, b))
    keep = s > min_sumw2
    s, a, b = s[keep], a[keep], b[keep]
    if len(s) == 0:
        return SplitHalf(label, float("nan"), float("nan"), 0, 0.0, float("nan"), float("nan"), float("nan"))
    d = a / f - b / (1.0 - f)
    v = f * (1.0 - f) * d ** 2
    n_eff = s.sum() ** 2 / np.sum(s ** 2)
    pulls = d * np.sqrt(f * (1.0 - f) / s)
    return SplitHalf(label, float(v.sum() / s.sum()), float(np.sqrt(2.0 / n_eff)), int(len(s)), float(n_eff),
                     float(v.max() / v.sum()) if v.sum() > 0 else float("nan"),
                     float(pulls.mean()), float(np.sqrt(np.mean(pulls ** 2))))


def ratio_split_half(num, den, f: float = SPLIT_FRACTION):
    """Split-half standard error of a ratio P = N/M via the linearised residual z = N - P M.

    ``num`` and ``den``: (full, controlled, studied) contents. One degree of freedom.
    """
    (n, na, nb), (m, ma, mb) = num, den
    p = n / m
    za, zb = na - p * ma, nb - p * mb
    d = za / f - zb / (1.0 - f)
    return float(p), float(np.sqrt(f * (1.0 - f) * d ** 2) / m)


def realised_fraction(controlled: Family, full: Family) -> float:
    """Weighted fraction of the truth in the controlled half (diagnostic only)."""
    return float(controlled.truth.w.sum() / full.truth.w.sum())


# --------------------------------------------------------------------------------------------------
# R1 report on real families


def _reco_native_gen_merged(fam: Family, pt_edges, interval_index, window=FIDUCIAL_ETA):
    """Response cells with gen merged into final cells and reco kept native, inside the diagonal block.

    Returns a dict {(gen global index, reco pT bin, reco eta bin): (w, w2)} as arrays keyed by a flat code.
    Merging along the gen axis only adds cells that one event never fills twice, so Sumw2 is exact here.
    """
    (gp, ge), (rp, re), n_pt, n_eta = cell_maps(fam, pt_edges, window)
    r = fam.response
    gi = global_index(gp, ge, r.coords[:, 0], r.coords[:, 1], n_eta)
    in_block = ((r.coords[:, 4] == 2) & (gi >= 0) & (gi // n_eta == interval_index)
                & (rp[r.coords[:, 2]] == interval_index) & (re[r.coords[:, 3]] >= 0))
    nr = (len(r.edges[2]) + 1) * (len(r.edges[3]) + 1)
    code = gi[in_block] * nr + r.coords[in_block, 2] * (len(r.edges[3]) + 1) + r.coords[in_block, 3]
    return code, r.w[in_block], r.w2[in_block]


def _aligned(codes, values):
    """Sum several (code, value) sets onto one common code axis."""
    allc = np.unique(np.concatenate(codes))
    out = []
    for c, v in zip(codes, values):
        a = np.zeros(len(allc))
        np.add.at(a, np.searchsorted(allc, c), v)
        out.append(a)
    return out


def r1_report(smeared: dict, nominal: dict, pt_edges, f: float = SPLIT_FRACTION) -> list[dict]:
    """Split-half statistics per final pT interval.

    ``smeared``/``nominal``: {"full"|"controlled"|"studied": Family}. Per interval:
    - SG measured, reco merged (I x eta cells): kappa^2 > 1 expected (replica cross terms);
    - nominal measured, same cells: control, kappa^2 compatible with 1;
    - SG response, gen merged and reco native (diagonal block): control, kappa^2 compatible with 1;
    - SG diagonal R(I,c -> I,c): reco merged, kappa^2 > 1 expected;
    - eta-integrated SG purity: split-half standard error (linearised) against the naive Sumw2 error.
    """
    flat = {k: {p: flatten(v[p], pt_edges) for p in ("full", "controlled", "studied")}
            for k, v in (("sg", smeared), ("nom", nominal))}
    n_eta = flat["sg"]["full"].n_eta
    rows = []
    for i, iv in enumerate(zip(pt_edges[:-1], pt_edges[1:])):
        sl = slice(i * n_eta, (i + 1) * n_eta)
        row = {"interval": iv}
        for k, label in (("sg", "SG measured (reco merged)"), ("nom", "nominal measured (control)")):
            F, A, B = (flat[k][p] for p in ("full", "controlled", "studied"))
            row[label] = split_half(F.measured[1][sl], A.measured[0][sl], B.measured[0][sl], label, f)
        F, A, B = (flat["sg"][p] for p in ("full", "controlled", "studied"))
        idx = np.arange(sl.start, sl.stop)
        row["SG diagonal (reco merged)"] = split_half(
            F.migration[1][idx, idx], A.migration[0][idx, idx], B.migration[0][idx, idx],
            "SG diagonal (reco merged)", f)
        parts = [_reco_native_gen_merged(smeared[p], pt_edges, i) for p in ("full", "controlled", "studied")]
        s_full, a_w, b_w = _aligned([parts[0][0], parts[1][0], parts[2][0]], [parts[0][2], parts[1][1], parts[2][1]])
        row["SG response gen merged, reco native (control)"] = split_half(
            s_full, a_w, b_w, "SG response gen merged, reco native (control)", f)
        num = tuple(float(np.trace(x.migration[0][sl, sl])) for x in (F, A, B))
        den = tuple(float(x.measured[0][sl].sum()) for x in (F, A, B))
        p_hat, p_err = ratio_split_half(num, den, f)
        # naive (wrong for SG) error: binomial-like from Sumw2 of the diagonal and the measured yield
        d2 = float(np.trace(F.migration[1][sl, sl]))
        m2 = float(F.measured[1][sl].sum())
        naive = p_hat * np.sqrt(d2 / num[0] ** 2 + m2 / den[0] ** 2 - 2 * d2 / (num[0] * den[0]))
        row["SG purity"] = dict(value=p_hat, split_half_error=p_err, naive_error=float(naive))
        rows.append(row)
    return rows


def edge_robustness(tables_by_partition: dict, th: Thresholds = Thresholds()) -> dict:
    """Edges from the controlled and studied halves separately (statistical stability of the rule).

    ``tables_by_partition``: {partition: {direction: NativeTables}}. The stat criterion is relaxed by
    the half's exposure (1/sqrt(f) or 1/sqrt(1-f)) so that only purity and stability drive differences.
    """
    out = {}
    for part, tables in tables_by_partition.items():
        scale = {"full": 1.0, "controlled": 1 / np.sqrt(SPLIT_FRACTION), "studied": 1 / np.sqrt(1 - SPLIT_FRACTION)}[part]
        relaxed = replace(th, max_relative_stat=th.max_relative_stat * scale)
        out[part] = merge_intervals(tables, relaxed).edges
    return out


# --------------------------------------------------------------------------------------------------
# ROOT archive helpers


def to_th1(name, title, edges, values, variances=None):
    import ROOT
    edges = np.asarray(edges, float)
    h = ROOT.TH1D(name, title, len(edges) - 1, array("d", edges))
    h.SetDirectory(0)
    h.Sumw2()
    for i, v in enumerate(values, start=1):
        h.SetBinContent(i, float(np.nan_to_num(v)))
        if variances is not None:
            h.SetBinError(i, float(np.sqrt(max(np.nan_to_num(variances[i - 1]), 0.0))))
    return h


def to_th2(name, title, matrix, xedges=None, yedges=None):
    """matrix[row, col] -> TH2D with x = column, y = row (index axes when edges are omitted)."""
    import ROOT
    m = np.asarray(matrix, float)
    xe = np.arange(m.shape[1] + 1, dtype=float) if xedges is None else np.asarray(xedges, float)
    ye = np.arange(m.shape[0] + 1, dtype=float) if yedges is None else np.asarray(yedges, float)
    h = ROOT.TH2D(name, title, len(xe) - 1, array("d", xe), len(ye) - 1, array("d", ye))
    h.SetDirectory(0)
    for r in range(m.shape[0]):
        for c in range(m.shape[1]):
            if m[r, c] != 0:
                h.SetBinContent(c + 1, r + 1, float(m[r, c]))
    return h


def metrics_histograms(prefix, metrics, edges):
    """One TH1D per metric over the final pT intervals."""
    out = {}
    for attr in ("purity", "stability", "efficiency", "category1_inflow", "fake_fraction", "relative_stat"):
        out[attr] = to_th1(f"{prefix}_{attr}", f"{attr};p_{{T}}^{{ave}} (GeV);{attr}", edges,
                           [getattr(m, attr) for m in metrics])
    return out


# --------------------------------------------------------------------------------------------------
# Extended layout with free truth below the reporting threshold (user decision 2026-11-29)


@dataclass
class ExtendedLayout:
    """Flattened response with free truth columns below the first edge and a low reco row block.

    Reco rows: the low reco block (native bins in ``low_reco``, x fiducial eta) followed by the reported
    intervals (x fiducial eta). Truth columns, in order:
      0 .. n_rep-1             fiducial truth in reported cells (interval x eta);
      low fiducial cells       category 2 with gen pT in ``low_truth_fiducial`` (x eta);
      out-of-selection columns category 1, eta integrated: one per low gen-pT bin of
                               ``low_truth_edges`` (with everything below the first edge merged into the
                               first), one per reported interval, one for gen pT >= last edge;
      fiducial other           category 2 outside every column above (flow), eta integrated.
    Every response cell with reco in a row falls in exactly one column, so
    sum_cols migration + fake = measured per row exactly (contents and Sumw2 for the nominal response).
    """

    migration: tuple
    truth: tuple
    measured: tuple
    fake: tuple
    row_labels: list
    column_labels: list
    n_reported: int
    n_eta: int


def extended_flatten(fam: Family, pt_edges, *, low_reco=(40.0, 50.0), low_truth_fiducial=(40.0, 50.0),
                     low_truth_edges=(30.0, 40.0, 50.0), window=FIDUCIAL_ETA) -> ExtendedLayout:
    if float(pt_edges[0]) < max(low_reco[1], low_truth_fiducial[1]):
        raise ValueError(f"Reported pT edges start at {pt_edges[0]:g} GeV, inside the low reco/truth block "
                         f"({low_reco[0]:g}-{low_reco[1]:g} GeV); the first reported interval must start at or above "
                         f"{max(low_reco[1], low_truth_fiducial[1]):g} GeV")
    r = fam.response
    pe = r.edges[0]
    eta_bins = fiducial_eta_bins(r.edges[1], window)
    n_eta = len(eta_bins)
    eta_lut = -np.ones(len(r.edges[1]) + 1, dtype=np.int64)
    eta_lut[eta_bins] = np.arange(n_eta)
    intervals = list(zip(pt_edges[:-1], pt_edges[1:]))
    n_int = len(intervals)
    nbins = len(pe) + 1
    # reco rows
    reco_pt = -np.ones(nbins, dtype=np.int64)
    reco_pt[bins_of(pe, low_reco)] = 0
    for i, iv in enumerate(intervals):
        reco_pt[bins_of(pe, iv)] = i + 1
    row_labels = ([f"reco {low_reco[0]:g}-{low_reco[1]:g} eta{j}" for j in range(n_eta)]
                  + [f"reco {a:g}-{b:g} eta{j}" for a, b in intervals for j in range(n_eta)])
    n_rows = (n_int + 1) * n_eta
    # truth columns
    rep_pt = -np.ones(nbins, dtype=np.int64)
    for i, iv in enumerate(intervals):
        rep_pt[bins_of(pe, iv)] = i
    lowfid = -np.ones(nbins, dtype=np.int64)
    lowfid[bins_of(pe, low_truth_fiducial)] = 0
    n_rep = n_int * n_eta
    base_low = n_rep
    base_oos = base_low + n_eta
    low_cols = list(zip(low_truth_edges[:-1], low_truth_edges[1:]))
    oos_lut = -np.ones(nbins, dtype=np.int64)
    oos_lut[: bins_of(pe, low_cols[0])[0]] = 0                      # underflow .. first low edge -> first column
    for k, iv in enumerate(low_cols):
        oos_lut[bins_of(pe, iv)] = k
    for i, iv in enumerate(intervals):
        oos_lut[bins_of(pe, iv)] = len(low_cols) + i
    above = int(np.argmin(np.abs(pe - intervals[-1][1]))) + 1          # first ROOT bin above the last edge
    oos_lut[above:] = len(low_cols) + n_int                             # incl. overflow
    n_oos = len(low_cols) + n_int + 1
    col_other = base_oos + n_oos
    n_cols = col_other + 1
    column_labels = ([f"gen {a:g}-{b:g} eta{j}" for a, b in intervals for j in range(n_eta)]
                     + [f"gen {low_truth_fiducial[0]:g}-{low_truth_fiducial[1]:g} eta{j}" for j in range(n_eta)]
                     + [f"out-of-selection gen <{low_cols[0][1]:g}" if k == 0 else f"out-of-selection gen {a:g}-{b:g}"
                        for k, (a, b) in enumerate(low_cols)]
                     + [f"out-of-selection gen {a:g}-{b:g}" for a, b in intervals]
                     + [f"out-of-selection gen >={intervals[-1][1]:g}", "fiducial other (flow)"])

    def column(pt_bin, eta_bin, cat):
        e = eta_lut[eta_bin]
        rp, lf, oo = rep_pt[pt_bin], lowfid[pt_bin], oos_lut[pt_bin]
        return np.where(cat == 1, base_oos + oo,
               np.where((rp >= 0) & (e >= 0), rp * n_eta + e,
               np.where((lf >= 0) & (e >= 0), base_low + e, col_other)))

    cols = column(r.coords[:, 0], r.coords[:, 1], r.coords[:, 4])
    reco_eta_lut = -np.ones(len(r.edges[3]) + 1, dtype=np.int64)
    reco_eta_lut[fiducial_eta_bins(r.edges[3], window)] = np.arange(n_eta)
    rows = np.where((reco_pt[r.coords[:, 2]] >= 0) & (reco_eta_lut[r.coords[:, 3]] >= 0),
                    reco_pt[r.coords[:, 2]] * n_eta + reco_eta_lut[r.coords[:, 3]], -1)
    ok = rows >= 0
    mig = (np.zeros((n_rows, n_cols)), np.zeros((n_rows, n_cols)))
    np.add.at(mig[0], (rows[ok], cols[ok]), r.w[ok])
    np.add.at(mig[1], (rows[ok], cols[ok]), r.w2[ok])
    t = fam.truth
    tc = column(t.coords[:, 0], t.coords[:, 1], t.coords[:, 2])
    tr = (np.bincount(tc, t.w, n_cols), np.bincount(tc, t.w2, n_cols))

    def rows_of(d: Dense2):
        xs, ys = np.meshgrid(np.arange(d.w.shape[0]), np.arange(d.w.shape[1]), indexing="ij")
        rr = np.where((reco_pt[xs] >= 0) & (reco_eta_lut[ys] >= 0), reco_pt[xs] * n_eta + reco_eta_lut[ys], -1).ravel()
        k = rr >= 0
        return (np.bincount(rr[k], d.w.ravel()[k], n_rows), np.bincount(rr[k], d.w2.ravel()[k], n_rows))

    return ExtendedLayout(mig, tr, rows_of(fam.measured), rows_of(fam.fake), row_labels, column_labels,
                          n_rep, n_eta)


def extended_checks(lay: ExtendedLayout, kind: str, rtol: float = 1e-12) -> list[Check]:
    """EX1: rows close exactly (migration + fake = measured); EX2: columns never exceed the truth."""
    out = [Check(f"{kind} EX1 sum_cols migration + fake = measured (w)",
                 _relative(lay.migration[0].sum(1) + lay.fake[0], lay.measured[0]), rtol)]
    if kind in ("nominal", "jer_def_extra"):
        out.append(Check(f"{kind} EX1 sum_cols migration + fake = measured (Sumw2)",
                         _relative(lay.migration[1].sum(1) + lay.fake[1], lay.measured[1]), rtol))
    out.append(Check(f"{kind} EX2 column sums <= truth", _deficit(lay.truth[0], lay.migration[0].sum(0)), 1e-9,
                     "max relative violation"))
    return out


def extended_kernel(lay: ExtendedLayout):
    return np.divide(lay.migration[0], lay.truth[0][None, :], out=np.zeros_like(lay.migration[0]),
                     where=lay.truth[0][None, :] > 0)


MIN_CELL_NEFF = 25.0          # user decision 2026-11-29: mask 2D cells with MC n_eff < 25


def _neff(w, w2):
    return np.divide(w ** 2, w2, out=np.zeros_like(w), where=w2 > 0)


def shared_mask(layouts: dict, min_neff: float = MIN_CELL_NEFF) -> np.ndarray:
    """Reported (interval x eta) cells kept in every direction: truth and reco n_eff >= min_neff.

    ``layouts``: {direction: ExtendedLayout} of the nominal response (exact Sumw2). The same physical
    cell is removed from the truth columns and the reco rows.
    """
    keep = None
    for lay in layouts.values():
        nr, n = lay.n_reported, lay.n_eta
        ok = ((_neff(*lay.truth)[:nr] >= min_neff) & (_neff(*lay.measured)[n:] >= min_neff)
              & (lay.truth[0][:nr] > 0) & (lay.measured[0][n:] > 0))
        keep = ok if keep is None else keep & ok
    return keep


@dataclass
class FreeKernel:
    """Kernel of the free truth columns and the MC-fixed background on the kept reco rows."""

    kernel: np.ndarray            # rows x free columns (probabilities)
    background: np.ndarray        # rows: fixed-column migrations + fakes, at the training exposure
    rows: np.ndarray              # indices into the layout rows
    free_labels: list
    fixed_labels: list
    condition: float
    singular_values: np.ndarray


def free_kernel(lay: ExtendedLayout, keep: np.ndarray, *, low_label_prefix: str = "gen 40-50",
                low_eta_binned: bool = False) -> FreeKernel:
    """Free columns: kept reported cells + the fiducial low (gen 40-50, i.e. pTave 45-50) truth.

    ``low_eta_binned=False`` (Step 04 decision): one eta-integrated low column, its eta shape fixed to MC.
    ``low_eta_binned=True`` (trial, 2026-12-02): one free low column per fiducial eta bin, in eta order.

    Fixed columns (MC templates): masked reported cells, out-of-selection columns, gen >= last edge, flow.
    Rows: the low reco block and the kept reported reco cells.
    """
    n, nr = lay.n_eta, lay.n_reported
    mig, t = lay.migration[0], lay.truth[0]
    kept = np.nonzero(keep)[0]
    low = [j for j, c in enumerate(lay.column_labels) if c.startswith(low_label_prefix)]
    rows = np.concatenate([np.arange(n), n + kept])
    k_rep = np.divide(mig[np.ix_(rows, kept)], t[kept][None, :], out=np.zeros((len(rows), len(kept))),
                      where=t[kept][None, :] > 0)
    if low_eta_binned:
        k_low = np.divide(mig[np.ix_(rows, low)], t[low][None, :], out=np.zeros((len(rows), len(low))),
                          where=t[low][None, :] > 0)
        low_labels = [lay.column_labels[j] for j in low]
    else:
        k_low = (mig[np.ix_(rows, low)].sum(1) / t[low].sum())[:, None]
        low_labels = [f"{low_label_prefix} (eta integrated)"]
    kernel = np.column_stack([k_rep, k_low])
    free = set(kept.tolist()) | set(low)
    fixed = [j for j in range(mig.shape[1]) if j not in free]
    background = mig[np.ix_(rows, fixed)].sum(1) + lay.fake[0][rows]
    support = kernel.sum(1) > 0
    s = np.linalg.svd(kernel[support], compute_uv=False)
    return FreeKernel(kernel, background, rows,
                      [lay.column_labels[j] for j in kept] + low_labels,
                      [lay.column_labels[j] for j in fixed], float(s[0] / s[-1]), s)
