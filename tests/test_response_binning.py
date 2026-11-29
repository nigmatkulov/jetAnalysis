"""Tests for hist_analysis/python/response_binning.py (Step 04) on toy events without ROOT files.

The toy fills the extended objects with the producer's conventions (category 1/2 truth, misses, fakes,
one fill per event per object for the nominal response, w*k/20 per measured cell for the smeared-gen
response). Expectations are computed independently from the event list.
"""

import unittest

import numpy as np

from hist_analysis.python import response_binning as RB

PT_EDGES = np.arange(0.0, 210.0, 10.0)          # 20 native bins, ROOT bins 1..20
ETA_EDGES = np.round(np.arange(-2.0, 2.0001, 0.1), 10)


def _bin(edges, x):
    """ROOT bin number (0 underflow, n+1 overflow)."""
    return np.digitize(x, edges)


def toy_events(n=20000, seed=11, replicas=20):
    rng = np.random.default_rng(seed)
    gpt = 40.0 + rng.exponential(35.0, n)
    geta = rng.uniform(-2.0, 2.0, n)
    w = rng.lognormal(0.0, 0.6, n)
    gcat = np.where((gpt >= 50) & (np.abs(geta) <= 1.9), 2, 1)
    eff = rng.uniform(size=n) < 0.92
    rpt = gpt * (1 + 0.12 * rng.normal(size=n))
    reta = geta + 0.03 * rng.normal(size=n)
    rpass = eff & (rpt >= 45) & (np.abs(reta) <= 1.9)
    # replicas for the smeared-gen variant
    rp_rep = gpt[:, None] * (1 + 0.12 * rng.normal(size=(n, replicas)))
    re_rep = geta[:, None] + 0.03 * rng.normal(size=(n, replicas))
    pass_rep = (rng.uniform(size=(n, replicas)) < 0.92) & (rp_rep >= 45) & (np.abs(re_rep) <= 1.9)
    # fakes: reco pairs without a gen pair
    nf = n // 50
    fpt, feta, fw = 45 + rng.exponential(20.0, nf), rng.uniform(-1.9, 1.9, nf), rng.lognormal(0, 0.6, nf)
    split = rng.uniform(size=n) < RB.SPLIT_FRACTION
    fsplit = rng.uniform(size=nf) < RB.SPLIT_FRACTION
    return dict(gpt=gpt, geta=geta, w=w, gcat=gcat, rpt=rpt, reta=reta, rpass=rpass, rp_rep=rp_rep,
                re_rep=re_rep, pass_rep=pass_rep, fpt=fpt, feta=feta, fw=fw, split=split, fsplit=fsplit)


class _Accumulator:
    def __init__(self, ndim):
        self.cells = {}
        self.ndim = ndim

    def fill(self, coords, w):
        c = self.cells.setdefault(tuple(int(x) for x in coords), [0.0, 0.0])
        c[0] += w
        c[1] += w * w

    def sparse(self, edges):
        keys = sorted(self.cells)
        coords = np.array(keys, dtype=np.int64).reshape(len(keys), self.ndim)
        w = np.array([self.cells[k][0] for k in keys])
        w2 = np.array([self.cells[k][1] for k in keys])
        return RB.Sparse(coords, w, w2, edges)


def _dense():
    shape = (len(PT_EDGES) + 1, len(ETA_EDGES) + 1)
    return [np.zeros(shape), np.zeros(shape)]


def _dfill(d, x, y, w):
    d[0][x, y] += w
    d[1][x, y] += w * w


def build_family(ev, kind="nominal", partition="full"):
    sel = {"full": np.ones_like(ev["split"]), "controlled": ev["split"], "studied": ~ev["split"]}[partition]
    fsel = {"full": np.ones_like(ev["fsplit"]), "controlled": ev["fsplit"], "studied": ~ev["fsplit"]}[partition]
    resp, truth, mt, miss = _Accumulator(5), _Accumulator(3), _Accumulator(3), _Accumulator(3)
    meas, mmeas, fake = _dense(), _dense(), _dense()
    cat_edges = np.array([0.5, 1.5, 2.5])
    for i in np.nonzero(sel)[0]:
        w, gx, gy, cat = ev["w"][i], _bin(PT_EDGES, ev["gpt"][i]), _bin(ETA_EDGES, ev["geta"][i]), ev["gcat"][i]
        truth.fill((gx, gy, cat), w)
        if kind == "nominal":
            if ev["rpass"][i]:
                rx, ry = _bin(PT_EDGES, ev["rpt"][i]), _bin(ETA_EDGES, ev["reta"][i])
                resp.fill((gx, gy, rx, ry, cat), w)
                mt.fill((gx, gy, cat), w)
                _dfill(mmeas, rx, ry, w)
                _dfill(meas, rx, ry, w)
            else:
                miss.fill((gx, gy, cat), w)
        else:
            counts = {}
            ok = ev["pass_rep"][i]
            for x, y in zip(_bin(PT_EDGES, ev["rp_rep"][i][ok]), _bin(ETA_EDGES, ev["re_rep"][i][ok])):
                counts[(x, y)] = counts.get((x, y), 0) + 1
            for (x, y), k in counts.items():
                resp.fill((gx, gy, x, y, cat), w * k / RB.REPLICAS)
                _dfill(mmeas, x, y, w * k / RB.REPLICAS)
                _dfill(meas, x, y, w * k / RB.REPLICAS)
            npass = int(ok.sum())
            if npass > 0:
                mt.fill((gx, gy, cat), w * npass / RB.REPLICAS)
            if npass < RB.REPLICAS:
                miss.fill((gx, gy, cat), w * (RB.REPLICAS - npass) / RB.REPLICAS)
    if kind == "nominal":
        for j in np.nonzero(fsel)[0]:
            x, y = _bin(PT_EDGES, ev["fpt"][j]), _bin(ETA_EDGES, ev["feta"][j])
            _dfill(meas, x, y, ev["fw"][j])
            _dfill(fake, x, y, ev["fw"][j])
    e5 = (PT_EDGES, ETA_EDGES, PT_EDGES, ETA_EDGES, cat_edges)
    e3 = (PT_EDGES, ETA_EDGES, cat_edges)
    d = lambda a: RB.Dense2(a[0], a[1], PT_EDGES, ETA_EDGES)
    return RB.Family(kind, partition, resp.sparse(e5), truth.sparse(e3), mt.sparse(e3), miss.sparse(e3),
                     d(meas), d(mmeas), d(fake))


class ToyFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev = toy_events()
        cls.fam = {(k, p): build_family(cls.ev, k, p) for k in ("nominal", "smeared_gen")
                   for p in ("full", "controlled", "studied")}


class IdentityTest(ToyFixture):
    def test_nominal_and_sg_identities_pass(self):
        for fam in self.fam.values():
            bad = [c for c in RB.identities(fam) if not c.passed]
            self.assertEqual(bad, [], [(c.name, c.value) for c in bad])

    def test_partition_and_truth_equality(self):
        for k in ("nominal", "smeared_gen"):
            checks = RB.partition_checks(*(self.fam[(k, p)] for p in ("full", "controlled", "studied")))
            self.assertTrue(all(c.passed for c in checks), [(c.name, c.value) for c in checks if not c.passed])
        for p in ("full", "controlled", "studied"):
            checks = RB.truth_equality(self.fam[("nominal", p)], self.fam[("smeared_gen", p)])
            self.assertTrue(all(c.passed for c in checks))

    def test_sg_sumw2_identity_is_an_inequality(self):
        fam = self.fam[("smeared_gen", "full")]
        t = RB.project(fam.truth, (0, 1, 2))
        mt = RB.project(fam.matched_truth, (0, 1, 2))
        ms = RB.project(fam.miss, (0, 1, 2))
        np.testing.assert_allclose(t[0], mt[0] + ms[0], rtol=1e-12)
        self.assertGreater(np.max(t[1] - mt[1] - ms[1]), 0.0)      # strict somewhere

    def test_perturbation_is_detected(self):
        fam = build_family(self.ev, "nominal", "full")
        fam.miss.w[0] *= 1.001
        self.assertFalse(all(c.passed for c in RB.identities(fam)))


def _event_metrics(ev, interval, window=1.9):
    """Independent event-loop purity, stability, efficiency, category-1 inflow (nominal, eta integrated)."""
    lo, hi = interval
    gin = (ev["gpt"] >= lo) & (ev["gpt"] < hi) & (ev["gcat"] == 2) & (np.abs(ev["geta"]) <= window)
    rin = ev["rpass"] & (ev["rpt"] >= lo) & (ev["rpt"] < hi) & (np.abs(ev["reta"]) <= window)
    w = ev["w"]
    fin = (ev["fpt"] >= lo) & (ev["fpt"] < hi)
    m = w[rin].sum() + ev["fw"][fin].sum()
    d = w[gin & rin].sum()
    col = w[gin & ev["rpass"]].sum()
    return d / m, d / col, col / w[gin].sum(), w[rin & (ev["gcat"] == 1)].sum() / m


class MetricsTest(ToyFixture):
    def test_interval_metrics_match_event_loop(self):
        tab = RB.native_tables(self.fam[("nominal", "full")])
        for iv in ((50, 70), (70, 100), (100, 150)):
            m = RB.interval_metrics(tab, iv)
            p, s, e, c1 = _event_metrics(self.ev, iv)
            np.testing.assert_allclose([m.purity, m.stability, m.efficiency, m.category1_inflow], [p, s, e, c1],
                                       rtol=1e-12)

    def test_misaligned_interval_raises(self):
        tab = RB.native_tables(self.fam[("nominal", "full")])
        with self.assertRaises(ValueError):
            RB.interval_metrics(tab, (55, 70))

    def test_merge_matches_brute_force(self):
        tab = RB.native_tables(self.fam[("nominal", "full")])
        th = RB.Thresholds(purity=0.5, stability=0.5, max_relative_stat=0.05, high_edge=200.0, forced_edges=())
        res = RB.merge_intervals({"toy": tab}, th)
        self.assertEqual(res.edges, self._brute_force(50.0, 200.0))
        self.assertGreater(len(res.edges), 3)

    def test_forced_edges_are_respected(self):
        tab = RB.native_tables(self.fam[("nominal", "full")])
        th = RB.Thresholds(purity=0.5, stability=0.5, max_relative_stat=0.05, high_edge=200.0,
                           forced_edges=(80.0, 120.0))
        res = RB.merge_intervals({"toy": tab}, th)
        for f in (80.0, 120.0):
            self.assertIn(f, res.edges)
        expected = self._brute_force(50.0, 80.0) + self._brute_force(80.0, 120.0)[1:] + self._brute_force(120.0, 200.0)[1:]
        self.assertEqual(res.edges, expected)

    def _brute_force(self, start, stop):
        """Greedy rule with the event loop inside [start, stop]."""
        edges, lo = [start], start
        while lo < stop:
            for hi in np.arange(lo + 10, stop + 1e-9, 10.0):
                p, s, _, _ = _event_metrics(self.ev, (lo, hi))
                gin = (self.ev["gpt"] >= lo) & (self.ev["gpt"] < hi) & (self.ev["gcat"] == 2) & (np.abs(self.ev["geta"]) <= 1.9)
                rin = self.ev["rpass"] & (self.ev["rpt"] >= lo) & (self.ev["rpt"] < hi) & (np.abs(self.ev["reta"]) <= 1.9)
                ww = self.ev["w"][gin & rin]
                if p >= 0.5 and s >= 0.5 and np.sqrt((ww ** 2).sum()) / ww.sum() <= 0.05:
                    edges.append(float(hi))
                    lo = hi
                    break
            else:
                if len(edges) > 1:
                    edges[-1] = stop
                else:
                    edges.append(stop)
                break
        return edges

    def test_cell_maps_round_trip(self):
        fam = self.fam[("nominal", "full")]
        edges = [50, 70, 100, 150, 200]
        (gp, ge), _, n_pt, n_eta = RB.cell_maps(fam, edges)
        self.assertEqual(n_eta, 38)
        for pt_bin in range(len(PT_EDGES) + 1):
            for eta_bin in range(len(ETA_EDGES) + 1):
                g = RB.global_index(gp, ge, np.array([pt_bin]), np.array([eta_bin]), n_eta)[0]
                if g >= 0:
                    i, j = RB.unravel(g, n_eta)
                    self.assertEqual(gp[pt_bin], i)
                    self.assertEqual(ge[eta_bin], j)

    def test_flatten_conserves_fiducial_weight(self):
        fam = self.fam[("nominal", "full")]
        flat = RB.flatten(fam, [50, 70, 100, 150, 200])
        ev = self.ev
        g = (ev["gcat"] == 2) & (ev["gpt"] >= 50) & (ev["gpt"] < 200) & (np.abs(ev["geta"]) <= 1.9)
        r = ev["rpass"] & (ev["rpt"] >= 50) & (ev["rpt"] < 200) & (np.abs(ev["reta"]) <= 1.9)
        np.testing.assert_allclose(flat.migration[0].sum(), ev["w"][g & r].sum(), rtol=1e-12)
        np.testing.assert_allclose(flat.truth[0].sum(), ev["w"][g].sum(), rtol=1e-12)


class SplitHalfTest(unittest.TestCase):
    def test_unbiased_for_correlated_replicas(self):
        """Events spread their weight over 3 merged native cells; E[V_hat] = sum_e y_e^2."""
        rng = np.random.default_rng(5)
        n_ev, n_cells, n_split = 3000, 40, 400
        cell = rng.integers(0, n_cells, n_ev)
        w = rng.lognormal(0, 0.7, n_ev)
        k = rng.multinomial(20, [0.5, 0.3, 0.2], size=n_ev)            # replicas in 3 native sub-cells
        y = w * k.sum(1) / 20                                          # merged-cell contribution per event
        sumw2_native = np.bincount(cell, (w[:, None] * k / 20) ** 2 @ np.ones(3), n_cells)
        true_var = np.bincount(cell, y ** 2, n_cells)
        full = np.bincount(cell, y, n_cells)
        kappas = []
        for s in range(n_split):
            split = np.random.default_rng(1000 + s).uniform(size=n_ev) < RB.SPLIT_FRACTION
            a = np.bincount(cell[split], y[split], n_cells)
            b = full - a
            v = RB.SPLIT_FRACTION * (1 - RB.SPLIT_FRACTION) * (a / RB.SPLIT_FRACTION - b / (1 - RB.SPLIT_FRACTION)) ** 2
            kappas.append(v.sum() / true_var.sum())
            r = RB.split_half(sumw2_native, a, b, "toy")
            self.assertGreater(r.kappa2, 0)
        self.assertAlmostEqual(np.mean(kappas), 1.0, delta=0.03)
        # Sumw2 of the native sub-cells underestimates the merged-cell variance
        self.assertGreater(true_var.sum() / sumw2_native.sum(), 1.5)

    def test_control_independent_cells(self):
        rng = np.random.default_rng(7)
        n_ev, n_cells = 20000, 50
        cell, w = rng.integers(0, n_cells, n_ev), rng.lognormal(0, 0.5, n_ev)
        full, s = np.bincount(cell, w, n_cells), np.bincount(cell, w ** 2, n_cells)
        vals = []
        for seed in range(200):
            split = np.random.default_rng(seed).uniform(size=n_ev) < RB.SPLIT_FRACTION
            a = np.bincount(cell[split], w[split], n_cells)
            vals.append(RB.split_half(s, a, full - a, "control").kappa2)
        self.assertAlmostEqual(np.mean(vals), 1.0, delta=0.03)

    def test_ratio_split_half_zero_for_proportional_halves(self):
        f = RB.SPLIT_FRACTION
        p, err = RB.ratio_split_half((50.0, 50 * f, 50 * (1 - f)), (100.0, 100 * f, 100 * (1 - f)))
        self.assertAlmostEqual(p, 0.5)
        self.assertAlmostEqual(err, 0.0)


class SmearedGenR1Test(ToyFixture):
    def test_r1_report_controls(self):
        edges = [50, 70, 100, 150, 200]
        sg = {p: self.fam[("smeared_gen", p)] for p in ("full", "controlled", "studied")}
        nom = {p: self.fam[("nominal", p)] for p in ("full", "controlled", "studied")}
        rows = RB.r1_report(sg, nom, edges)
        self.assertEqual(len(rows), 4)
        sg_k = np.mean([r["SG measured (reco merged)"].kappa2 for r in rows])
        nom_k = np.mean([r["nominal measured (control)"].kappa2 for r in rows])
        self.assertGreater(sg_k, 1.3)          # replica cross terms after reco merging
        self.assertLess(abs(nom_k - 1.0), 0.6)  # one split only: loose bound


if __name__ == "__main__":
    unittest.main()
