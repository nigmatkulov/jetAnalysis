"""Tests for hist_analysis/python/mc_closure.py (Step 05) with analytic small problems and toy families."""

import types
import unittest

import numpy as np

from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB
from hist_analysis.python.dijet_eta_unfolding import iterate

try:
    from tests.test_response_binning import build_family, toy_events
except ImportError:                                    # discover -s tests imports modules top level
    from test_response_binning import build_family, toy_events


def small_problem(seed=3, rows=7, cols=5):
    rng = np.random.default_rng(seed)
    k = rng.uniform(0.0, 1.0, (rows, cols)) * (np.eye(rows, cols) * 4 + 0.3)
    k = k / k.sum(0) * rng.uniform(0.7, 0.95, cols)          # efficiencies < 1
    t = rng.uniform(50, 200, cols)
    b = rng.uniform(1, 10, rows)
    return k, t, b


class UnfoldTest(unittest.TestCase):
    def test_matches_iterate(self):
        k, t, b = small_problem()
        y = k @ (t * 1.2) + b
        prior = t
        for it in (1, 3, 7):
            ref = iterate(k, y, b, prior, it)
            got = MC.unfold(k, y, b, prior, it)[0][-1]
            np.testing.assert_allclose(got, ref, rtol=1e-12)

    def test_fixed_point(self):
        k, t, b = small_problem()
        est, _ = MC.unfold(k, k @ t + b, b, t, 10)
        np.testing.assert_allclose(est, np.broadcast_to(t, est.shape), rtol=1e-12)

    def test_converges_to_inverse(self):
        rng = np.random.default_rng(1)
        k = np.eye(4) * 0.8 + 0.05
        t = rng.uniform(50, 100, 4)
        y = k @ t
        est, _ = MC.unfold(k, y, np.zeros(4), np.full(4, 75.0), 2000)
        np.testing.assert_allclose(est[-1], np.linalg.solve(k, y), rtol=1e-6)

    def test_jacobian_matches_finite_differences(self):
        k, t, b = small_problem()
        y = k @ (t * np.linspace(0.8, 1.3, t.size)) + b
        _, jacs = MC.unfold(k, y, b, t, 4, jacobian_at=(2, 4))
        for it in (2, 4):
            fd = np.zeros_like(jacs[it])
            for i in range(y.size):
                h = 1e-6 * y[i]
                yp, ym = y.copy(), y.copy()
                yp[i] += h
                ym[i] -= h
                fd[:, i] = (MC.unfold(k, yp, b, t, it)[0][-1] - MC.unfold(k, ym, b, t, it)[0][-1]) / (2 * h)
            np.testing.assert_allclose(jacs[it], fd, rtol=1e-5, atol=1e-9)

    def test_batch_equals_single(self):
        k, t, b = small_problem()
        ys = np.array([k @ (t * s) + b for s in (0.9, 1.0, 1.1)])
        batch = MC.unfold(k, ys, b, t, 5)[0][-1]
        for y, got in zip(ys, batch):
            np.testing.assert_allclose(got, MC.unfold(k, y, b, t, 5)[0][-1], rtol=1e-12)


class CovarianceTest(unittest.TestCase):
    def test_same_event_difference_vanishes_for_identity(self):
        """K = identity, no background: u = y = t event by event, so Var(u - t) = 0."""
        n = 4
        v = np.diag([4.0, 9.0, 1.0, 2.0])
        model = types.SimpleNamespace(truth_sumw2=np.diag(v), migration_sumw2=v)
        unf = MC.Unfolded(1, np.ones(n), np.eye(n), v.copy(), np.zeros((n, n)), np.zeros((n, n)))
        np.testing.assert_allclose(MC.difference_covariance(unf, model, same_events=True), 0.0, atol=1e-12)
        np.testing.assert_allclose(MC.difference_covariance(unf, model, same_events=False), 2 * v)

    def test_normalised_jacobian(self):
        x = np.array([3.0, 5.0, 2.0, 7.0])
        idx = np.array([0, 1, 3])
        shape, jac = MC.normalised(x, idx)
        fd = np.zeros((3, 3))
        for c, i in enumerate(idx):
            xp = x.copy()
            xp[i] += 1e-7
            fd[:, c] = (MC.normalised(xp, idx)[0] - shape) / 1e-7
        np.testing.assert_allclose(jac, fd, rtol=1e-5)
        self.assertAlmostEqual(shape.sum(), 1.0)

    def test_chi2_of_standard_normal(self):
        rng = np.random.default_rng(0)
        a = rng.normal(size=(6, 6))
        v = a @ a.T + np.eye(6)
        draws = [MC.chi2(np.linalg.cholesky(v) @ rng.normal(size=6), v)[0] for _ in range(4000)]
        self.assertAlmostEqual(np.mean(draws), 6.0, delta=0.25)


class MaskAndFBTest(unittest.TestCase):
    def test_symmetric_mask(self):
        keep = np.ones(2 * 6, bool)
        keep[0] = False                       # interval 0, eta 0
        keep[6 + 4] = False                   # interval 1, eta 4
        sym = MC.symmetric_mask(keep, 6)
        self.assertFalse(sym[5])
        self.assertFalse(sym[6 + 1])
        self.assertEqual(int((~sym).sum()), 4)

    def test_forward_backward(self):
        n_eta = 4
        model = types.SimpleNamespace(n_eta=n_eta, kept=np.arange(n_eta))
        x = np.array([1.0, 2.0, 4.0, 3.0])            # eta bins -2,-1,+1,+2 (index 0..3)
        fb, v, pairs = MC.forward_backward(model, x, np.arange(4), np.eye(4))
        np.testing.assert_allclose(fb, [4.0 / 2.0, 3.0 / 1.0])
        self.assertEqual(pairs, [(2, 1), (3, 0)])
        self.assertEqual(v.shape, (2, 2))


class ReplicaTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fam = build_family(toy_events(n=6000, seed=4), "nominal", "full")

    def test_replica_bookkeeping(self):
        rep = MC.replica_family(self.fam, np.random.default_rng(1))
        t = RB.project(rep.truth, (0, 1, 2))[0]
        rt = RB.project(rep.response, (0, 1, 4), t.shape)[0]
        mi = RB.project(rep.miss, (0, 1, 2), t.shape)[0]
        np.testing.assert_allclose(t, rt + mi, rtol=1e-12, atol=1e-12)
        mm = RB.project(rep.response, (2, 3), rep.measured.w.shape)[0]
        np.testing.assert_allclose(rep.measured.w, mm + rep.fake.w, rtol=1e-12, atol=1e-12)

    def test_scaled_poisson_moments(self):
        rng = np.random.default_rng(2)
        w, w2 = np.array([10.0, 3.0]), np.array([4.0, 2.0])
        draws = np.array([MC._scaled_poisson(w, w2, rng)[0] for _ in range(20000)])
        np.testing.assert_allclose(draws.mean(0), w, rtol=0.01)
        np.testing.assert_allclose(draws.var(0), w2, rtol=0.05)

    def test_reweight_identity_and_normalisation(self):
        same = MC.reweight_family(self.fam, lambda pt, eta, cat: np.ones_like(pt), renormalise=False)
        np.testing.assert_allclose(same.response.w, self.fam.response.w)
        np.testing.assert_allclose(same.measured.w, self.fam.measured.w)
        tilt = MC.reweight_family(self.fam, lambda pt, eta, cat: 1 + 0.3 * eta, renormalise=True)
        self.assertAlmostEqual(tilt.truth.w.sum(), self.fam.truth.w.sum(), places=6)
        self.assertTrue(all(c.passed for c in RB.identities(tilt)))


class ToyAndBottomLineTest(unittest.TestCase):
    def test_toys_reproducible(self):
        mu, w = np.array([100.0, 50.0]), np.array([0.5, 2.0])
        a = MC.poisson_toys(mu, w, 10, np.random.default_rng(9))
        b = MC.poisson_toys(mu, w, 10, np.random.default_rng(9))
        np.testing.assert_array_equal(a, b)

    def test_bottom_line_null_size(self):
        k, t, b = small_problem(rows=9, cols=6)
        model = types.SimpleNamespace(kernel=k)
        res = MC.bottom_line(model, t, t, b, np.ones(9), 2, count=2000, seed=3)
        self.assertLess(abs(res["reco"]["power"] - 0.05), 0.02)
        self.assertLess(abs(res["unfolded"]["power"] - 0.05), 0.02)



class LowEtaBinnedTest(unittest.TestCase):
    """Eta-binned low (gen 40-50, pTave 45-50) truth columns versus the eta-integrated column."""

    @classmethod
    def setUpClass(cls):
        ev = toy_events(n=8000, seed=21)
        ev["gcat"] = np.where((ev["gpt"] >= 45) & (np.abs(ev["geta"]) <= 1.9), 2, 1)   # fiducial from 45 GeV
        cls.fam = build_family(ev, "nominal", "full")
        cls.edges = [50, 70, 100, 150, 200]
        lay = RB.extended_flatten(cls.fam, cls.edges)
        cls.keep = np.ones(lay.n_reported, bool)
        cls.m_int = MC.build_model(cls.fam, cls.edges, cls.keep, low_eta_binned=False)
        cls.m_eta = MC.build_model(cls.fam, cls.edges, cls.keep, low_eta_binned=True)

    def test_shapes_and_folding_agree(self):
        mi, me = self.m_int, self.m_eta
        self.assertEqual(mi.n_low_free, 1)
        self.assertEqual(me.n_low_free, me.n_eta)
        lo = MC.low_free_block(me)
        self.assertAlmostEqual(me.prior[lo].sum(), mi.prior[-1], places=8)
        np.testing.assert_allclose(me.kernel[:, lo] @ me.prior[lo], mi.kernel[:, -1] * mi.prior[-1], rtol=1e-10)
        np.testing.assert_allclose(me.background, mi.background, rtol=1e-12)
        np.testing.assert_allclose(me.kernel @ me.prior + me.background, mi.kernel @ mi.prior + mi.background,
                                   rtol=1e-10)

    def test_technical_closure(self):
        me = self.m_eta
        est, _ = MC.unfold_model(me, me.measured, 3, 1.0)
        ok = me.prior > 0
        np.testing.assert_allclose(est[-1][ok], me.prior[ok], rtol=1e-10)

    def test_low_block_comparison(self):
        me, mi = self.m_eta, self.m_int
        self.assertIsNone(MC.low_block_comparison(mi, mi.prior, mi.prior, np.eye(mi.prior.size)))
        row = MC.low_block_comparison(me, me.prior, me.prior, np.diag(np.abs(me.prior) + 1))
        self.assertEqual(row["interval"], (45.0, 50.0))
        self.assertAlmostEqual(row["chi2_yield"], 0.0, places=10)

    def test_reported_identical_at_k1_only(self):
        me, mi = self.m_eta, self.m_int
        y = me.measured * (1 + 0.05 * np.sin(np.arange(me.measured.size)))     # not a fixed point
        ue = MC.unfold_model(me, y, 3, 1.0)[0]
        ui = MC.unfold_model(mi, y, 3, 1.0)[0]
        n = me.n_reported_free
        np.testing.assert_allclose(ue[0][:n], ui[0][:n], rtol=1e-12)
        self.assertGreater(np.max(np.abs(ue[2][:n] / ui[2][:n] - 1)), 1e-9)


class RefoldTest(unittest.TestCase):
    """Refold test in every reco block (low block plus each pT interval)."""

    def setUp(self):
        n_eta, n_int = 3, 2
        rows = np.array([0, 1, 2, 3, 5, 6, 7, 8])          # row id 4 (interval 0, eta 1) is masked
        rng = np.random.default_rng(11)
        k = rng.uniform(0.1, 1.0, (len(rows), 4)) * 0.2
        self.model = types.SimpleNamespace(kernel=k, background=rng.uniform(1, 3, len(rows)),
                                           rows=rows, n_eta=n_eta)
        self.edges = [50.0, 60.0, 70.0]
        self.u = rng.uniform(100, 200, 4)
        self.e = 0.5
        self.y = k @ self.u + self.e * self.model.background
        self.n_int = n_int

    def test_blocks_partition_rows(self):
        blocks = MC.refold_blocks(self.model, self.edges)
        self.assertEqual([lab for lab, _ in blocks], ["45-50 (reco low block)", "50-60", "60-70"])
        np.testing.assert_array_equal(blocks[0][1], [0, 1, 2])
        np.testing.assert_array_equal(blocks[1][1], [3, 4])      # row ids 3 and 5
        np.testing.assert_array_equal(blocks[2][1], [5, 6, 7])   # row ids 6, 7, 8
        allpos = np.sort(np.concatenate([b for _, b in blocks]))
        np.testing.assert_array_equal(allpos, np.arange(len(self.model.rows)))

    def test_low_block_matches_legacy_check(self):
        y = self.y * 1.03
        w2 = np.abs(y)
        legacy, ndf, _ = MC.refold_check(self.model, self.u, y, w2, self.e, self.model.n_eta)
        rows, _ = MC.refold_table(self.model, self.edges, self.u, y, w2, self.e,
                                  self.u[None, :], self.y[None, :], w2)
        self.assertAlmostEqual(rows[0]["chi2"], legacy, places=10)
        self.assertEqual(rows[0]["ndf"], ndf)
        self.assertEqual(rows[-1]["block"], "all rows")
        self.assertAlmostEqual(rows[-1]["chi2"], sum(r["chi2"] for r in rows[:-1]), places=8)

    def test_exact_refold_and_detection(self):
        w2 = np.abs(self.y)
        rng = np.random.default_rng(5)
        toy_y = self.y + rng.normal(0, 1, (400, len(self.y))) * np.sqrt(w2)
        toy_u = np.broadcast_to(self.u, (400, self.u.size))
        rows, r = MC.refold_table(self.model, self.edges, self.u, self.y, w2, self.e, toy_u, toy_y, w2)
        np.testing.assert_allclose(r, 0, atol=1e-12)
        self.assertTrue(all(x["p_toy"] > 0.99 for x in rows))
        shifted = self.y + 6 * np.sqrt(w2)
        rows, _ = MC.refold_table(self.model, self.edges, self.u, shifted, w2, self.e, toy_u, toy_y, w2)
        self.assertTrue(all(x["p_toy"] < 0.01 for x in rows))

if __name__ == "__main__":
    unittest.main()
