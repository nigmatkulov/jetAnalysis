"""Tests for hist_analysis/python/gen_reweight.py: analytic cell averages, per-interval renormalisation, lookup and
the y = K t' + b construction."""

import math
import types
import unittest

import numpy as np

from hist_analysis.python import gen_reweight as GR
from hist_analysis.python import mc_closure as MC


def gaus_integral(a, b, amp, mean, sigma):
    """Analytic integral of ROOT gaus over [a, b]."""
    s2 = math.sqrt(2.0) * sigma
    return amp * sigma * math.sqrt(math.pi / 2.0) * (math.erf((b - mean) / s2) - math.erf((a - mean) / s2))


ETA = np.round(np.arange(-3.6, 3.6001, 0.1), 10)       # producer gen eta_CM axis: 72 bins of 0.1
PT = np.arange(0.0, 1000.001, 10.0)                       # producer gen pT_ave axis: 100 bins of 10 GeV


class CellAverageTest(unittest.TestCase):
    def test_user_form_matches_analytic_integral(self):
        avg = GR.cell_average(lambda x: GR.gaussian_sum(x), ETA)
        exact = np.array([sum(gaus_integral(a, b, *c) for c in GR.USER_COMPONENTS) / (b - a)
                          for a, b in zip(ETA[:-1], ETA[1:])])
        np.testing.assert_allclose(avg, exact, rtol=1e-10, atol=1e-14)

    def test_average_differs_from_centre_value(self):
        # near the narrow component the centre value is biased by O(width^2 w''/24); the test documents why the
        # cell average is used
        avg = GR.cell_average(lambda x: GR.gaussian_sum(x), np.array([1.4, 1.5]))
        centre = GR.gaussian_sum(np.array([1.45]))
        self.assertGreater(abs(avg[0] / centre[0] - 1), 1e-4)

    def test_peak_amplitude_convention(self):
        self.assertAlmostEqual(float(GR.gaus(1.5, 1.0, 1.5, 0.5)), 1.0)
        self.assertAlmostEqual(float(GR.gaussian_sum(np.array([-1.0]))[0]), 1.0 + math.exp(-0.5 * (2.5 / 0.5) ** 2))

    def test_flow_bins(self):
        w = GR.cell_average_with_flow(lambda x: GR.gaussian_sum(x), ETA)
        self.assertEqual(len(w), len(ETA) + 1)
        np.testing.assert_allclose(w[1:-1], GR.cell_average(lambda x: GR.gaussian_sum(x), ETA))
        self.assertAlmostEqual(w[0], gaus_integral(-3.7, -3.6, 1, -1, 1) / 0.1 + gaus_integral(-3.7, -3.6, 1, 1.5, .5) / .1,
                               places=12)

    def test_producer_ratio(self):
        x = np.array([-1.0, 0.0, 0.7])
        norm = lambda x, m, s: np.exp(-0.5 * ((x - m) / s) ** 2) / (s * math.sqrt(2 * math.pi))
        exp = sum(f * norm(x, m, s) for f, m, s in GR.PRODUCER_TARGETS) / norm(x, 0.0, 0.9)
        np.testing.assert_allclose(GR.producer_ratio(x), exp, rtol=1e-12)


class RenormalisationTest(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(5)
        self.ref = rng.uniform(0.0, 100.0, (len(PT) + 1, len(ETA) + 1))
        self.intervals = [(40, 50), (50, 60), (160, 180), (300, 500)]
        self.rw = GR.build(self.ref, PT, ETA, self.intervals)

    def test_interval_groups(self):
        g = GR.interval_groups(PT, self.intervals)
        self.assertEqual(len(g), len(PT) + 1)
        b = lambda x: int(np.digitize(x, PT))               # ROOT bin of a pT value
        self.assertEqual(g[b(165)], g[b(175)])
        self.assertEqual(g[b(305)], g[b(495)])
        self.assertNotEqual(g[b(45)], g[b(55)])
        self.assertNotEqual(g[b(25)], g[b(35)])              # outside the intervals: one group per native bin
        self.assertEqual(len(set(g)), len(g) - 1 - 19)       # 160-180 merges 2 bins, 300-500 merges 20
        with self.assertRaises(ValueError):
            GR.interval_groups(PT, [(45, 60)])

    def test_yield_preserved_per_interval(self):
        new = self.rw.apply(self.ref)
        for lo, hi in self.intervals + [(20, 30), (900, 910)]:
            rows = [i for i in range(1, len(PT)) if lo <= 0.5 * (PT[i - 1] + PT[i]) < hi]
            self.assertAlmostEqual(new[rows].sum() / self.ref[rows].sum(), 1.0, places=12)

    def test_only_eta_shape_changes(self):
        # inside one interval every native pT bin gets the same eta weights (same constant), so the ratio of two
        # eta cells equals the ratio of their cell averages
        tab = self.rw.table
        i1, i2 = int(np.digitize(305, PT)), int(np.digitize(455, PT))
        np.testing.assert_allclose(tab[i1], tab[i2], rtol=1e-14)
        j1, j2 = int(np.digitize(-1.05, ETA)), int(np.digitize(1.45, ETA))
        self.assertAlmostEqual(tab[i1, j1] / tab[i1, j2], self.rw.eta_weights[j1] / self.rw.eta_weights[j2], places=12)

    def test_weight_function_lookup_with_reweight_family_centres(self):
        fn = self.rw.weight_function()
        pc, ec = MC._centres(PT), MC._centres(ETA)
        i, j = np.array([0, 5, 17, 100]), np.array([0, 10, 50, 72])
        np.testing.assert_allclose(fn(pc[i], ec[j], np.full(4, 2)), self.rw.table[i, j])
        np.testing.assert_allclose(fn(pc[i], ec[j], np.full(4, 1)), 1.0)


class FoldedPseudoDataTest(unittest.TestCase):
    def test_k_t_plus_b(self):
        rng = np.random.default_rng(1)
        layout_truth = rng.uniform(10, 50, 8)
        groups = [("reported", "a", [0]), ("reported", "b", [1]), ("fid4050", "c", [2, 3, 4]), ("underflow", "d", [5])]
        prior = np.array([layout_truth[js].sum() for _, _, js in groups])
        kernel = rng.uniform(0.0, 0.3, (6, 4))
        background = rng.uniform(1, 5, 6)
        model = types.SimpleNamespace(groups=groups, prior=prior, kernel=kernel, background=background)
        np.testing.assert_allclose(GR.free_column_truth(model, layout_truth), prior)
        np.testing.assert_allclose(GR.column_weights(model, layout_truth), 1.0)
        w = np.array([1.2, 0.8, 1.1, 0.9, 1.0, 1.0, 3.0, 3.0])   # columns 6, 7 are fixed (background) columns
        tp = GR.free_column_truth(model, layout_truth * w)
        cw = GR.column_weights(model, layout_truth * w)
        # fid4050 column: yield-weighted mean of its members' weights
        exp = (layout_truth[2:5] * w[2:5]).sum() / layout_truth[2:5].sum()
        self.assertAlmostEqual(cw[2], exp, places=13)
        np.testing.assert_allclose(GR.folded_pseudo_data(model, tp), kernel @ (prior * cw) + background)
        err = GR.model_error(GR.folded_pseudo_data(model, tp), GR.folded_pseudo_data(model, tp), np.ones(6))
        self.assertEqual(err["rel_max"], 0.0)
        self.assertEqual(err["pull_rms"], 0.0)


if __name__ == "__main__":
    unittest.main()
