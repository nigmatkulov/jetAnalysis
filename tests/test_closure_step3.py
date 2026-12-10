"""Unit tests for hist_analysis/python/closure_step3.py (synthetic layouts, no ROOT input)."""

import unittest

import numpy as np

from hist_analysis.python import closure_step3 as S3
from tests.test_closure_step2 import N_ETA, _layout


class Step3Tests(unittest.TestCase):
    def setUp(self):
        self.lay = _layout()
        self.keep = np.ones(self.lay.n_reported, bool)
        self.keep[[0, 5, N_ETA + 3]] = False          # two masked 50-60 cells -> orphan fiducial column

    def test_models_bookkeeping_tc1_and_reported_cells(self):
        t = self.lay.truth[0]
        for name in S3.MODELS:
            m = S3.build(name, self.lay, self.keep)
            self.assertLess(S3.S2.bookkeeping(m), 1e-13, name)
            rmap = S3.reported_map(m, self.lay)
            # the prior split back onto the kept reported cells is the MC truth of those cells
            np.testing.assert_allclose(S3.reported_values(m, rmap, m.prior), t[m.kept], rtol=1e-13)
            for fm in ("fixed", "purity"):
                est = S3.unfold_grid(m, m.measured, fm, k_grid=(1, 5, 50))
                np.testing.assert_allclose(est, np.tile(m.prior, (3, 1)), rtol=1e-11)
            self.assertEqual(S3.S2.rank_and_condition(m)["rank"], len(m.prior), name)

    def test_tie_columns(self):
        g = S3.tie_groups(self.lay, self.keep)
        tied = [js for k, _, js in g if k == "tied"]
        self.assertEqual(len(tied), N_ETA - 2)
        orphan = [js for k, _, js in g if k == "fid4050"]
        self.assertEqual(len(orphan), 1)
        self.assertEqual(len(orphan[0]), 2)
        kinds = [k for k, _, _ in S3.column_groups("A_strict", self.lay, self.keep)]
        self.assertEqual(set(kinds), {"reported"})

    def test_shape_metrics(self):
        rng = np.random.default_rng(1)
        t = rng.uniform(50, 100, 40)
        samples = t * (1 + 0.01 * rng.standard_normal((400, 40)))
        cells = np.arange(10, 20)
        m0 = S3.shape_metrics(t, t, samples, cells)
        self.assertAlmostEqual(m0["chi2_ndf"], 0.0)
        self.assertAlmostEqual(m0["integral_bias"], 0.0)
        u = t.copy()
        u[cells] *= 1.05                                # a common factor cancels in the shape
        m1 = S3.shape_metrics(u, t, samples, cells)
        self.assertAlmostEqual(m1["chi2_ndf"], 0.0, places=12)
        self.assertAlmostEqual(m1["integral_bias"], 0.05)

    def test_smooth_ratio_recovers_power_law(self):
        pe = np.arange(0.0, 1001.0, 10.0)
        ee = np.round(np.arange(-3.6, 3.61, 0.1), 10)
        pc, ec = 0.5 * (pe[1:] + pe[:-1]), 0.5 * (ee[1:] + ee[:-1])
        mc = np.zeros((len(pe) + 1, len(ee) + 1))
        mc[1:-1, 1:-1] = 1e6 * (pc[:, None] / 50.0) ** -5
        ratio = lambda pt, eta: (pt / 100.0) ** (0.1 * eta)
        data = mc.copy()
        data[1:-1, 1:-1] *= ratio(pc[:, None], ec[None, :])
        var = np.maximum(data, 1e-9)
        fn = S3.smooth_ratio_function(data, var, mc, pe, ee)
        np.testing.assert_allclose(fn(np.array([95.0, 255.0]), np.array([0.55, -1.25]), np.array([2, 1])),
                                   ratio(np.array([95.0, 255.0]), np.array([0.55, -1.25])), rtol=1e-6)


if __name__ == "__main__":
    unittest.main()
