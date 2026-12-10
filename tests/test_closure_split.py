"""Unit tests of hist_analysis/python/closure_split.py (synthetic inputs, no ROOT files)."""
import unittest

import numpy as np

from hist_analysis.python import closure_split as CS


class IntervalMetricsTest(unittest.TestCase):
    def test_unbiased_gaussian_residuals_give_unit_metrics(self):
        # residuals drawn from the same distribution as the samples: chi2/ndf, pull rms ~ 1, yield pull ~ N(0, 1)
        rng = np.random.default_rng(3)
        t = rng.uniform(50, 150, 12)
        sig = np.sqrt(t)
        cells = np.arange(12)
        chi, prms = [], []
        for _ in range(200):
            samples = rng.normal(0, sig, (400, 12))
            u = t + rng.normal(0, sig)
            m = CS.interval_metrics(u, t, samples, cells)
            chi.append(m["chi2_ndf"]); prms.append(m["pull_rms"])
        self.assertAlmostEqual(np.mean(chi), 1.0, delta=0.06)
        self.assertAlmostEqual(np.mean(prms), 1.0, delta=0.05)

    def test_bias_is_detected(self):
        rng = np.random.default_rng(4)
        t = np.full(10, 100.0)
        samples = rng.normal(0, 10, (400, 10))
        u = t * (1 + 0.5 * np.linspace(-1, 1, 10))          # strong shape bias
        self.assertGreater(CS.interval_metrics(u, t, samples, np.arange(10))["chi2_ndf"], 10)


class FractionTest(unittest.TestCase):
    def test_fractions_sum_to_one(self):
        self.assertAlmostEqual(sum(CS.FRACTION.values()), 1.0)


if __name__ == "__main__":
    unittest.main()
