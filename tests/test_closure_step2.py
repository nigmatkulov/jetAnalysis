"""Unit tests for hist_analysis/python/closure_step2.py on a synthetic extended layout (no ROOT input needed)."""

import unittest

import numpy as np

from hist_analysis.python import closure_step2 as S2
from hist_analysis.python import response_binning as RB

N_ETA = 38


def _layout(n_int=2, seed=3):
    """Synthetic ExtendedLayout with the labels and column order of ``extended_flatten``."""
    rng = np.random.default_rng(seed)
    intervals = [(50 + 10 * i, 60 + 10 * i) for i in range(n_int)]
    labels = ([f"gen {a}-{b} eta{j}" for a, b in intervals for j in range(N_ETA)]
              + [f"gen 40-50 eta{j}" for j in range(N_ETA)]
              + ["out-of-selection gen <40", "out-of-selection gen 40-50"]
              + [f"out-of-selection gen {a}-{b}" for a, b in intervals]
              + [f"out-of-selection gen >={intervals[-1][1]}", "fiducial other (flow)"])
    n_rows, n_cols = (n_int + 1) * N_ETA, len(labels)
    n_rep = n_int * N_ETA
    mig = rng.uniform(0, 1, (n_rows, n_cols)) * (rng.uniform(0, 1, (n_rows, n_cols)) < 0.2)
    mig[N_ETA:, :n_rep] += np.diag(rng.uniform(20, 40, n_rep))            # diagonal reported migration
    mig[:N_ETA, n_rep:n_rep + N_ETA] += np.diag(rng.uniform(10, 20, N_ETA))  # low block
    truth = mig.sum(0) * rng.uniform(1.1, 1.5, n_cols) + 1.0
    fake = np.zeros(n_rows)
    measured = mig.sum(1) + fake
    z = lambda a: (a, a.copy())
    return RB.ExtendedLayout(z(mig), z(truth), z(measured), z(fake), [f"r{i}" for i in range(n_rows)], labels,
                             n_rep, N_ETA)


class Step2Tests(unittest.TestCase):
    def setUp(self):
        self.lay = _layout()
        self.keep = np.ones(self.lay.n_reported, bool)
        self.keep[[0, 5]] = False

    def test_groups_and_bookkeeping(self):
        g = S2.column_groups(self.lay, self.keep, eta_groups=4)
        kinds = [k for k, _, _ in g]
        self.assertEqual(kinds.count("fid4050"), 4)
        self.assertEqual(kinds.count("fail4050"), 1)
        self.assertEqual(kinds.count("underflow"), 1)
        self.assertEqual(sum(len(js) for k, _, js in g if k == "fid4050"), N_ETA)
        m = S2.build_model(self.lay, self.keep, g)
        self.assertLess(S2.bookkeeping(m), 1e-13)
        # step04 layout: masked cells, failing and underflow columns go to the background
        m04 = S2.build_model(self.lay, self.keep, S2.column_groups(self.lay, self.keep, eta_groups=1, free_fail=False,
                                                                     free_underflow=False))
        self.assertLess(S2.bookkeeping(m04), 1e-13)
        self.assertGreater(m04.background.sum(), m.background.sum())

    def test_tc1_every_fake_model(self):
        m = S2.build_model(self.lay, self.keep, S2.column_groups(self.lay, self.keep, eta_groups=4))
        for fm in S2.FAKE_MODELS:
            est, ref, _ = S2.unfold(m, m.measured, 5, fm)
            np.testing.assert_allclose(est[-1], m.prior, rtol=1e-12)
            np.testing.assert_allclose(ref[-1], m.measured, rtol=1e-12)

    def test_jacobian_matches_finite_difference(self):
        m = S2.build_model(self.lay, self.keep, S2.column_groups(self.lay, self.keep, eta_groups=4))
        y = m.measured * np.linspace(0.9, 1.1, len(m.measured))
        for fm in S2.FAKE_MODELS:
            est, _, jac = S2.unfold(m, y, 3, fm, jacobian_at=(3,))
            i = 7
            h = 1e-6 * y[i]
            y2 = y.copy()
            y2[i] += h
            est2, _, _ = S2.unfold(m, y2, 3, fm)
            np.testing.assert_allclose((est2[-1] - est[-1]) / h, jac[3][:, i], rtol=1e-4, atol=1e-8)

    def test_to_grid(self):
        m = S2.build_model(self.lay, self.keep, S2.column_groups(self.lay, self.keep, eta_groups=4))
        edges = [50.0, 60.0, 70.0]
        g, r = S2.to_grid(m, edges, m.prior, m.measured)
        self.assertEqual(len(g), 3 * N_ETA)
        self.assertTrue(np.isnan(g[N_ETA + 0]) and np.isnan(g[N_ETA + 5]))     # masked cells
        fid = m.kind == "fid4050"
        self.assertAlmostEqual(np.nansum(g[:N_ETA]), m.prior[fid].sum())
        self.assertAlmostEqual(np.nansum(r), m.measured.sum())


if __name__ == "__main__":
    unittest.main()
