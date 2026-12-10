"""Unit tests for hist_analysis/python/technical_closure.py on synthetic responses (no ROOT input needed)."""

import unittest

import numpy as np

from hist_analysis.python import mc_closure as MC
from hist_analysis.python import technical_closure as TC


def _toy(n=6, seed=1):
    """Diagonally dominant migration [reco, truth], truth with inefficiency, positive effective fakes."""
    rng = np.random.default_rng(seed)
    mig = np.diag(rng.uniform(50, 100, n)) + rng.uniform(0, 5, (n, n))
    truth = mig.sum(0) * rng.uniform(1.1, 1.4, n)          # misses: truth > matched truth
    fakes = rng.uniform(5, 20, n)
    reco = mig.sum(1) + fakes
    return TC.MatchedGrid(None, None, None, None, None, None, truth, truth.copy(), reco, reco.copy(), mig,
                          truth - mig.sum(0), fakes)


class GridTests(unittest.TestCase):
    def test_grid_layout(self):
        edges = [50.0, 60.0, 80.0]
        self.assertEqual(TC.grid_intervals(edges), [(45.0, 50.0), (50.0, 60.0), (60.0, 80.0)])
        self.assertEqual(TC.n_grid(edges), 3 * TC.N_ETA)
        pt, eta = TC.grid_centres(edges)
        self.assertEqual(len(pt), 3 * TC.N_ETA)
        self.assertAlmostEqual(pt[0], 47.5)
        self.assertAlmostEqual(eta[0], -1.85)
        self.assertAlmostEqual(eta[TC.N_ETA - 1], 1.85)


class PseudoDataTests(unittest.TestCase):
    def test_fixed_and_proportional(self):
        mg = _toy()
        t2 = mg.truth * np.linspace(0.8, 1.2, len(mg.truth))
        y_fix = TC.pseudo_data(mg.kernel, mg.truth, t2, mg.effective_fake, "fixed")
        np.testing.assert_allclose(y_fix - mg.kernel @ t2, mg.effective_fake)
        y_pro = TC.pseudo_data(mg.kernel, mg.truth, t2, mg.effective_fake, "proportional")
        # the background keeps its fraction of every reco cell
        np.testing.assert_allclose((y_pro - mg.kernel @ t2) / y_pro, mg.effective_fake / mg.reco)
        # identity: both conventions reproduce the training reco
        for fm in ("fixed", "proportional"):
            np.testing.assert_allclose(TC.pseudo_data(mg.kernel, mg.truth, mg.truth, mg.effective_fake, fm), mg.reco)


class UnfoldTests(unittest.TestCase):
    def test_identity_fixed_point(self):
        mg = _toy()
        est, _ = MC.unfold(mg.kernel, mg.reco, mg.effective_fake, mg.truth, 5)
        np.testing.assert_allclose(est, np.broadcast_to(mg.truth, est.shape), rtol=1e-13)
        est_fb, k_ext = TC.fake_bin_unfold(mg, mg.reco, 5)
        np.testing.assert_allclose(est_fb[-1][:-1], mg.truth, rtol=1e-13)
        np.testing.assert_allclose(k_ext @ est_fb[-1], mg.reco, rtol=1e-13)

    def test_convergence_to_known_truth(self):
        mg = _toy()
        t2 = mg.truth * np.linspace(0.7, 1.3, len(mg.truth))
        y = TC.pseudo_data(mg.kernel, mg.truth, t2, mg.effective_fake, "fixed")
        est, _ = MC.unfold(mg.kernel, y, mg.effective_fake, mg.truth, 2000)
        np.testing.assert_allclose(est[-1], t2, rtol=1e-6)
        # The fake-bin model (RooUnfold handle_fakes) has n + 1 columns for n reco rows on a square grid, so its
        # solution is not unique: the iterated fake normalisation trades against the truth. Only the refold must
        # reach the pseudo-data; the truth need not be t' exactly.
        est_fb, k_ext = TC.fake_bin_unfold(mg, y, 2000)
        np.testing.assert_allclose(k_ext @ est_fb[-1], y, rtol=1e-6)

    def test_factorised_matches_its_own_fake_model(self):
        """Factorised (purity -> matched unfold -> / efficiency) is exact for proportional fakes only.

        Uses the numpy replica (roounfold_k_max=0, so no ROOT objects are needed) on a toy with the
        2-interval grid of edges [50, 60] (2 x N_ETA cells), so the scenario weights have the right length.
        """
        edges = [50.0, 60.0]
        mg = _toy(n=TC.n_grid(edges), seed=3)
        _, idf = TC.m3_roounfold_trajectories(None, mg, edges, "identity", [1, 5], roounfold_k_max=0)
        np.testing.assert_allclose(idf.unfolded[5], mg.truth, rtol=1e-12)     # TC1 fixed point
        _, pro = TC.m3_roounfold_trajectories(None, mg, edges, "eta_tilt", [3000], fake_model="proportional",
                                              roounfold_k_max=0)
        np.testing.assert_allclose(pro.unfolded[3000], pro.gen, rtol=1e-5)     # own model: converges to t'
        np.testing.assert_allclose(pro.refolded[3000], pro.reco, rtol=1e-5)
        _, fix = TC.m3_roounfold_trajectories(None, mg, edges, "eta_tilt", [3000], fake_model="fixed",
                                              roounfold_k_max=0)
        self.assertGreater(np.max(np.abs(fix.unfolded[3000] / fix.gen - 1)), 1e-3)  # wrong fake model: biased

    def test_metrics_identity_zero(self):
        mg = _toy()
        n = len(mg.truth)
        tr = TC.Trajectory("toy", "identity/fixed", mg.truth, mg.reco, np.zeros(n), np.zeros(n), prior=mg.truth)
        tr.unfolded = {1: mg.truth.copy()}
        tr.refolded = {1: mg.reco.copy()}
        r = TC.metrics(tr)[0]
        for key in ("start_l1", "unf_l1", "unf_max", "refold_l1", "refold_max"):
            self.assertEqual(r[key], 0.0)


if __name__ == "__main__":
    unittest.main()
