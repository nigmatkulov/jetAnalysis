"""Analytic checks of hist_analysis/python/eta_resolution.py (fold, widths, frames, errors)."""

import math
import unittest

import numpy as np

from hist_analysis.python import eta_resolution as ER

DELTA_EDGES = np.round(np.linspace(-0.4, 0.4, 161), 9)
PT_EDGES = np.array([10., 30., 50., 80., 100., 120., 150., 180., 220., 280., 350., 450., 540., 1010.])
ETA_EDGES = np.round(-5.2 + 10.4 * np.arange(105) / 104, 9)


def residuals(kernel, eta_weights, pt_bin=1, sumw2_scale=1.0):
    """Synthetic TH3 content: kernel[delta] x eta_weights[eta] in one pT bin."""
    values = np.zeros((160, 13, 104))
    values[:, pt_bin, :] = np.outer(kernel, eta_weights)
    return ER.Residuals("synthetic", values, values * sumw2_scale, DELTA_EDGES, PT_EDGES, ETA_EDGES)


def gaussian_kernel(sigma, mean=0.0):
    """Exact bin integrals of N(mean, sigma) over the Delta bins (normalised inside the range)."""
    cdf = np.array([0.5 * math.erfc(-(x - mean) / (sigma * math.sqrt(2))) for x in DELTA_EDGES])
    k = np.diff(cdf)
    return k / k.sum()


def delta_kernel():
    """All weight in the bin [0, 0.005): reco = ref + Delta with Delta in [0, 0.005)."""
    k = np.zeros(160)
    k[80] = 1.0
    return k


class FrameTest(unittest.TestCase):
    def test_maps_follow_analysis_contract(self):
        # AnalysisContract.h: MC etaCM = Pb-going -(eta + shift), p-going eta - shift; etaLab flips Pb-going.
        eta = np.array([-2.0, 0.0, 1.3])
        np.testing.assert_allclose(ER.frame_map("cm", "Pbgoing")(eta), -(eta + 0.465))
        np.testing.assert_allclose(ER.frame_map("cm", "pgoing")(eta), eta - 0.465)
        np.testing.assert_allclose(ER.frame_map("lab", "Pbgoing")(eta), -eta)
        np.testing.assert_allclose(ER.frame_map("lab", "pgoing")(eta), eta)
        for frame in ER.FRAMES:
            np.testing.assert_allclose(ER.frame_map(frame, "pp")(eta), eta)
        with self.assertRaises(ValueError):
            ER.frame_map("cm", "combined")

    def test_native_edges_in_cm_are_shifted_lattice(self):
        res = residuals(delta_kernel(), np.ones(104))
        edges = ER.native_edges(res, ER.frame_map("cm", "pgoing"), -2.0, 2.0)
        np.testing.assert_allclose(np.diff(edges), 0.1, atol=1e-9)
        self.assertAlmostEqual(((edges[0] + 0.465) / 0.1) % 1.0 + 1e-9, 1e-9, places=6)

    def test_detector_window(self):
        self.assertEqual(ER.detector_window(ER.frame_map("cm", "Pbgoing"), 2.5), (-2.965, 2.035))


class IntervalTest(unittest.TestCase):
    def test_misaligned_interval_raises(self):
        res = residuals(delta_kernel(), np.ones(104))
        with self.assertRaises(ValueError):
            ER.pt_slice(res, (180., 200.))
        with self.assertRaises(ValueError):
            ER.eta_slice(res, (0.05, 0.8))
        self.assertEqual(ER.pt_slice(res, (350., 540.)), slice(10, 12))


class WidthTest(unittest.TestCase):
    def test_core_recovers_sigma_with_tails(self):
        for sigma in (0.006, 0.02):
            core = gaussian_kernel(sigma)
            tail = gaussian_kernel(4 * sigma)
            y = 0.9 * core + 0.1 * tail
            w = ER.width(DELTA_EDGES, y * 1e6, np.sqrt(y * 1e6))
            self.assertTrue(w.fit_ok)
            # +-2 RMS core fit of a 10% wide admixture: sigma within 8% (bias of the estimator itself,
            # same estimator as the JER); RMS is much larger than sigma.
            self.assertLess(abs(w.core_sigma / sigma - 1.0), 0.08, sigma)
            self.assertGreater(w.rms, 1.3 * w.core_sigma)

    def test_pure_gaussian_fine_binning(self):
        y = gaussian_kernel(0.006) * 1e7
        w = ER.width(DELTA_EDGES, y, np.sqrt(y))
        self.assertLess(abs(w.core_sigma / 0.006 - 1.0), 0.01)
        self.assertLess(abs(w.core_mean), 2e-4)

    def test_empty_cell_is_nan_not_error(self):
        w = ER.width(DELTA_EDGES, np.zeros(160), np.zeros(160))
        self.assertTrue(math.isnan(w.core_sigma))


class FoldTest(unittest.TestCase):
    def setUp(self):
        eta = 0.5 * (ETA_EDGES[1:] + ETA_EDGES[:-1])
        self.eta_weights = np.exp(-0.5 * (eta / 2.0) ** 2)

    def test_delta_kernel_is_identity_in_native_bins(self):
        # Delta in [0, 0.005) with nsub=10 points keeps every point inside its 0.1 bin (ref point at
        # most 0.095 above the low edge + 0.00475 < 0.1): ratio exactly 1, purity 1, ratio error 0.
        res = residuals(delta_kernel(), self.eta_weights)
        mapping = ER.frame_map("detector", "pp")
        edges = ER.native_edges(res, mapping, -3.0, 3.0)
        fd = ER.fold(res, (30., 50.), mapping, edges, nsub=10)
        r, e = ER.migration_ratio(fd)
        np.testing.assert_allclose(r, 1.0, atol=1e-12)
        np.testing.assert_allclose(e, 0.0, atol=1e-12)
        p, s = ER.purity_stability(fd)
        np.testing.assert_allclose(p, 1.0, atol=1e-12)
        np.testing.assert_allclose(s, 1.0, atol=1e-12)

    def test_conservation_and_ref_exact_in_native_bins(self):
        res = residuals(gaussian_kernel(0.03), self.eta_weights)
        mapping = ER.frame_map("cm", "Pbgoing")
        edges = ER.native_edges(res, mapping, -10.0, 10.0)        # all 105 mapped edges
        fd = ER.fold(res, (30., 50.), mapping, edges, nsub=10)
        self.assertAlmostEqual(fd.ref.sum(), res.values.sum(), places=12)
        self.assertAlmostEqual(fd.reco.sum(), res.values.sum(), places=12)
        # Native edges: the ref bins reproduce the input eta bins exactly (CM Pb-going reverses the order).
        np.testing.assert_allclose(fd.ref[1:-1][::-1], self.eta_weights, rtol=1e-12)
        self.assertEqual(fd.ref[0], 0.0)
        self.assertEqual(fd.ref[-1], 0.0)

    def test_gaussian_kernel_on_flat_distribution(self):
        flat = np.ones(104)
        res = residuals(gaussian_kernel(0.03), flat)
        mapping = ER.frame_map("detector", "pp")
        edges = ER.symmetric_edges(3.0, 0.1)
        fd = ER.fold(res, (30., 50.), mapping, edges, nsub=10)
        r, _ = ER.migration_ratio(fd)
        np.testing.assert_allclose(r, 1.0, atol=1e-9)
        p, _ = ER.purity_stability(fd)
        # Gaussian sigma 0.03 on 0.1 bins: stay probability = 1 - 2 * sigma/(w sqrt(2 pi)) (approx.)
        expected = 1.0 - 2 * 0.03 / (0.1 * math.sqrt(2 * math.pi))
        self.assertLess(abs(p.mean() - expected), 0.01)

    def test_gaussian_kernel_on_gaussian_distribution(self):
        # Independent expectation: ref eta uniform in each 0.1 bin (200 points), Delta ~ N(0, sigma)
        # integrated exactly with erf into the output bins; compared with the quadrature fold.
        s, sigma = 1.0, 0.05
        eta = 0.5 * (ETA_EDGES[1:] + ETA_EDGES[:-1])
        weights = np.exp(-0.5 * (eta / s) ** 2)
        res = residuals(gaussian_kernel(sigma), weights)
        mapping = ER.frame_map("detector", "pp")
        edges = ER.symmetric_edges(2.0, 0.1)
        fd = ER.fold(res, (30., 50.), mapping, edges, nsub=20)
        r, _ = ER.migration_ratio(fd)
        from scipy.special import erf
        reco = np.zeros(len(edges) - 1)
        ref = np.zeros(len(edges) - 1)
        for k, w in enumerate(weights):
            x = ETA_EDGES[k] + (np.arange(200) + 0.5) / 200 * 0.1
            cdf = 0.5 * (1 + erf((edges[None, :] - x[:, None]) / (sigma * math.sqrt(2))))
            reco += w * np.diff(cdf, axis=1).mean(axis=0)
            j = np.digitize(x, edges) - 1
            ok = (j >= 0) & (j < len(ref))
            np.add.at(ref, j[ok], w / 200)
        np.testing.assert_allclose(r, reco / ref, rtol=1e-3)
        # and the physics: the convolution broadens the Gaussian, reco/ref < 1 in the centre, > 1 outside
        self.assertLess(r[len(r) // 2], 1.0)
        self.assertGreater(r[0], 1.0)

    def test_acceptance_bookkeeping(self):
        res = residuals(gaussian_kernel(0.03), self.eta_weights)
        fd = ER.fold(res, (30., 50.), ER.frame_map("detector", "pp"), ER.symmetric_edges(3.0, 0.1))
        a = fd.acceptance[1.9]
        self.assertAlmostEqual(a["reco_in"] - a["ref_in"], a["migrated_in"] - a["migrated_out"], places=12)

    def test_points_on_output_edges_raise(self):
        # NSUB = 10 in the CM frame puts quadrature points exactly on symmetric 0.1 edges.
        res = residuals(gaussian_kernel(0.03), self.eta_weights)
        mapping = ER.frame_map("cm", "Pbgoing")
        with self.assertRaises(ValueError):
            ER.fold(res, (30., 50.), mapping, ER.symmetric_edges(2.0, 0.1), nsub=10)
        ER.fold(res, (30., 50.), mapping, ER.symmetric_edges(2.0, 0.1), nsub=20)
        ER.fold(res, (30., 50.), mapping, ER.symmetric_edges(2.0, 0.1), nsub=40)

    def test_low_statistics_bins_are_masked(self):
        # sumw2 = 1e6 x content: every bin has far fewer than 25 effective entries -> all NaN.
        res = residuals(gaussian_kernel(0.03), self.eta_weights, sumw2_scale=1e6)
        fd = ER.fold(res, (30., 50.), ER.frame_map("detector", "pp"), ER.symmetric_edges(2.0, 0.1), nsub=20)
        p, s = ER.purity_stability(fd, 25.0)
        r, e = ER.migration_ratio(fd, 25.0)
        self.assertTrue(np.all(np.isnan(p)) and np.all(np.isnan(s)) and np.all(np.isnan(r)))
        p0, _ = ER.purity_stability(fd)
        self.assertTrue(np.all(np.isfinite(p0)))

    def test_forward_backward_symmetric_is_one(self):
        edges = ER.symmetric_edges(2.0, 0.1)
        v = np.exp(-0.5 * (0.5 * (edges[1:] + edges[:-1])) ** 2)
        _, r, _ = ER.forward_backward(edges, v, v)
        np.testing.assert_allclose(r, 1.0)


if __name__ == "__main__":
    unittest.main()
