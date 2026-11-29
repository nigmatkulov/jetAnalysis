"""Unit tests for the smeared-gen detector model (synthetic inputs; no analysis ROOT files)."""

import math
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from hist_analysis.python import smeared_gen_model as M

REPO = Path(__file__).resolve().parents[1]
TAILS = ((1.5, 4.0, 2.2, 8.0), (1.8, 150., 1.6, 20.), (1.2, 2.6, 3.0, 3.1))


class DensityTest(unittest.TestCase):
    def test_density_is_continuous_at_the_tail_starts(self):
        for a_l, n_l, a_r, n_r in TAILS:
            for t in (-a_l, a_r):
                below, above = M.cb_density([t - 1e-9, t + 1e-9], a_l, n_l, a_r, n_r)
                self.assertAlmostEqual(below, above, delta=1e-7)

    def test_closed_form_cdf_matches_numerical_integral(self):
        mu, sigma = 0.99, 0.1
        for a_l, n_l, a_r, n_r in TAILS:
            dens = lambda r: M.cb_density((r - mu) / sigma, a_l, n_l, a_r, n_r)
            total = quad(dens, M.R_MIN, M.R_MAX, points=[mu - a_l * sigma, mu + a_r * sigma], limit=200)[0]
            for r in (0.3, mu - a_l * sigma - 0.05, mu, mu + a_r * sigma + 0.05, 1.8):
                expected = quad(dens, M.R_MIN, r, points=[x for x in (mu - a_l * sigma, mu + a_r * sigma) if x < r],
                                limit=200)[0] / total
                self.assertAlmostEqual(float(M.cb_cdf(r, mu, sigma, a_l, n_l, a_r, n_r)), expected, delta=1e-9)

    def test_inverse_cdf_round_trip_and_monotonic(self):
        u = np.linspace(1e-12, 1 - 1e-12, 20001)
        for a_l, n_l, a_r, n_r in TAILS:
            r = M.cb_inverse_cdf(u, 0.995, 0.08, a_l, n_l, a_r, n_r)
            self.assertTrue(np.all(np.diff(r) >= 0))
            self.assertTrue(np.all((r >= M.R_MIN) & (r <= M.R_MAX)))
            back = M.cb_cdf(r, 0.995, 0.08, a_l, n_l, a_r, n_r)
            inner = (r > M.R_MIN) & (r < M.R_MAX)
            np.testing.assert_allclose(back[inner], u[inner], atol=1e-9)

    def test_sampling_reproduces_gaussian_limit(self):
        rng = np.random.default_rng(20261127)
        r = M.cb_inverse_cdf(rng.random(400000), 1.0, 0.05, 5.0, 50., 5.0, 50.)
        self.assertAlmostEqual(r.mean(), 1.0, delta=5e-4)
        self.assertAlmostEqual(r.std(), 0.05, delta=5e-4)


class FitTest(unittest.TestCase):
    def test_bin_average_is_exact_for_constants_and_lines(self):
        edges = np.array([0., 0.5, 2., 3.])
        np.testing.assert_allclose(M.bin_average(lambda x: 0 * x + 2., edges), 2.)
        np.testing.assert_allclose(M.bin_average(lambda x: 3 * x, edges), 3 * 0.5 * (edges[1:] + edges[:-1]))

    def test_gaussian_core_fit_recovers_width_on_coarse_bins(self):
        edges = np.linspace(0, 2, 51)                     # 0.04 bins, as in the template
        mu, sigma = 0.995, 0.05
        expected = 1e6 * np.diff([0.5 * (1 + math.erf((x - mu) / (sigma * math.sqrt(2)))) for x in edges])
        fit = M.fit_gaussian_core(edges, expected, np.sqrt(expected) + 1e-9)
        self.assertAlmostEqual(fit.values[1], mu, delta=1e-4)
        self.assertAlmostEqual(fit.values[2], sigma, delta=2e-4)

    def test_efficiency_fit_recovers_parameters(self):
        edges = np.linspace(10, 1010, 101)
        truth = (0.97, 12., 3.)
        centres = 0.5 * (edges[1:] + edges[:-1])
        den = np.full(len(centres), 1e5)
        num = den * M.bin_average(lambda x: M.efficiency_function(x, *truth), edges)
        fit = M.fit_efficiency(edges, num, den, num, den)
        np.testing.assert_allclose(fit.values, truth, rtol=2e-3)

    def test_jer_nsc_fit_recovers_parameters(self):
        pt = np.array([40., 65., 90., 110., 135., 165., 200., 250., 315., 400., 495., 740.])
        truth = (2.0, 0.85, 0.04)
        sigma = M.jer_nsc(pt, *truth)
        fit = M.fit_jer_nsc(pt, sigma, 1e-4 * np.ones_like(pt))
        np.testing.assert_allclose(M.jer_nsc(pt, *fit.values), sigma, rtol=1e-6)


class SlicingTest(unittest.TestCase):
    def test_model_slices_start_at_30_without_lower_anchor(self):
        self.assertEqual(M.MODEL_PT_SLICES[:3], ((30., 40.), (40., 50.), (50., 80.)))
        self.assertEqual(M.MODEL_PT_SLICES[2:], M.JER_PT_SLICES[1:])
        edges = [e for s in M.MODEL_PT_SLICES for e in s]
        self.assertTrue(all(a == b for a, b in zip(edges[1:-1:2], edges[2::2])))   # contiguous


class LowPtClampTest(unittest.TestCase):
    def test_low_pt_clamps(self):
        edges = np.array([-1., 0., 1.])
        eff = M.EfficiencyModel(edges, np.array([[0.99, 12., 3.], [0.98, 10., 2.]]))
        core = M.CoreModel(edges, np.array([[0.99, 0.002, -0.0001]] * 2), np.array([[2., 0.9, 0.04]] * 2))
        tails = M.TailModel(((-1., 0.), (0., 1.)), np.array([3., 4.]), np.array([5., 6.]),
                            np.array([[2.5, -0.1, 0.]] * 2), np.array([[2.0, 0.1, 0.]] * 2))
        for pt in (5., 15., 20.):
            self.assertEqual(float(eff(pt, 0.5)), float(eff(20., 0.5)))
        self.assertNotEqual(float(eff(25., 0.5)), float(eff(20., 0.5)))
        for pt in (5., 20., 30.):
            self.assertEqual(float(core.mu(pt, 0.5)), float(core.mu(30.5, 0.5)))
            self.assertEqual(float(core.sigma(pt, 0.5)), float(core.sigma(30.5, 0.5)))
            self.assertEqual([float(v) for v in tails.parameters(pt, 0.5)], [float(v) for v in tails.parameters(30.5, 0.5)])
        self.assertNotEqual(float(core.sigma(31., 0.5)), float(core.sigma(30.5, 0.5)))


class HighPtCapTest(unittest.TestCase):
    def test_per_eta_cap_stops_extrapolation(self):
        edges = np.array([-1., 0., 1.])
        core = M.CoreModel(edges, np.array([[0.99, 0.002, -0.0001]] * 2), np.array([[2., 0.9, 0.04]] * 2),
                           pt_max=np.array([300., 700.]))
        self.assertEqual(float(core.mu(900., -0.5)), float(core.mu(300., -0.5)))
        self.assertEqual(float(core.sigma(500., -0.5)), float(core.sigma(300., -0.5)))
        self.assertNotEqual(float(core.mu(650., 0.5)), float(core.mu(300., 0.5)))
        self.assertEqual(float(core.mu(2000., 0.5)), float(core.mu(700., 0.5)))
        self.assertLessEqual(M.PT_CLAMP[1], 800.)


if __name__ == "__main__":
    unittest.main()


class ProducerModelTwinTest(unittest.TestCase):
    """The producer's SmearedGenModel (C++) must reproduce the Python model and sampler."""

    @classmethod
    def setUpClass(cls):
        import re
        from hist_analysis.python.notebook_setup import load_root
        cls.ROOT = load_root(batch=True)
        source = (REPO / "processForestSimple.C").read_text()
        match = re.search(r"class SmearedGenModel \{.*?\n\};\n", source, re.S)
        assert match, "SmearedGenModel class not found"
        if not hasattr(cls.ROOT, "SmearedGenModel"):
            cls.ROOT.gInterpreter.Declare(
                '#include "TFile.h"\n#include "TH1.h"\n#include "TNamed.h"\n#include "TMath.h"\n#include <array>\n'
                "#include <memory>\n#include <string>\n#include <vector>\n#include <algorithm>\n#include <stdexcept>\n"
                "#include <cmath>\n" + match.group(0))
        # The producer class requires v3 files (angular keys); build v3 copies of the committed files.
        import tempfile
        try:
            from test_smeared_gen_angular import v3_files          # unittest discover -s tests
        except ModuleNotFoundError:
            from tests.test_smeared_gen_angular import v3_files    # python -m unittest tests.<module>
        cls.tmp = tempfile.TemporaryDirectory()
        cls.paths = v3_files(cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_parameters_and_sampler_match_python(self):
        self.assertEqual(len(self.paths), 5)
        rng = np.random.default_rng(11)
        for path in self.paths:
            cpp = self.ROOT.SmearedGenModel(str(path))
            efficiency, core, tails, _ = M.read_model(path)
            pts = np.r_[rng.uniform(5., 1200., 300), [20., 30.5, 800., 1e4]]
            etas = np.r_[rng.uniform(-4.5, 4.5, 300), [0., -2.6, 2.6, 4.0]]
            us = rng.uniform(0., 1., len(pts))
            for pt, eta, u in zip(pts, etas, us):
                p = cpp.parameters(pt, eta)
                a_l, n_l, a_r, n_r = (float(v) for v in tails.parameters(pt, eta))
                expected = (float(efficiency(pt, eta)), float(core.mu(pt, eta)), float(core.sigma(pt, eta)), a_l, n_l, a_r, n_r)
                got = (p.eff, p.mu, p.sigma, p.alphaL, p.nL, p.alphaR, p.nR)
                np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-14, err_msg=f"{path.name} pt={pt} eta={eta}")
                r_py = float(M.cb_inverse_cdf(u, *expected[1:]))
                self.assertAlmostEqual(self.ROOT.SmearedGenModel.sampleR(u, p), r_py, delta=1e-9)

    def test_cpp_draws_follow_the_model_cdf(self):
        from scipy.stats import kstest
        cpp = self.ROOT.SmearedGenModel(str(self.paths[0]))
        rng = np.random.default_rng(20261128)
        for pt, eta in ((35., 0.3), (120., -1.5), (600., 2.2), (60., 2.9)):
            p = cpp.parameters(pt, eta)
            draws = np.array([self.ROOT.SmearedGenModel.sampleR(u, p) for u in rng.random(200000)])
            args = (p.mu, p.sigma, p.alphaL, p.nL, p.alphaR, p.nR)
            self.assertGreater(kstest(draws, lambda r: M.cb_cdf(r, *args)).pvalue, 1e-3, f"pt={pt} eta={eta}")
