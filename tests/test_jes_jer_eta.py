"""Unit tests for the factorised JES/JER parametrisation (synthetic inputs only)."""

import math
import unittest

import numpy as np

from hist_analysis.python import jes_jer_eta as J

JER_P = np.array([0.28, -1.4, 0.25, 0.30, 1.4, 0.28, 1.0, -0.01, 0.0, 0.05, 0.15])
JES_P = np.array([1.0, 0.001, 0.0005, -0.0001, 0.0002, -0.005, 0.3])


def synthetic_template(seed=20261128):
    """(R, pT, eta) template with Gaussian response: sigma = base * f(eta), mu from JES model."""
    r_edges = np.linspace(0., 2., 51)
    pt_edges = np.arange(10., 1011., 10.)
    eta_edges = np.round(np.arange(-4., 4.0001, 0.05), 6)
    pt_c, eta_c = 0.5 * (pt_edges[1:] + pt_edges[:-1]), 0.5 * (eta_edges[1:] + eta_edges[:-1])
    jer_base, jes_base = np.array([2.0, 0.9, 0.04]), np.array([0.97, 0.004, -0.0002])
    sigma = J.jer_base(pt_c, jer_base)[:, None] * J.eta_function(eta_c, JER_P, "jer")[None, :]
    mu = J.jes_base(pt_c, jes_base)[:, None] * J.eta_function(eta_c, JES_P, "jes")[None, :]
    # As in data: jets up to |eta| = 2.8 below 350 GeV, only up to 2.3 above.
    reach = np.where(pt_c < 350., 2.8, 2.3)
    counts = 2e5 * (pt_c / 30.)[:, None] ** -3 * (np.abs(eta_c)[None, :] < reach[:, None]) + 1e-3
    erf = np.vectorize(math.erf)
    z = (r_edges[:, None, None] - mu[None]) / (sigma[None] * math.sqrt(2.))
    values = np.diff(0.5 * (1 + erf(z)), axis=0) * counts[None]
    return ((r_edges, pt_edges, eta_edges), values, values.copy()), jer_base, jes_base


class FormulaTest(unittest.TestCase):
    def test_numpy_twins_match_root_formulas(self):
        from hist_analysis.python.notebook_setup import load_root
        ROOT = load_root(batch=True)
        xs = np.linspace(-3, 3, 25)
        for quantity, params in (("jer", JER_P), ("jes", JES_P)):
            tf = ROOT.TF1(f"t_{quantity}", J.ETA_FORMULAS[quantity], -3, 3)
            for k, v in enumerate(params):
                tf.SetParameter(k, float(v))
            np.testing.assert_allclose([tf.Eval(x) for x in xs], J.eta_function(xs, params, quantity), rtol=1e-12)
        for formula, func, params in ((J.JER_BASE_FORMULA, J.jer_base, [2.0, 0.9, 0.04]),
                                      (J.JES_BASE_FORMULA, J.jes_base, [0.97, 0.004, -0.0002])):
            tf = ROOT.TF1("t_base", formula, 30, 800)
            for k, v in enumerate(params):
                tf.SetParameter(k, v)
            pts = np.array([31., 100., 750.])
            np.testing.assert_allclose([tf.Eval(x) for x in pts], func(pts, params), rtol=1e-12)


class DerivationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.template, cls.jer_base, cls.jes_base = synthetic_template()
        cls.par = J.derive(cls.template, "synthetic")

    def test_recovers_truth_in_the_populated_region(self):
        pt = np.array([60., 150., 400.])
        for eta in (-2.3, -1.4, 0.0, 1.0, 2.0):
            e = np.full(3, eta)
            truth_sigma = J.jer_base(pt, self.jer_base) * J.eta_function(e, JER_P, "jer")
            truth_mu = J.jes_base(pt, self.jes_base) * J.eta_function(e, JES_P, "jes")
            np.testing.assert_allclose(self.par.jer(pt, e), truth_sigma, rtol=0.03)
            np.testing.assert_allclose(self.par.jes(pt, e), truth_mu, rtol=0.002)

    def test_continuous_in_pt_and_eta(self):
        pt = np.geomspace(31., 790., 2000)
        for eta in (-2.7, -1.4, 0.3, 2.5):
            for f in (self.par.jer, self.par.jes):
                v = f(pt, np.full(len(pt), eta))
                self.assertLess(np.max(np.abs(np.diff(v)) / v[1:]), 0.01)
        eta = np.linspace(-3, 3, 3001)
        for p in (40., 300., 700.):
            for f in (self.par.jer, self.par.jes):
                v = f(np.full(len(eta), p), eta)
                self.assertLess(np.max(np.abs(np.diff(v)) / v[1:]), 0.02)

    def test_clamps(self):
        for f in (self.par.jer, self.par.jes):
            self.assertEqual(float(f(10., 0.)), float(f(J.PT_CLAMP[0], 0.)))
            self.assertEqual(float(f(5000., 0.)), float(f(J.PT_CLAMP[1], 0.)))
            self.assertEqual(float(f(100., 3.7)), float(f(100., J.ETA_CLAMP)))

    def test_jes_smooth_fit_is_consistent_with_slice_curves(self):
        self.assertTrue(self.par.quality["jes_smooth"]["ok"])
        self.assertLess(self.par.quality["jes_smooth"]["chi2"] / self.par.quality["jes_smooth"]["ndf"], 3.)


if __name__ == "__main__":
    unittest.main()


class ProducerTwinTest(unittest.TestCase):
    """The producer's JESJERParametrisation (C++) must reproduce the Python model exactly."""

    def test_cpp_matches_python(self):
        import re
        import tempfile
        from pathlib import Path
        from hist_analysis.python.notebook_setup import load_root
        ROOT = load_root(batch=True)
        source = (Path(__file__).resolve().parents[1] / "processForestSimple.C").read_text()
        match = re.search(r"class JESJERParametrisation \{.*?\n\};\n", source, re.S)
        self.assertIsNotNone(match)
        if not hasattr(ROOT, "JESJERParametrisation"):
            ROOT.gInterpreter.Declare('#include "TFile.h"\n#include "TF1.h"\n#include "TVectorD.h"\n#include "TNamed.h"\n'
                                      "#include <memory>\n#include <string>\n#include <vector>\n#include <algorithm>\n"
                                      "#include <stdexcept>\n#include <cmath>\n" + match.group(0))
        template, _, _ = synthetic_template()
        par = J.derive(template, "synthetic")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "jesJerEta_synthetic.root"
            J.write(path, par, {"test": "twin"})
            cpp = ROOT.JESJERParametrisation(str(path))
            rng = np.random.default_rng(7)
            pts = np.r_[rng.uniform(5., 1200., 400), [30.5, 800., 37.0, 1e4]]
            etas = np.r_[rng.uniform(-3.6, 3.6, 400), [0., 3.0, -3.0, 2.95]]
            for pt, eta in zip(pts, etas):
                self.assertAlmostEqual(cpp.jer(pt, eta, True), float(par.jer(pt, eta)), delta=1e-12)
                self.assertAlmostEqual(cpp.jes(pt, eta), float(par.jes(pt, eta)), delta=1e-12)
                self.assertAlmostEqual(cpp.jer(pt, eta, False), float(J.jer_base(np.clip(pt, *par.pt_clamp), par.jer_base)),
                                       delta=1e-12)
