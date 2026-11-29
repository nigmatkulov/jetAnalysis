"""Tests of the angular (Delta eta, Delta phi) part of the smeared-gen model (pass 2).

The C++/Python twin tests use v3 model files built in a temporary directory from the committed
pT part (aux_files/pPb_8160/smeared_gen/smearedGenModel_*.root) plus known angular parameters,
so they do not depend on regenerated aux files. Set SMEARED_GEN_MODEL_DIR to a directory with
real v3 files to run the twin tests on those instead.
"""

import ctypes
import math
import os
import re
import tempfile
import unittest
from pathlib import Path

import numpy as np

from hist_analysis.python import smeared_gen_angular as A
from hist_analysis.python import smeared_gen_model as M

REPO = Path(__file__).resolve().parents[1]
SEED = 20261129


def synthetic_angular(kind):
    """A smooth, known angular model on the production binning."""
    edges = A.ANGULAR_ETA_EDGES
    c = 0.5 * (edges[1:] + edges[:-1])
    sign = 1. if kind == "eta" else 0.1
    mean = np.column_stack([-0.004 * c * sign, 0.0004 * c * sign, -0.00002 * c * sign, -0.2 * c * sign / 3.])
    width = np.column_stack([np.full_like(c, 0.3), 0.08 + 0.01 * np.abs(c), np.full_like(c, 0.003)])
    pt_max = np.where(np.abs(c) > 2.5, 300., 800.)
    core = A.AngularCore(edges, mean, width, pt_max)
    n = len(A.ANGULAR_TAIL_REGIONS)
    tails = A.AngularTails(A.ANGULAR_TAIL_REGIONS, np.linspace(2.5, 6., n), np.linspace(6., 2.5, n),
                           np.column_stack([np.full(n, 1.2), np.full(n, 0.08), np.full(n, 0.)]),
                           np.column_stack([np.full(n, 1.9), np.full(n, -0.05), np.full(n, 0.002)]),
                           (math.log(30.5), math.log(700.)))
    return A.AngularModel(kind, core, tails)


def v3_files(directory):
    """v3 copies of the committed model files: committed pT part plus synthetic_angular()."""
    env = os.environ.get("SMEARED_GEN_MODEL_DIR")
    if env:
        return sorted(Path(env).glob("smearedGenModel_*.root"))
    out = []
    for source in sorted((REPO / "aux_files" / "pPb_8160" / "smeared_gen").glob("smearedGenModel_*.root")):
        efficiency, core, tails, _ = M.read_model(source)
        target = Path(directory) / source.name
        M.write_model(target, efficiency, core, tails, {"test": "synthetic angular part"}, [],
                      angular={k: dict(model=synthetic_angular(k), closure=[]) for k in ("eta", "phi")})
        out.append(target)
    return out


def declare_cpp(ROOT):
    source = (REPO / "processForestSimple.C").read_text()
    match = re.search(r"class SmearedGenModel \{.*?\n\};\n", source, re.S)
    assert match, "SmearedGenModel class not found"
    if not hasattr(ROOT, "SmearedGenModel"):
        ROOT.gInterpreter.Declare(
            '#include "TFile.h"\n#include "TH1.h"\n#include "TNamed.h"\n#include "TMath.h"\n#include <array>\n'
            "#include <memory>\n#include <string>\n#include <vector>\n#include <algorithm>\n#include <stdexcept>\n"
            "#include <cmath>\n" + match.group(0))


class AngularMathTest(unittest.TestCase):
    def test_truncation_bounds(self):
        lo, hi = A.truncation_bounds("eta", np.array([0., 2.8, -2.95, 3.3, 3.5]))
        np.testing.assert_allclose(lo, [-0.4, -0.4, -0.05, -0.4, -0.4])
        np.testing.assert_allclose(hi, [0.4, 0.2, 0.4, -0.3, -0.5])
        lo, hi = A.truncation_bounds("phi", np.array([2.9]))
        np.testing.assert_allclose((lo[0], hi[0]), (-0.4, 0.4))

    def test_eta_sub_points_only_near_the_jet_id_edge(self):
        self.assertEqual(len(A._eta_sub_points(2.4, 2.5)), 1)
        self.assertEqual(len(A._eta_sub_points(2.6, 2.7)), A.N_ETA_SUB)
        self.assertEqual(len(A._eta_sub_points(-3.0, -2.9)), A.N_ETA_SUB)

    def test_mixture_is_normalised_and_truncated(self):
        d_edges = np.linspace(-0.4, 0.4, 161)
        comp = dict(mu=np.array([-0.02, 0.01]), sigma=np.array([0.03, 0.01]), eta=np.array([2.95, 0.]),
                    weight=np.array([0.5, 0.5]))
        m = A.mixture(d_edges, "eta", comp, 1.5, 3., 2., 5.)
        self.assertAlmostEqual(m.sum(), 1., places=12)
        centres = 0.5 * (d_edges[1:] + d_edges[:-1])
        # The first component (eta 2.95) cannot reach Delta > 0.05; only the second (sigma 0.01) can.
        single = A.mixture(d_edges, "eta", {k: v[:1] for k, v in comp.items()} | {"weight": np.array([1.])}, 1.5, 3., 2., 5.)
        self.assertEqual(single[centres > 0.0525].sum(), 0.)

    def test_cell_core_recovers_a_truncated_gaussian(self):
        d_edges = np.linspace(-0.4, 0.4, 161)
        eta_lo, eta_hi, mu, sigma = 2.9, 3.0, -0.03, 0.04
        acceptance = A._truncation_fraction(d_edges, "eta", A._eta_sub_points(eta_lo, eta_hi))
        y = 1e6 * acceptance * M.bin_average(lambda x: np.exp(-0.5 * ((x - mu) / sigma) ** 2), d_edges)
        fit = A.fit_cell_core(d_edges, y, np.sqrt(np.maximum(y, 1.)), acceptance)
        self.assertAlmostEqual(fit.values[1], mu, delta=2e-4)
        self.assertAlmostEqual(fit.values[2], sigma, delta=2e-4)

    def test_smooth_core_recovers_known_parameters(self):
        truth = synthetic_angular("eta")
        truth.core.pt_max = np.full_like(truth.core.pt_max, 800.)   # every cell populated: no per-eta cap
        n_eta, cells = len(A.ANGULAR_ETA_EDGES) - 1, A.PT_CELLS
        pts = np.array([math.sqrt(lo * min(hi, 800.)) for lo, hi in cells])
        table = {"eta_edges": A.ANGULAR_ETA_EDGES, "kind": "eta", "mean_pt": np.tile(pts, (n_eta, 1))}
        centres = 0.5 * (A.ANGULAR_ETA_EDGES[1:] + A.ANGULAR_ETA_EDGES[:-1])
        table["mu"] = truth.core.mu(pts[None, :], centres[:, None])
        table["sigma"] = truth.core.sigma(pts[None, :], centres[:, None])
        table["mu_err"] = np.full_like(table["mu"], 1e-4)
        table["sigma_err"] = np.full_like(table["sigma"], 1e-4)
        core, quality = A.fit_core(table)
        for pt in (35., 90., 400.):
            for eta in (-2.85, -1.0, 0.05, 1.45, 2.35):
                self.assertAlmostEqual(float(core.mu(pt, eta)), float(truth.core.mu(pt, eta)), delta=2e-5)
                self.assertAlmostEqual(float(core.sigma(pt, eta)) / float(truth.core.sigma(pt, eta)), 1., delta=2e-3)

    def test_width_fit_keeps_the_noise_term_non_negative(self):
        # Cells whose sigma falls faster than 1/sqrt(pT) at low pT drive an unconstrained NSC fit to N < 0
        # (sigma^2 < 0 below some pT); the angular fit must keep sigma positive and close to the data.
        pt = np.array([38., 63., 90., 110., 135., 165.])
        sigma = np.array([0.020, 0.0185, 0.0165, 0.0150, 0.0138, 0.0125])
        fit = A.fit_width_nsc(pt, sigma, np.full(len(pt), 2e-4))
        self.assertGreaterEqual(fit.values[0], 0.)
        model = M.jer_nsc(np.r_[30.5, pt], *fit.values)
        self.assertGreater(model[0], 0.5 * sigma[0])
        np.testing.assert_allclose(model[1:], sigma, rtol=0.15)

    def test_python_sampler_matches_truncated_cdf(self):
        from scipy.stats import kstest
        model = synthetic_angular("eta")
        rng = np.random.default_rng(SEED)
        for pt, eta in ((40., 0.2), (150., 2.9), (60., -2.98)):
            draws = model.sample(rng.random(50000), pt, eta)
            lo, hi = A.truncation_bounds("eta", eta)
            self.assertGreaterEqual(draws.min(), lo)
            self.assertLessEqual(draws.max(), hi)
            mu, sigma, a_l, n_l, a_r, n_r = (float(v) for v in model.parameters(pt, eta))
            cdf = lambda r: M.cb_cdf(r, mu, sigma, a_l, n_l, a_r, n_r, r_min=float(lo), r_max=float(hi))
            self.assertGreater(kstest(draws, cdf).pvalue, 1e-3)
        self.assertTrue(np.isnan(model.sample(np.array([0.5]), 100., 3.5)).all())


class ProducerAngularTwinTest(unittest.TestCase):
    """SmearedGenModel::angular and sampleR (C++) must reproduce the Python angular model."""

    @classmethod
    def setUpClass(cls):
        from hist_analysis.python.notebook_setup import load_root
        cls.ROOT = load_root(batch=True)
        declare_cpp(cls.ROOT)
        cls.tmp = tempfile.TemporaryDirectory()
        cls.paths = v3_files(cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_parameters_and_sampler_match_python(self):
        self.assertEqual(len(self.paths), 5)
        rng = np.random.default_rng(SEED)
        for path in self.paths:
            cpp = self.ROOT.SmearedGenModel(str(path))
            models = M.read_angular(path)
            self.assertEqual(set(models), {"eta", "phi"})
            pts = np.r_[rng.uniform(5., 1200., 200), [20., 30.5, 300., 800., 1e4]]
            etas = np.r_[rng.uniform(-3.6, 3.6, 200), [0., -2.6, 2.95, -3.2, 3.39]]
            us = rng.uniform(0., 1., len(pts))
            for kind, code in (("eta", 0), ("phi", 1)):
                model = models[kind]
                for pt, eta, u in zip(pts, etas, us):
                    lo, hi = ctypes.c_double(0.), ctypes.c_double(0.)
                    q = cpp.angular(code, pt, eta, lo, hi)
                    expected = tuple(float(v) for v in model.parameters(pt, eta))
                    got = (q.mu, q.sigma, q.alphaL, q.nL, q.alphaR, q.nR)
                    np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-15,
                                               err_msg=f"{path.name} {kind} pt={pt} eta={eta}")
                    lo_py, hi_py = (float(v) for v in A.truncation_bounds(kind, eta))
                    self.assertAlmostEqual(lo.value, lo_py, delta=1e-12)
                    self.assertAlmostEqual(hi.value, hi_py, delta=1e-12)
                    if lo_py < hi_py:
                        d_py = float(model.sample(np.array([u]), pt, eta)[0])
                        self.assertAlmostEqual(self.ROOT.SmearedGenModel.sampleR(u, q, lo.value, hi.value), d_py,
                                               delta=1e-9)

    def test_cpp_angular_draws_follow_the_model_cdf(self):
        from scipy.stats import kstest
        cpp = self.ROOT.SmearedGenModel(str(self.paths[0]))
        rng = np.random.default_rng(SEED)
        for code, pt, eta in ((0, 35., 0.3), (0, 120., -1.5), (0, 60., 2.92), (1, 45., 2.2), (1, 600., -0.4)):
            lo, hi = ctypes.c_double(0.), ctypes.c_double(0.)
            q = cpp.angular(code, pt, eta, lo, hi)
            draws = np.array([self.ROOT.SmearedGenModel.sampleR(u, q, lo.value, hi.value) for u in rng.random(200000)])
            args = (q.mu, q.sigma, q.alphaL, q.nL, q.alphaR, q.nR)
            cdf = lambda r: M.cb_cdf(r, *args, r_min=lo.value, r_max=hi.value)
            self.assertGreater(kstest(draws, cdf).pvalue, 1e-3, f"kind={code} pt={pt} eta={eta}")

    def test_v2_file_is_rejected(self):
        source = sorted((REPO / "aux_files" / "pPb_8160" / "smeared_gen").glob("smearedGenModel_*.root"))[0]
        efficiency, core, tails, _ = M.read_model(source)
        target = Path(self.tmp.name) / "v2_like.root"
        M.write_model(target, efficiency, core, tails, {}, [])
        with self.assertRaises(Exception):
            self.ROOT.SmearedGenModel(str(target))


class HashRoundTest(unittest.TestCase):
    def test_smeared_gen_rounds_are_distinct(self):
        source = (REPO / "processForestSimple.C").read_text()
        rounds = {name: int(value) for name, value in
                  re.findall(r"constexpr int (kSmeared\w*Round\w*) = (\d+);", source)}
        self.assertEqual(rounds["kSmearedGenEtaRound"], 5000000)
        self.assertEqual(rounds["kSmearedGenPhiRound"], 6000000)
        values = sorted(rounds.values())
        self.assertEqual(len(values), len(set(values)), rounds)
        self.assertTrue(all(b - a >= 1000000 for a, b in zip(values, values[1:])), rounds)


if __name__ == "__main__":
    unittest.main()
