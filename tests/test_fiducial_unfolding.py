"""Tests for hist_analysis/python/fiducial_unfolding.py (Step 6) on toy families; RooUnfold tests skip without it.

Expectations are computed independently: matched-response totals from the event list of
``test_response_binning.toy_events``, D'Agostini from a direct implementation of the update formula, and the
combination from analytic inverse-variance weights.
"""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from hist_analysis.python import fiducial_unfolding as F
from hist_analysis.python import mc_closure as MC
from hist_analysis.python import response_binning as RB

try:
    from tests.test_response_binning import build_family, toy_events
except ImportError:                                    # discover -s tests imports modules top level
    from test_response_binning import build_family, toy_events

EDGES = [50.0, 60.0, 80.0, 100.0, 150.0, 200.0]
PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _roounfold():
    """(ROOT, RooUnfold module) or None when ROOT / RooUnfold cannot be loaded here."""
    try:
        from hist_analysis.python.notebook_setup import load_root, load_roounfold
        ROOT = load_root(batch=True)
        load_roounfold(ROOT, project_root=PROJECT_ROOT)
        import RooUnfold
        return ROOT, RooUnfold
    except Exception:                                   # noqa: BLE001 - any loading failure means "skip"
        return None


def dagostini(k, y, prior, n):
    """Independent D'Agostini (no smoothing, no background): x <- x / eff * sum_i K_ij y_i / (K x)_i."""
    x = prior.astype(float).copy()
    eff = k.sum(0)
    for _ in range(n):
        x = x / eff * (k.T @ (y / (k @ x)))
    return x


class Fixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev = toy_events(n=12000, seed=5)
        cls.fam = build_family(cls.ev)
        lay = RB.extended_flatten(cls.fam, EDGES)
        cls.keep = MC.symmetric_mask(RB.shared_mask({"a": lay}, min_neff=5.0), lay.n_eta)
        cls.model = F.build_model(cls.fam, EDGES, cls.keep)


class ModelTest(Fixture):
    def test_matched_total_from_events(self):
        ev = self.ev
        win = RB.FIDUCIAL_ETA
        in_grid = lambda pt, eta: (pt >= EDGES[0]) & (pt < EDGES[-1]) & (eta > win[0]) & (eta < win[1])
        sel = (ev["gcat"] == 2) & in_grid(ev["gpt"], ev["geta"]) & ev["rpass"] & in_grid(ev["rpt"], ev["reta"])
        if self.keep.all():
            np.testing.assert_allclose(self.model.migration.sum(), ev["w"][sel].sum(), rtol=1e-12)
        else:                                            # masked cells remove some entries
            self.assertLessEqual(self.model.migration.sum(), ev["w"][sel].sum() * (1 + 1e-12))

    def test_purity_efficiency_ranges(self):
        p, e = self.model.purity, self.model.efficiency
        self.assertTrue(np.all((p > 0) & (p <= 1)))
        self.assertTrue(np.all((e > 0) & (e <= 1)))
        np.testing.assert_allclose(p * self.model.measured, self.model.migration.sum(1), rtol=1e-12)
        np.testing.assert_allclose(e * self.model.truth, self.model.migration.sum(0), rtol=1e-12)

    def test_reco_cells_reproduces_measured(self):
        got = F.reco_cells(self.fam, EDGES, self.model.kept, self.fam.measured.w)
        np.testing.assert_allclose(got, self.model.measured, rtol=1e-12)

    def test_intervals_partition_kept(self):
        iv = F.intervals(self.model, EDGES)
        self.assertEqual(list(iv), ["50-60", "60-80", "80-100", "100-150", "150-200"])
        np.testing.assert_array_equal(np.sort(np.concatenate(list(iv.values()))), np.arange(len(self.model.kept)))


class NumpyEngineTest(Fixture):
    def test_technical_closure_any_k(self):
        u = F.unfold_numpy(self.model, self.model.measured, (1, 4, 30, 100))
        np.testing.assert_allclose(u, np.broadcast_to(self.model.truth, u.shape), rtol=1e-10)

    def test_matches_independent_dagostini(self):
        rng = np.random.default_rng(2)
        y = self.model.measured * rng.uniform(0.8, 1.2, self.model.measured.size)
        m = self.model
        for k in (1, 3, 8):
            kern = m.migration / m.migration.sum(0)[None, :]           # P(reco i | truth j), columns sum to 1
            ref = dagostini(kern, y * m.purity, m.migration.sum(0), k) / m.efficiency
            np.testing.assert_allclose(F.unfold_numpy(m, y, (k,))[0], ref, rtol=1e-10)

    def test_batch_equals_single(self):
        ys = np.array([self.model.measured * s for s in (0.9, 1.0, 1.3)])
        batch = F.unfold_numpy(self.model, ys, (2, 5))
        self.assertEqual(batch.shape, (3, 2, len(self.model.kept)))
        for y, b in zip(ys, batch):
            np.testing.assert_allclose(b, F.unfold_numpy(self.model, y, (2, 5)), rtol=1e-12)


class ToyAndCombinationTest(unittest.TestCase):
    def test_toy_moments(self):
        y, var = np.array([10.0, 40.0, 0.0]), np.array([2.5, 4.0, 0.0])      # counts 40, 400, 0
        c = F.toy_scale(y, var)
        from hist_analysis.python import closure_step3 as S3
        rng = np.random.default_rng(4)
        t = np.array([S3.toy(y, c, rng) for _ in range(40000)])
        np.testing.assert_allclose(t.mean(0)[:2], y[:2], rtol=0.01)
        np.testing.assert_allclose(t.var(0)[:2], var[:2], rtol=0.03)
        self.assertTrue(np.all(t[:, 2] == 0))

    def test_inverse_variance_weights(self):
        w = F.combination_weights({"a": np.array([1.0, 4.0]), "b": np.array([3.0, 4.0])})
        np.testing.assert_allclose(w["a"], [0.75, 0.5])
        np.testing.assert_allclose(w["a"] + w["b"], 1.0)
        rng = np.random.default_rng(8)
        va, vb = 1.0, 3.0
        from hist_analysis.python import closure_step3 as S3
        sp = {"a": S3.Spread(*(rng.normal(0, np.sqrt(va), (200000, 1, 1)) for _ in range(3))),
              "b": S3.Spread(*(rng.normal(0, np.sqrt(vb), (200000, 1, 1)) for _ in range(3)))}
        ww = F.combination_weights({"a": np.full((1, 1), va), "b": np.full((1, 1), vb)})
        comb = F.combine_spread(sp, ww)
        np.testing.assert_allclose(comb.total.var(), 1 / (1 / va + 1 / vb), rtol=0.02)


class SpreadTest(Fixture):
    def test_shapes_and_nominal_center(self):
        y = self.model.measured
        sp = F.paired_spread(self.fam, self.model, EDGES, self.keep, y, y * 1e-2, 6, 1, 2, k_grid=(1, 4))
        n = len(self.model.kept)
        for kind in ("total", "response", "data"):
            self.assertEqual(getattr(sp, kind).shape, (6, 2, n))
            self.assertTrue(np.all(np.isfinite(getattr(sp, kind))))


@unittest.skipIf(_roounfold() is None, "ROOT or RooUnfold not available")
class RooUnfoldEngineTest(Fixture):
    def test_closure_and_agreement_with_numpy(self):
        ROOT, RooUnfold = _roounfold()
        eng = F.RooUnfoldEngine(self.model, RooUnfold, name="testFid")
        self.assertLess(eng.max_correction_difference, 1e-12)
        ks = (1, 3, 10)
        u = eng.unfold(self.model.measured, ks)
        np.testing.assert_allclose(u, np.broadcast_to(self.model.truth, u.shape), rtol=1e-9)
        y = self.model.measured * np.random.default_rng(3).uniform(0.8, 1.2, self.model.measured.size)
        np.testing.assert_allclose(eng.unfold(y, ks), F.unfold_numpy(self.model, y, ks), rtol=1e-9)

    def test_covariance_shape(self):
        ROOT, RooUnfold = _roounfold()
        eng = F.RooUnfoldEngine(self.model, RooUnfold, name="testFidCov")
        u, cov = eng.unfold(self.model.measured, (2,), variance=self.model.measured_sumw2, covariance_at=2)
        self.assertEqual(cov.shape, (len(self.model.kept),) * 2)
        self.assertTrue(np.all(np.diag(cov) > 0))

    def test_write_results_roundtrip(self):
        ROOT, _ = _roounfold()
        m, n = self.model, len(self.model.kept)
        iv = F.intervals(m, EDGES)
        u = F.unfold_numpy(m, m.measured, (1, 4))
        sp = F.paired_spread(self.fam, m, EDGES, self.keep, m.measured, m.measured * 1e-2, 40, 1, 2, k_grid=(1, 4))
        eta_edges = RB.FIDUCIAL_ETA[0] + 0.1 * np.arange(m.n_eta + 1)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.root"
            F.write_results(path, unfolded={("a", "fiducial", "identity"): u}, truth={("a", "fiducial", "identity"): m.truth},
                            measured={("a", "fiducial", "identity"): m.measured},
                            corrections={("a", "fiducial"): (m.purity, m.efficiency)}, spreads={("a", "fiducial"): sp},
                            k_grid=(1, 4), spread_k_grid=(1, 4), k_chosen={("a", "fiducial"): 4}, interval_cells=iv,
                            kept=m.kept, n_eta=m.n_eta, pt_edges=EDGES, eta_edges=eta_edges, meta=dict(test=True))
            f = ROOT.TFile.Open(str(path))
            j = int(m.kept[0])
            h = f.Get("a/fiducial/unfolded/identity/k4")
            self.assertAlmostEqual(h.GetBinContent(j // m.n_eta + 1, j % m.n_eta + 1) / m.truth[0], 1.0, places=9)
            self.assertTrue(f.Get("a/fiducial/purity"))
            self.assertTrue(f.Get("a/fiducial/variance_total/k4"))
            self.assertTrue(f.Get("a/fiducial/shape_cov_k_chosen/50_60"))
            meta = json.loads(f.Get("meta").GetTitle())
            self.assertEqual(meta["k_chosen"], {"a/fiducial": 4})
            f.Close()


if __name__ == "__main__":
    unittest.main()


class IntervalWeightTest(unittest.TestCase):
    def test_one_weight_per_interval_ignores_empty_cells(self):
        # an empty cell (variance 0) must not take all the weight; weights equal inside an interval
        from hist_analysis.python import fiducial_unfolding as F
        v = {"a": np.array([1.0, 0.0, 1.0, 4.0]), "b": np.array([1.0, 1.0, 1.0, 4.0])}
        w = F.combination_weights(v, intervals={"i0": np.array([0, 1, 2]), "i1": np.array([3])})
        np.testing.assert_allclose(w["a"][:3], 3 / 5)          # 1/2 vs 1/3 normalised
        np.testing.assert_allclose(w["a"][3], 0.5)
        np.testing.assert_allclose(w["a"] + w["b"], 1.0)
