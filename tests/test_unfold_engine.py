"""unfold_engine: RooUnfoldBayes and the numpy D'Agostini agree exactly without background (needs RooUnfold;
skipped when it cannot be loaded)."""
import unittest
from pathlib import Path

import numpy as np

from hist_analysis.python import unfold_engine as UE

ROOT_DIR = Path(__file__).resolve().parents[1]


def _root():
    try:
        from hist_analysis.python.notebook_setup import load_root, load_roounfold
        root = load_root(batch=True)
        load_roounfold(root, project_root=ROOT_DIR)
        return root
    except Exception:            # ROOT or RooUnfold unavailable
        return None


class EngineTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = _root()
        rng = np.random.default_rng(1)
        k = rng.uniform(0, 1, (30, 12)) * (rng.uniform(size=(30, 12)) < 0.4)
        cls.k = k / k.sum(0) * rng.uniform(0.6, 0.95, 12)
        cls.t = rng.uniform(100, 1000, 12)
        cls.y = rng.poisson(cls.k @ (cls.t * rng.uniform(0.8, 1.2, 12))).astype(float)

    def test_numpy_grid(self):
        a = UE.unfold(self.k, self.y, np.zeros(30), self.t, (1, 3))
        self.assertEqual(a.shape, (2, 12))

    def test_roounfold_equals_numpy_without_background(self):
        if self.root is None:
            self.skipTest("ROOT/RooUnfold not available")
        a = UE.unfold(self.k, self.y, np.zeros(30), self.t, (1, 4, 10))
        for mode in UE.BACKGROUND_MODES:
            r = UE.unfold(self.k, self.y, np.zeros(30), self.t, (1, 4, 10), engine="roounfold",
                          background_mode=mode, root=self.root)
            np.testing.assert_allclose(r, a, rtol=1e-12)

    def test_technical_closure_with_background(self):
        # y = K t + b exactly: t is a fixed point of every engine and mode
        if self.root is None:
            self.skipTest("ROOT/RooUnfold not available")
        b = 0.1 * (self.k @ self.t)
        y = self.k @ self.t + b
        for mode in UE.BACKGROUND_MODES:
            r = UE.unfold(self.k, y, b, self.t, (1, 5), engine="roounfold", background_mode=mode, root=self.root)
            np.testing.assert_allclose(r, np.tile(self.t, (2, 1)), rtol=1e-9)


if __name__ == "__main__":
    unittest.main()
