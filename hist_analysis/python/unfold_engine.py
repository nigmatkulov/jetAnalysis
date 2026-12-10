"""Choice of the D'Agostini engine for the stacked (extended / control-region) unfolding systems.

User request (2026-12-10): "We should use a choice of which approach to use. Likely, I'll have to demonstrate the
results of RooUnfoldBayes application at the first place."

The systems of ``closure_step2`` / ``closure_joint`` are y = K t + b with a kernel K (reco rows x free truth columns,
efficiency included: column sums = efficiency), a prior t and a FIXED background b (fakes, plus the expected yield of
columns that are not unfolded). ``mc_closure.unfold`` iterates

    t_j <- t_j / eff_j * sum_i K_ij y_i / (sum_l K_il t_l + b_i)                              (numpy engine)

RooUnfoldBayes (RooUnfoldBayes.cxx l. 170-310) has no fixed-background term. Two ways to give it b:

* ``"subtract"``: unfold y - b with the response N_ij = K_ij t_j (no fakes). The update is
  t_j <- t_j / eff_j * sum_i K_ij (y_i - b_i) / (sum_l K_il t_l): b leaves the numerator instead of entering the
  denominator. Identical to the numpy engine at b = 0; differs for b != 0 at any finite k.
* ``"handle_fakes"``: response measured = K t + b, so RooUnfold sees fakes = b and adds ONE extra truth column with
  shape b / sum(b) whose normalisation is iterated (RooUnfoldBayes.cxx l. 196-206). The background shape is kept, its
  normalisation is fitted.

The RooUnfold engine needs a ROOT session with libRooUnfold loaded (``notebook_setup.load_roounfold``).
RooUnfoldBayes recomputes its error propagation every iteration even when read with kNoError
(technical_closure.py ``m3_roounfold_trajectories`` docstring), so it is run once per requested k.
"""
from __future__ import annotations

import numpy as np

from hist_analysis.python import mc_closure as MC

ENGINES = ("numpy", "roounfold")
BACKGROUND_MODES = ("subtract", "handle_fakes")
SCALE = 1.0e12        # MC weights are ~1e-9 per event: scale into a range where RooUnfold's float thresholds are safe


def _th1(root, name, values, errors=None):
    h = root.TH1D(name, name, len(values), 0.0, float(len(values)))
    h.SetDirectory(0)
    for i, v in enumerate(values):
        h.SetBinContent(i + 1, float(v))
        if errors is not None:
            h.SetBinError(i + 1, float(errors[i]))
    return h


def roounfold_response(root, kernel, prior, background=None, name="ue"):
    """RooUnfoldResponse with N_ij = K_ij t_j, truth = t, measured = K t (+ b when ``background`` is given)."""
    k = np.asarray(kernel, float)
    t = np.asarray(prior, float)
    n_r, n_c = k.shape
    n = k * t[None, :]                                    # expected (reco i, truth j) counts
    meas = n.sum(axis=1) + (0.0 if background is None else np.asarray(background, float))
    hr = root.TH2D(f"{name}_resp", "", n_r, 0.0, float(n_r), n_c, 0.0, float(n_c))   # x = reco, y = truth
    hr.SetDirectory(0)
    for i, j in zip(*np.nonzero(n)):
        hr.SetBinContent(int(i) + 1, int(j) + 1, float(n[i, j]) * SCALE)
    hm, ht = _th1(root, f"{name}_meas", meas * SCALE), _th1(root, f"{name}_truth", t * SCALE)
    resp = root.RooUnfoldResponse(hm, ht, hr, f"{name}_r", "")
    return resp, (hm, ht, hr)                              # keep the histograms alive with the response


def unfold(kernel, y, background, prior, k_grid, *, engine="numpy", background_mode="subtract", root=None,
           name="ue", variance=None):
    """Unfolded free columns for every k in ``k_grid``: array (len(k_grid), n_columns).

    ``engine="numpy"``: ``mc_closure.unfold`` (background in the denominator). ``engine="roounfold"``:
    RooUnfoldBayes with ``background_mode`` (module docstring). Rows with y = 0 and zero prediction are harmless in
    both engines (RooUnfoldBayes sets 1/U_j = 0 there, l. 287).

    ``variance`` (RooUnfold only): per-row variance of y, set as the measured errors; the call then returns
    (estimates, covariances) with RooUnfoldBayes' propagated covariance (``Eunfold(kCovariance)``, measured errors
    only, response fixed) of the free columns at every k: array (len(k_grid), n_columns, n_columns).
    """
    k_grid = tuple(int(k) for k in k_grid)
    if engine == "numpy":
        est, _ = MC.unfold(kernel, y, background, prior, max(k_grid))
        return np.array([est[k - 1] for k in k_grid])
    if engine != "roounfold":
        raise ValueError(f"engine must be one of {ENGINES}")
    if background_mode not in BACKGROUND_MODES:
        raise ValueError(f"background_mode must be one of {BACKGROUND_MODES}")
    if root is None:
        import ROOT as root
    b = np.asarray(background, float)
    if background_mode == "subtract":
        resp, keep = roounfold_response(root, kernel, prior, None, name)
        ym = np.asarray(y, float) - b
        handle = False
    else:
        resp, keep = roounfold_response(root, kernel, prior, b if b.sum() > 0 else None, name)
        ym = np.asarray(y, float)
        handle = bool(b.sum() > 0)
    err = None if variance is None else np.sqrt(np.maximum(np.asarray(variance, float), 0)) * SCALE
    h_y = _th1(root, f"{name}_y", ym * SCALE, err)
    n_c = np.asarray(kernel).shape[1]
    out, covs = [], []
    for k in k_grid:
        alg = root.RooUnfoldBayes(resp, h_y, k, False, handle)
        alg.SetVerbose(-1)
        h = alg.Hunfold(root.RooUnfolding.kNoError)
        out.append(np.array([h.GetBinContent(j + 1) for j in range(n_c)]) / SCALE)
        if variance is not None:
            c = alg.Eunfold(root.RooUnfolding.kCovariance)     # (n_c [+1 fake column]) square, SCALE^2 units
            covs.append(np.array([[c(i, j) for j in range(n_c)] for i in range(n_c)]) / SCALE ** 2)
    del keep
    return (np.array(out), np.array(covs)) if variance is not None else np.array(out)
