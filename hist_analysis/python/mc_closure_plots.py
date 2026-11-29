"""Figures for 05_unfold2D_mc_closure.ipynb (Step 05), mplhep CMS style, PDF always and PNG optional."""

from __future__ import annotations

import numpy as np

from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _label, _plt, _save


def plot_scan(scans: dict, *, path, right_label, text, selected=None, save_png=True):
    """Loss (incl. response variance) and measurement-only loss versus iterations, one curve per direction."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    for n, (label, r) in enumerate(scans.items()):
        ax.plot(r.iterations, r.loss, "-o", ms=4, color=COLORS[n], label=f"{label}: total (incl. response)")
        if hasattr(r, "loss_meas_only"):
            ax.plot(r.iterations, r.loss_meas_only, "--", color=COLORS[n], label=f"{label}: measurement only")
    if selected:
        ax.axvline(selected, color="k", ls=":", lw=1)
    ax.set_yscale("log")
    ax.set_xlabel("D'Agostini iterations")
    ax.set_ylabel("scaled MSE (cell average, intervals equal weight)")
    _label(ax, text, right_label, fontsize=12)
    return _save(fig, path, save_png)


def plot_components(r, scale, weights, valid, *, path, right_label, text, save_png=True):
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    agg = lambda a: np.array([(x / scale ** 2)[valid] @ weights[valid] for x in a])
    for n, (lab, a) in enumerate((("bias$^2$", r.bias2), ("measurement variance", r.var_meas),
                                  ("response variance", r.var_resp))):
        ax.plot(r.iterations, agg(a), "-o", ms=4, color=COLORS[n], label=lab)
    ax.set_yscale("log")
    ax.set_xlabel("D'Agostini iterations")
    ax.set_ylabel("scaled contribution")
    _label(ax, text, right_label, fontsize=12)
    return _save(fig, path, save_png)


def plot_shape_closure(edges, eta_edges, panels, *, path, right_label, text, ylim=(0.8, 1.2), save_png=True):
    """Grid of unfolded/truth normalised-shape ratios per interval.

    ``panels``: list of (interval label, eta centres, ratio, ratio error) per interval.
    """
    plt, _ = _plt()
    n = len(panels)
    cols = 5
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 3.3 * rows), sharex=True, sharey=True)
    for ax, (lab, x, r, e) in zip(axes.ravel(), panels):
        ax.errorbar(x, r, e, fmt="o", ms=3, color="tab:blue", lw=1)
        ax.axhline(1, color="k", lw=0.8)
        ax.set_ylim(*ylim)
        ax.text(0.04, 0.92, lab, transform=ax.transAxes, fontsize=11, va="top")
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel(r"$\eta_{CM}^{dijet}$", fontsize=12)
    fig.suptitle(f"{text} — {right_label}", fontsize=14)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_pull_summary(pull_mean, pull_width, *, path, right_label, text, save_png=True):
    plt, _ = _plt()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 6))
    a1.hist(pull_mean, bins=np.linspace(-1, 1, 41), color="tab:blue")
    a1.axvline(-0.2, color="k", ls=":"); a1.axvline(0.2, color="k", ls=":")
    a1.set_xlabel("pull mean per cell")
    a2.hist(pull_width, bins=np.linspace(0.4, 1.6, 41), color="tab:orange")
    a2.axvline(0.8, color="k", ls=":"); a2.axvline(1.2, color="k", ls=":")
    a2.set_xlabel("pull width per cell")
    fig.suptitle(f"{text} — {right_label}", fontsize=14)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_interval_values(edges, series: dict, *, ylabel, path, right_label, text, hline=None, ylim=None,
                         save_png=True, logy=False):
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(11, 8))
    lo, hi = np.array(edges[:-1]), np.array(edges[1:])
    x = np.sqrt(lo * hi)
    for n, (lab, y) in enumerate(series.items()):
        ax.plot(x * (1 + 0.01 * (n - len(series) / 2)), y, MARKERS[n % 7], color=COLORS[n % 7], ms=6, label=lab)
    if hline is not None:
        ax.axhline(hline, color="k", ls=":", lw=1)
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_xlabel(r"$p_T^{ave}$ (GeV)")
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, fontsize=10)
    return _save(fig, path, save_png)


def plot_correlation(cov, *, path, right_label, text, save_png=True):
    plt, _ = _plt()
    d = np.sqrt(np.clip(np.diag(cov), 1e-300, None))
    corr = cov / np.outer(d, d)
    fig, ax = plt.subplots(figsize=(10, 9))
    im = ax.imshow(corr, origin="lower", cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
    fig.colorbar(im, ax=ax, label="correlation")
    ax.set_xlabel("free column")
    ax.set_ylabel("free column")
    _label(ax, text, right_label, legend=False)
    return _save(fig, path, save_png)
