"""Figures for 05_unfold2D_closure_step3.ipynb (Step 3 of the unfolding-closure revisit: choice of k).

- ``plot_fom_vs_k``: chi2/ndf of the normalised eta shape vs k, one panel per (interval, scenario), one line per
  model; dashed line = 1 (the acceptance threshold of plan G2);
- ``plot_sigma_vs_k``: relative shape spread vs k per model (total, response-only, data-only);
- ``plot_shapes``: normalised eta shapes (unfolded / true) at a chosen k per model, for a few intervals.
"""

from __future__ import annotations

import numpy as np

from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _plt, _save


def _header(fig, text, right_label, kind=r"$\it{Simulation}$"):
    # ``kind``: second header word; figures that use collision data (e.g. the data/MC ratio) pass their own
    fig.text(0.06, 0.995, r"$\bf{CMS}$ " + kind + f"   {text} — {right_label}", fontsize=11, va="top", wrap=True)


def _grid(plt, n, cols=4):
    """Panels wrapped into rows of at most ``cols``; unused panels hidden."""
    c = min(cols, n)
    r = int(np.ceil(n / c))
    fig, axes = plt.subplots(r, c, figsize=(4.6 * c, 4.6 * r), squeeze=False, sharey=True)
    for a in axes.flat[n:]:
        a.set_visible(False)
    return fig, axes


def plot_fom_vs_k(df, *, intervals, scenarios, path, right_label, text, metric="chi2_ndf", save_png=False,
                  ylim=(1e-2, 1e3)):
    """``df`` rows: model, scenario, interval, k and the metric column."""
    plt, _ = _plt()
    fig, axes = plt.subplots(len(intervals), len(scenarios), figsize=(4.4 * len(scenarios), 4.4 * len(intervals)),
                             squeeze=False, sharex=True, sharey=True)
    models = list(dict.fromkeys(df.model))
    for i, iv in enumerate(intervals):
        for j, sc in enumerate(scenarios):
            ax = axes[i][j]
            for n, m in enumerate(models):
                d = df[(df.model == m) & (df.scenario == sc) & (df.interval == iv)].sort_values("k")
                ax.plot(d.k, d[metric], MARKERS[n % 7] + "-", color=COLORS[n % 7], ms=3, lw=0.8, label=m)
            ax.axhline(1.0, color="k", ls="--", lw=0.7)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_ylim(*ylim)
            ax.text(0.04, 0.94, f"{iv} GeV, {sc}", transform=ax.transAxes, fontsize=9, va="top")
            if j == 0:
                ax.set_ylabel(metric.replace("_", " "), fontsize=10)
            if i == len(intervals) - 1:
                ax.set_xlabel("iterations k", fontsize=10)
    axes[0][0].legend(fontsize=8, frameon=False, loc="lower left")
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)


def plot_sigma_vs_k(df, *, intervals, path, right_label, text, save_png=False):
    """``df`` rows: model, interval, k, sigma_total, sigma_response, sigma_data (relative shape spreads)."""
    plt, _ = _plt()
    fig, axes = _grid(plt, len(intervals))
    models = list(dict.fromkeys(df.model))
    for j, iv in enumerate(intervals):
        ax = axes.flat[j]
        for n, m in enumerate(models):
            d = df[(df.model == m) & (df.interval == iv)].sort_values("k")
            ax.plot(d.k, 100 * d.sigma_total, "-", color=COLORS[n % 7], lw=1.2, label=f"{m} total")
            ax.plot(d.k, 100 * d.sigma_response, "--", color=COLORS[n % 7], lw=0.8)
            ax.plot(d.k, 100 * d.sigma_data, ":", color=COLORS[n % 7], lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("iterations k", fontsize=10)
        ax.text(0.04, 0.94, f"{iv} GeV (solid total, dashed MC response, dotted data)", transform=ax.transAxes,
                fontsize=8, va="top")
    axes[0][0].set_ylabel("relative shape spread (%)", fontsize=10)
    axes[0][0].legend(fontsize=8, frameon=False, loc="lower right")
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)


def plot_shapes(curves, *, intervals, path, right_label, text, save_png=False, ylim=(0.9, 1.1)):
    """``curves[(model, interval)] = (eta centres, unfolded/true shape ratio, total sigma of the ratio)``."""
    plt, _ = _plt()
    fig, axes = _grid(plt, len(intervals))
    models = list(dict.fromkeys(m for m, _ in curves))
    for j, iv in enumerate(intervals):
        ax = axes.flat[j]
        for n, m in enumerate(models):
            if (m, iv) not in curves:
                continue
            x, r, s = curves[m, iv]
            ax.errorbar(x + 0.012 * (n - 1.5), r, yerr=s, fmt=MARKERS[n % 7], color=COLORS[n % 7], ms=3, lw=0.7,
                        label=m)
        ax.axhline(1.0, color="k", lw=0.6)
        ax.set_ylim(*ylim)
        ax.set_xlabel(r"$\eta_{\rm CM}^{\rm dijet}$", fontsize=10)
        ax.text(0.04, 0.94, f"{iv} GeV", transform=ax.transAxes, fontsize=9, va="top")
    axes[0][0].set_ylabel("normalised shape: unfolded / true", fontsize=10)
    axes[0][0].legend(fontsize=8, frameon=False, loc="lower left")
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)


def plot_kernel(kernel, *, row_bounds, col_bounds, path, right_label, text, save_png=False):
    """Extended response kernel (probabilities, reco rows x free truth columns) on a log colour scale.

    ``row_bounds`` / ``col_bounds``: list of (index, label) where a new pT_ave block starts, drawn as grid lines.
    """
    plt, _ = _plt()
    from matplotlib.colors import LogNorm
    fig, ax = plt.subplots(figsize=(9, 8))
    k = np.where(kernel > 0, kernel, np.nan)
    im = ax.imshow(k, origin="lower", aspect="auto", norm=LogNorm(vmin=1e-5, vmax=1), cmap="viridis",
                   interpolation="nearest")
    for i, _ in row_bounds[1:]:
        ax.axhline(i - 0.5, color="w", lw=0.3)
    for i, _ in col_bounds[1:]:
        ax.axvline(i - 0.5, color="w", lw=0.3)
    ax.set_yticks([i for i, _ in row_bounds])
    ax.set_yticklabels([l for _, l in row_bounds], fontsize=6)
    ax.set_xticks([i for i, _ in col_bounds])
    ax.set_xticklabels([l for _, l in col_bounds], fontsize=6, rotation=90)
    ax.set_ylabel(r"reco cell (p$_T^{ave}$ block, $\eta$ inside)", fontsize=10)
    ax.set_xlabel(r"free truth column (p$_T^{ave}$ block, $\eta$ inside; free low columns last)", fontsize=10)
    cb = fig.colorbar(im, ax=ax)
    cb.set_label("P(reco cell | truth column)", fontsize=11)
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)


def plot_column_reco(frac, *, reco_labels, path, right_label, text, save_png=False):
    """Where the pairs of selected truth columns are reconstructed: ``frac[label] = fraction per reco block``
    (reco pT_ave block summed over eta; the remainder to 1 is not reconstructed in any kept row)."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(9, 9))
    x = np.arange(len(reco_labels))
    for n, (lab, f) in enumerate(frac.items()):
        ax.step(x, f, where="mid", color=COLORS[n % 7], lw=1.2, label=f"{lab} (sum {np.sum(f):.3f})")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 1.5)
    ax.set_xticks(x)
    ax.set_xticklabels(reco_labels, rotation=90, fontsize=7)
    ax.set_ylabel("fraction of truth column", fontsize=10)
    ax.legend(fontsize=8, frameon=False, loc="center right")
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return _save(fig, path, save_png)


def plot_regularization(df, *, path, right_label, text, chosen=None, save_png=False):
    """Global MSE, bias^2 and variance vs k per model (``df`` rows: model, k, mse, bias2, variance); markers at
    the chosen k (``chosen[model] = k``)."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(9, 9))
    for n, m in enumerate(dict.fromkeys(df.model)):
        d = df[df.model == m].sort_values("k")
        ax.plot(d.k, d.mse, "-", color=COLORS[n % 7], lw=1.4, label=f"{m} MSE")
        ax.plot(d.k, d.bias2, "--", color=COLORS[n % 7], lw=0.8)
        ax.plot(d.k, d.variance, ":", color=COLORS[n % 7], lw=0.8)
        if chosen and m in chosen:
            r = d[d.k == chosen[m]]
            ax.plot(r.k, r.mse, MARKERS[n % 7], color=COLORS[n % 7], ms=8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("iterations k", fontsize=11)
    ax.set_ylabel(r"global MSE (solid), bias$^2$ (dashed), variance (dotted)", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return _save(fig, path, save_png)


def plot_block_response(prob, *, truth_blocks, reco_blocks, n_eta, path, right_label, text, save_png=False,
                        vmin=1e-5):
    """P(reco cell | truth cell) in (pT_ave block x eta) cells: block labels centred on each block, white lines at
    block boundaries; eta increases from -1.9 to 1.9 inside every block."""
    plt, _ = _plt()
    from matplotlib.colors import LogNorm
    nt, nr = len(truth_blocks), len(reco_blocks)
    w = 9.5 * max(1.0, nt / nr) ** 0.5
    fig, ax = plt.subplots(figsize=(w, 8.5))
    z = np.where(prob > 0, prob, np.nan)
    im = ax.imshow(z, origin="lower", aspect="auto", norm=LogNorm(vmin=vmin, vmax=1), cmap="viridis",
                   interpolation="nearest")
    for i in range(1, nr):
        ax.axhline(i * n_eta - 0.5, color="w", lw=0.4)
    for j in range(1, nt):
        ax.axvline(j * n_eta - 0.5, color="w", lw=0.4)
    lab = lambda b: f"{b[0]:g}-{b[1]:g}"
    ax.set_yticks([(i + 0.5) * n_eta - 0.5 for i in range(nr)])
    ax.set_yticklabels([lab(b) for b in reco_blocks], fontsize=7)
    ax.set_xticks([(j + 0.5) * n_eta - 0.5 for j in range(nt)])
    ax.set_xticklabels([lab(b) for b in truth_blocks], fontsize=7, rotation=90)
    ax.tick_params(which="minor", length=0)
    ax.tick_params(length=0)
    ax.set_xlabel(r"Truth $p_T^{ave}$ (GeV); $\eta_{CM}^{dijet}$ from -1.9 to 1.9 inside each block", fontsize=11)
    ax.set_ylabel(r"Measured $p_T^{ave}$ (GeV); $\eta_{CM}^{dijet}$ inside each block", fontsize=11)
    cb = fig.colorbar(im, ax=ax)
    cb.set_label("P(measured cell | truth cell)", fontsize=11)
    fig.text(0.06, 0.995, r"$\bf{CMS}$ $\it{Simulation}$" + f"   {text}", fontsize=12, va="top")
    fig.text(0.98, 0.995, right_label, fontsize=12, va="top", ha="right")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)


def plot_ratio_combination(table, orientations, *, path, right_label, text, save_png=False, labels=None):
    """Data/MC reco ratio per pT_ave bin: each orientation, the statistically weighted combination (inverse variance,
    nominal) and the plain average (no statistical weights, reference). ``table``: rows of
    ``closure_step3.binned_pt_ratio_function`` (lo, hi, ratio, sigma, [(r_d, sigma_d)])."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(9, 9))
    x = np.arange(len(table))
    ticks = [f"{lo:g}-{hi:g}" for lo, hi, *_ in table]
    for n, d in enumerate(orientations):
        r = np.array([t[4][n][0] for t in table]); e = np.array([t[4][n][1] for t in table])
        ax.errorbar(x + 0.12 * (n - 1.5), r, e, fmt=MARKERS[n % len(MARKERS)], color=COLORS[n + 2], ms=4, lw=0.8,
                    label=(labels or {}).get(d, d))
    rw = np.array([t[2] for t in table]); ew = np.array([t[3] for t in table])
    per = [np.array([p[0] for p in t[4]]) for t in table]
    sig = [np.array([p[1] for p in t[4]]) for t in table]
    ru = np.array([p.mean() for p in per]); eu = np.array([np.sqrt((s ** 2).sum()) / len(s) for s in sig])
    ax.errorbar(x + 0.18, rw, ew, fmt="s", color=COLORS[0], ms=5, lw=1.2, label="combined, statistical weights")
    ax.errorbar(x + 0.30, ru, eu, fmt="D", mfc="none", color=COLORS[1], ms=5, lw=1.0,
                label="combined, plain average")
    ax.axhline(1, color="0.5", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(ticks, rotation=60, fontsize=8)
    ax.set_xlabel(r"reco $p_T^{ave}$ bin (GeV)", fontsize=12)
    ax.set_ylabel("data / MC (normalised per trigger stream)", fontsize=12)
    ax.legend(fontsize=9, frameon=False)
    _header(fig, text, right_label, kind=r"$\it{Data / Simulation}$")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)


def plot_sigma_vs_interval(df, *, path, right_label, text, column="sigma_total", save_png=False, logy=True):
    """Relative shape spread vs pT_ave interval, one line per curve (``df`` rows: curve, interval, <column>; intervals
    in reported order)."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(9, 9))
    intervals = list(dict.fromkeys(df.interval))
    x = np.arange(len(intervals))
    for n, c in enumerate(dict.fromkeys(df.curve)):
        d = df[df.curve == c].set_index("interval").reindex(intervals)
        ax.plot(x, 100 * d[column].to_numpy(), marker=MARKERS[n % len(MARKERS)], color=COLORS[n % 7], lw=1.2,
                ms=4, label=c)
    ax.set_xticks(x)
    ax.set_xticklabels(intervals, rotation=60, fontsize=8)
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel(r"$p_T^{ave}$ interval (GeV)", fontsize=12)
    # sigma_* = sqrt(sum over the interval's eta cells of var(shape)) / |true shape| (quadrature sum, not per bin)
    ax.set_ylabel(f"relative shape spread, {column.replace('sigma_', '')} (%)\n(interval, quadrature sum)", fontsize=11)
    ax.legend(fontsize=9, frameon=False)
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)


def plot_chi2_vs_interval(df, *, scenarios, path, right_label, text, metric="chi2_ndf", save_png=False,
                          ylim=(1e-5, 1e2)):
    """Comparison at fixed k: ``metric`` vs pT_ave interval, one square panel per scenario, one line per curve
    (``df`` rows: curve, scenario, interval, metric; intervals in reported order). Used for B_G4 vs B_CR and for the
    k of the two variance conventions (user request 2026-12-10)."""
    plt, _ = _plt()
    fig, axes = _grid(plt, len(scenarios), cols=3)
    intervals = list(dict.fromkeys(df.interval))
    x = np.arange(len(intervals))
    for j, sc in enumerate(scenarios):
        ax = axes.flat[j]
        for n, c in enumerate(dict.fromkeys(df.curve)):
            d = df[(df.curve == c) & (df.scenario == sc)].set_index("interval").reindex(intervals)
            ax.plot(x, d[metric].to_numpy(), MARKERS[n % 7] + "-", color=COLORS[n % 7], ms=3, lw=0.9, label=c)
        ax.axhline(1.0, color="k", ls="--", lw=0.7)
        ax.set_yscale("log")
        ax.set_ylim(*ylim)
        ax.set_xticks(x[::2])
        ax.set_xticklabels(intervals[::2], rotation=60, fontsize=7)
        ax.text(0.04, 0.94, sc, transform=ax.transAxes, fontsize=9, va="top")
    axes[0][0].set_ylabel(metric.replace("_", " "), fontsize=10)
    axes[0][0].legend(fontsize=7, frameon=True, framealpha=0.85, loc="upper right")   # validation 3 L4
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)
