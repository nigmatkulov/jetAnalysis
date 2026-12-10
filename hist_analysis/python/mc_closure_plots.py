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


def plot_eta_distributions(panels, eta_edges, *, path, right_label, text, cols=4, ratio_ylim=(0.8, 1.2),
                           save_png=True):
    """Per-interval eta_CM distributions with ratio panels (one figure per direction).

    ``panels``: list of dicts with keys ``label`` and per-eta-bin arrays (NaN for masked cells), all per unit eta:
    ``truth``, ``unfolded``, ``unfolded_err``, ``unfolded_ratio_err`` (sigma of unfolded - truth), ``reco``,
    ``reco_err``, ``refolded``. Top: truth (line), unfolded (points), studied reco (open squares) and refolded
    (dashed line); bottom: unfolded / truth and refolded / reco.
    """
    plt, hep = _plt()
    n = len(panels)
    rows = int(np.ceil(n / cols))
    fig = plt.figure(figsize=(5.2 * cols, 5.6 * rows))
    outer = fig.add_gridspec(rows, cols, hspace=0.28, wspace=0.28, top=0.94, bottom=0.05, left=0.07, right=0.98)
    xc = 0.5 * (eta_edges[1:] + eta_edges[:-1])
    for i, p in enumerate(panels):
        g = outer[i // cols, i % cols].subgridspec(2, 1, height_ratios=[3, 1.3], hspace=0.05)
        a1 = fig.add_subplot(g[0])
        a2 = fig.add_subplot(g[1], sharex=a1)
        a1.stairs(np.nan_to_num(p["truth"]), eta_edges, color="k", lw=1.4, label="truth (studied)")
        a1.errorbar(xc, p["unfolded"], p["unfolded_err"], fmt="o", ms=3, color=COLORS[0], lw=1, label="unfolded")
        a1.errorbar(xc, p["reco"], p["reco_err"], fmt="s", ms=3, mfc="none", color=COLORS[1], lw=1,
                    label="reco (studied)")
        a1.stairs(np.nan_to_num(p["refolded"]), eta_edges, color=COLORS[1], ls="--", lw=1.2, label="refolded")
        top = np.nanmax(np.concatenate([p["truth"], p["reco"], p["unfolded"]]))
        a1.set_ylim(0, 1.45 * top if np.isfinite(top) and top > 0 else 1)
        a1.tick_params(labelbottom=False, labelsize=10)
        a1.yaxis.get_offset_text().set_fontsize(9)
        a1.text(0.04, 0.94, p["label"], transform=a1.transAxes, fontsize=11, va="top")
        if i % cols == 0:
            a1.set_ylabel(r"$dN/d\eta_{CM}^{dijet}$", fontsize=12)
        with np.errstate(divide="ignore", invalid="ignore"):
            a2.errorbar(xc, p["unfolded"] / p["truth"], p["unfolded_ratio_err"] / p["truth"], fmt="o", ms=3,
                        color=COLORS[0], lw=1)
            a2.errorbar(xc, p["refolded"] / p["reco"], p["reco_err"] / p["reco"], fmt="s", ms=3, mfc="none",
                        color=COLORS[1], lw=1)
        a2.axhline(1, color="k", lw=0.8)
        a2.set_ylim(*ratio_ylim)
        a2.tick_params(labelsize=10)
        if i % cols == 0:
            a2.set_ylabel("unf/truth\nrefold/reco", fontsize=9)
        if i // cols == rows - 1 or i + cols >= n:
            a2.set_xlabel(r"$\eta_{CM}^{dijet}$", fontsize=12)
    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", ncol=4, fontsize=13, frameon=False, bbox_to_anchor=(0.98, 0.985))
    fig.text(0.07, 0.975, r"$\bf{CMS}$ $\it{Simulation}$", fontsize=18, va="center")
    fig.text(0.07, 0.957, f"{text} — {right_label}", fontsize=14, va="center")
    return _save(fig, path, save_png)


def plot_ptave_spectrum(edges, truth, unfolded, unfolded_err, diff_err, reco, reco_err, refolded, *, path,
                        right_label, text, save_png=True):
    """Eta-integrated pTave spectra over kept cells, per GeV: truth, unfolded, studied reco and refolded."""
    plt, _ = _plt()
    edges = np.asarray(edges, float)
    w = np.diff(edges)
    xc = np.sqrt(edges[:-1] * edges[1:])
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 10), sharex=True,
                                 gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.05))
    a1.stairs(truth / w, edges, color="k", lw=1.5, label="truth (studied)")
    a1.errorbar(xc, unfolded / w, unfolded_err / w, fmt="o", ms=4, color=COLORS[0], label="unfolded")
    a1.errorbar(xc, reco / w, reco_err / w, fmt="s", ms=4, mfc="none", color=COLORS[1], label="reco (studied)")
    a1.stairs(refolded / w, edges, color=COLORS[1], ls="--", lw=1.2, label="refolded")
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_ylabel(r"$dN/dp_T^{ave}$ (GeV$^{-1}$, MC weights)")
    _label(a1, text, right_label, fontsize=12, loc="lower left")
    with np.errstate(divide="ignore", invalid="ignore"):
        a2.errorbar(xc, unfolded / truth, diff_err / truth, fmt="o", ms=4, color=COLORS[0], label="unfolded / truth")
        a2.errorbar(xc, refolded / reco, reco_err / reco, fmt="s", ms=4, mfc="none", color=COLORS[1],
                    label="refolded / reco")
    a2.axhline(1, color="k", lw=0.8)
    a2.set_ylim(0.9, 1.1)
    a2.set_xlabel(r"$p_T^{ave}$ (GeV)")
    a2.set_ylabel("ratio")
    a2.legend(fontsize=11, ncol=2, loc="upper left")
    from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter
    a2.xaxis.set_major_locator(FixedLocator([50, 100, 200, 500, 1000]))
    a2.xaxis.set_major_formatter(ScalarFormatter())
    a2.xaxis.set_minor_locator(NullLocator())
    return _save(fig, path, save_png)
