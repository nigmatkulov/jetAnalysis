"""Figures for 05_unfold2D_response_binning.ipynb (Step 04), mplhep CMS style, PDF always and PNG optional."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from hist_analysis.python import response_binning as RB

COLORS = ("tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown", "tab:gray")
MARKERS = ("o", "s", "^", "v", "D", "P", "X")


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use("CMS")
    return plt, hep


def _save(fig, path, save_png=True):
    import matplotlib.pyplot as plt
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path.with_suffix(".pdf"))
    if save_png:
        fig.savefig(path.with_suffix(".png"), dpi=80)
    plt.close(fig)
    return path.with_suffix(".pdf")


def _label(ax, text, right_label, legend=True, fontsize=14, loc="upper right"):
    import mplhep as hep
    ax.text(0.04, 0.95, text, transform=ax.transAxes, fontsize=16, va="top", ha="left")
    if legend:
        ax.legend(fontsize=fontsize, loc=loc)
    hep.cms.label("", data=False, ax=ax, rlabel=right_label, fontsize=17)


def plot_merging_rationale(native: dict, result: RB.MergeResult, thresholds: RB.Thresholds, *, path, right_label,
                           text, save_png=True, xlim=(50, 1000)):
    """Native 10 GeV purity/stability (open) and final-interval values (filled steps) with the chosen edges."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(11, 8))
    for n, (label, tab) in enumerate(native.items()):
        e = tab.pt_edges
        lows = e[(e >= xlim[0]) & (e < xlim[1])]
        nat = [RB.interval_metrics(tab, (lo, lo + 10)) for lo in lows]
        c = lows + 5
        ax.plot(c, [m.purity for m in nat], MARKERS[0], mfc="none", color=COLORS[2 * n], ms=5,
                label=f"{label}: purity, 10 GeV bins")
        ax.plot(c, [m.stability for m in nat], MARKERS[1], mfc="none", color=COLORS[2 * n + 1], ms=5,
                label=f"{label}: stability, 10 GeV bins")
        fin = result.metrics[label]
        edges = np.array(result.edges)
        ax.stairs([m.purity for m in fin], edges, color=COLORS[2 * n], lw=2, label=f"{label}: purity, merged")
        ax.stairs([m.stability for m in fin], edges, color=COLORS[2 * n + 1], lw=2, ls="--",
                  label=f"{label}: stability, merged")
    ax.axhline(thresholds.purity, color="k", lw=1, ls=":")
    for x in result.edges:
        ax.axvline(x, color="0.8", lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_ylim(0, 1.25)
    ax.set_xlabel(r"$p_T^{ave}$ (GeV)")
    ax.set_ylabel("purity, stability")
    _label(ax, text, right_label, fontsize=11)
    return _save(fig, path, save_png)


def plot_interval_metrics(series: dict, attr: str, *, ylabel, path, right_label, text, ylim=None, save_png=True,
                          logy=False):
    """One metric per final interval, one curve per (direction, response)."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    for n, (label, metrics) in enumerate(series.items()):
        lo = np.array([m.interval[0] for m in metrics])
        hi = np.array([m.interval[1] for m in metrics])
        y = np.array([getattr(m, attr) for m in metrics])
        ax.errorbar(np.sqrt(lo * hi), y, xerr=[np.sqrt(lo * hi) - lo, hi - np.sqrt(lo * hi)], fmt=MARKERS[n % 7],
                    color=COLORS[n % 7], ms=6, lw=1, label=label)
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_xlabel(r"$p_T^{ave}$ (GeV)")
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, fontsize=12)
    return _save(fig, path, save_png)


def plot_matrix(matrix, *, xlabel, ylabel, path, right_label, text, lognorm=True, vmin=1e-4, vmax=1.0,
                ticks=None, ticklabels=None, save_png=True, cbar_label="probability"):
    import matplotlib.colors as mcolors
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 9))
    m = np.ma.masked_less_equal(matrix, 0) if lognorm else matrix
    norm = mcolors.LogNorm(vmin=vmin, vmax=vmax) if lognorm else mcolors.Normalize(vmin=vmin, vmax=vmax)
    im = ax.imshow(m, origin="lower", aspect="auto", norm=norm, cmap="viridis", interpolation="nearest")
    fig.colorbar(im, ax=ax, label=cbar_label)
    if ticks is not None:
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        if ticklabels is not None:
            ax.set_xticklabels(ticklabels, rotation=90, fontsize=9)
            ax.set_yticklabels(ticklabels, fontsize=9)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, legend=False)
    return _save(fig, path, save_png)


def plot_cell_map(values, pt_edges, eta_edges, *, label, path, right_label, text, vmin=0.0, vmax=1.0, save_png=True):
    """Per-cell quantity on (pT interval index, eta_CM) with interval labels."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(11, 9))
    n_pt = len(pt_edges) - 1
    grid = np.asarray(values).reshape(n_pt, len(eta_edges) - 1)
    im = ax.pcolormesh(eta_edges, np.arange(n_pt + 1), grid, vmin=vmin, vmax=vmax, cmap="viridis")
    fig.colorbar(im, ax=ax, label=label)
    ax.set_yticks(np.arange(n_pt) + 0.5)
    ax.set_yticklabels([f"{a:g}-{b:g}" for a, b in zip(pt_edges[:-1], pt_edges[1:])], fontsize=9)
    ax.set_xlabel(r"$\eta_{CM}^{dijet}$")
    ax.set_ylabel(r"$p_T^{ave}$ interval (GeV)")
    _label(ax, text, right_label, legend=False)
    return _save(fig, path, save_png)


def plot_singular_values(spectra: dict, *, path, right_label, text, save_png=True):
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    for n, (label, (cond, s)) in enumerate(spectra.items()):
        ax.plot(np.arange(1, len(s) + 1), s, color=COLORS[n % 7], lw=1.5, label=f"{label}: cond = {cond:.3g}")
    ax.set_yscale("log")
    ax.set_xlabel("singular-value index")
    ax.set_ylabel("singular value of the response kernel")
    _label(ax, text, right_label, fontsize=12)
    return _save(fig, path, save_png)


def plot_kappa(rows, keys, *, path, right_label, text, save_png=True, ylim=(0, 8)):
    """Split-half kappa^2 per final interval for several statistics (error: sqrt(2/n_eff))."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(11, 8))
    lo = np.array([r["interval"][0] for r in rows], float)
    hi = np.array([r["interval"][1] for r in rows], float)
    x = np.sqrt(lo * hi)
    for n, k in enumerate(keys):
        y = np.array([r[k].kappa2 for r in rows])
        e = np.array([r[k].kappa2 * r[k].kappa2_rel_unc for r in rows])
        ax.errorbar(x * (1 + 0.012 * (n - 1.5)), y, e, fmt=MARKERS[n % 7], color=COLORS[n % 7], ms=6, lw=1, label=k)
    ax.axhline(1.0, color="k", lw=1, ls=":")
    ax.set_xscale("log")
    ax.set_ylim(*ylim)
    ax.set_xlabel(r"$p_T^{ave}$ (GeV)")
    ax.set_ylabel(r"$\kappa^2 = \sum \hat V / \sum$ Sumw2")
    _label(ax, text, right_label, fontsize=11, loc="upper left" if False else "upper right")
    return _save(fig, path, save_png)
