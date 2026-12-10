"""Figures for 05_unfold2D_closure_step2.ipynb (Step 2 of the unfolding-closure revisit).

The per-interval benchmark figures reuse ``technical_closure_plots`` (gen, reco, unfolded, refolded per pT_ave
interval in eta_CM, and the eta-integrated pT_ave spectrum). This module adds the Step 2 summaries:
- interval pulls (bias / data-like statistical sigma) per scenario for several layouts or fake models;
- the free low columns (fiducial 40-50 groups, failing 40-50, underflow) as unfolded / true vs k.
"""

from __future__ import annotations

import numpy as np

from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _plt, _save


def plot_interval_pulls(df, *, series, k, scenarios, path, right_label, text, series_label=None, save_png=True,
                        ylim=(-6, 6)):
    """One panel per scenario: interval pull (bias / sigma) vs reported pT_ave interval, one line per ``series``.

    ``df`` rows: interval metrics with columns scenario, k, interval, pull and the ``series`` column. Shaded band:
    |pull| < 0.5 (Step 2 acceptance for 50-70 GeV).
    """
    plt, _ = _plt()
    n = len(scenarios)
    cols = 3
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(6.5 * cols, 4.4 * rows), squeeze=False, sharey=True)
    d = df[df.k == k]
    intervals = list(dict.fromkeys(d.interval))
    x = np.arange(len(intervals))
    for i, sc in enumerate(scenarios):
        ax = axes[i // cols][i % cols]
        for n_s, s in enumerate(dict.fromkeys(d[series])):
            sel = d[(d.scenario == sc) & (d[series] == s)].set_index("interval").reindex(intervals)
            ax.plot(x + 0.08 * (n_s - 1), sel.pull, MARKERS[n_s % 7] + "-", color=COLORS[n_s % 7], ms=4, lw=0.8,
                    label=f"{series_label or series} {s}")
        ax.axhspan(-0.5, 0.5, color="0.85", zorder=0)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylim(*ylim)
        ax.set_xticks(x)
        ax.set_xticklabels(intervals, rotation=90, fontsize=8)
        ax.text(0.03, 0.95, sc, transform=ax.transAxes, fontsize=10, va="top")
        if i % cols == 0:
            ax.set_ylabel("interval bias / stat. sigma", fontsize=11)
    for j in range(n, rows * cols):
        axes[j // cols][j % cols].set_visible(False)
    axes[0][0].legend(fontsize=8, loc="lower right", frameon=False)
    fig.text(0.06, 0.995, r"$\bf{CMS}$ $\it{Simulation}$" + f"   {text}, k = {k} — {right_label}", fontsize=13,
             va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)


def plot_low_columns(df, *, path, right_label, text, save_png=True):
    """unfolded / true of each free low column vs k, one panel per scenario (``df``: low-column rows)."""
    plt, _ = _plt()
    scenarios = list(dict.fromkeys(df.scenario))
    cols = 3
    rows = int(np.ceil(len(scenarios) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(6.5 * cols, 4.2 * rows), squeeze=False, sharey=True)
    for i, sc in enumerate(scenarios):
        ax = axes[i // cols][i % cols]
        for n_c, c in enumerate(dict.fromkeys(df.column)):
            sel = df[(df.scenario == sc) & (df.column == c)].sort_values("k")
            ax.plot(sel.k, sel.ratio, MARKERS[n_c % 7] + "-", color=COLORS[n_c % 7], ms=4, lw=0.8, label=c)
        ax.axhline(1, color="k", lw=0.6)
        ax.set_xscale("log")
        ax.set_ylim(0.5, 1.5)
        ax.text(0.03, 0.95, sc, transform=ax.transAxes, fontsize=10, va="top")
        ax.set_xlabel("D'Agostini iterations k", fontsize=10)
        if i % cols == 0:
            ax.set_ylabel("unfolded / true", fontsize=11)
    for j in range(len(scenarios), rows * cols):
        axes[j // cols][j % cols].set_visible(False)
    axes[0][0].legend(fontsize=7, loc="lower left", frameon=False)
    fig.text(0.06, 0.995, r"$\bf{CMS}$ $\it{Simulation}$" + f"   {text} — {right_label}", fontsize=13, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)
