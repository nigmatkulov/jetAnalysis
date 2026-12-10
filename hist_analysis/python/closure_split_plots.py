"""Figures for 05_unfold2D_closure_split.ipynb (split-sample closure); square panels, PDF by default.

- ``plot_pulls``: histogram of per-cell pulls (residual / sample standard deviation) with the unit Gaussian;
- ``plot_metric_vs_interval``: a closure metric vs pT_ave interval, one line per curve, reference line.
Shapes per interval reuse ``closure_step3_plots.plot_shapes``.
"""
from __future__ import annotations

import numpy as np

from hist_analysis.python.closure_step3_plots import _header
from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _plt, _save


def plot_pulls(pulls: dict, *, path, right_label, text, save_png=False, bins=np.linspace(-5, 5, 41)):
    """``pulls[label] = 1D array`` of per-cell pulls; normalised histograms with mean and rms in the legend."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(9, 9))
    w = bins[1] - bins[0]
    x = np.linspace(bins[0], bins[-1], 400)
    ax.plot(x, np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi), "k--", lw=1.0, label="N(0, 1)")
    for n, (lab, p) in enumerate(pulls.items()):
        p = np.asarray(p, float)
        h, _ = np.histogram(np.clip(p, bins[0] + 1e-9, bins[-1] - 1e-9), bins)
        ax.step(bins[:-1], h / (len(p) * w), where="post", color=COLORS[n % 7], lw=1.3,
                label=f"{lab}: mean {p.mean():+.2f}, rms {np.sqrt(np.mean(p * p)):.2f}, N = {len(p)}")
    ax.set_xlabel("pull per cell: (unfolded - true) / sigma", fontsize=12)
    ax.set_ylabel("probability density", fontsize=12)
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 1)
    ax.legend(fontsize=9, frameon=False, loc="upper right")
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)


def plot_metric_vs_interval(df, *, metric, path, right_label, text, ref=None, band=None, logy=False, save_png=False,
                            ylabel=None):
    """``df`` rows: curve, interval (reported order), metric. ``ref``: reference line; ``band``: (lo, hi) shaded."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(9, 9))
    intervals = list(dict.fromkeys(df.interval))
    x = np.arange(len(intervals))
    if band is not None:
        ax.axhspan(*band, color="0.85", lw=0)
    if ref is not None:
        ax.axhline(ref, color="k", ls="--", lw=0.8)
    for n, c in enumerate(dict.fromkeys(df.curve)):
        d = df[df.curve == c].set_index("interval").reindex(intervals)
        ax.plot(x + 0.06 * (n - 1), d[metric].to_numpy(), MARKERS[n % 7] + "-", color=COLORS[n % 7], ms=5, lw=0.9,
                label=c)
    ax.set_xticks(x)
    ax.set_xticklabels(intervals, rotation=60, fontsize=9)
    ax.set_xlabel(r"$p_{\rm T}^{\rm ave}$ interval (GeV)", fontsize=12)
    ax.set_ylabel(ylabel or metric.replace("_", " "), fontsize=12)
    if logy:
        ax.set_yscale("log")
    ax.legend(fontsize=9, frameon=True, framealpha=0.85, loc="upper right")
    _header(fig, text, right_label)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return _save(fig, path, save_png)
