"""Plots for 02_mc_jet_eta_resolution.ipynb (mplhep CMS style, as in inclusive_smearing).

Conventions shared with the other MC notebooks: the selection label in the top-left corner,
the legend in the upper right, the sample on the right of the CMS label, one y range per plot type
(passed in by the notebook), PDF always written and PNG optional.
"""

from __future__ import annotations

import numpy as np

from hist_analysis.python import eta_resolution as ER
from hist_analysis.python.inclusive_smearing import _plt, _save

COLORS = ("tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown", "tab:pink",
          "tab:gray", "tab:olive", "tab:cyan")
MARKERS = ("o", "s", "^", "v", "D", "P", "X", "<", ">", "h")


def _label(ax, text, right_label, legend=True, legend_loc="upper right", fontsize=14):
    import mplhep as hep
    ax.text(0.04, 0.95, text, transform=ax.transAxes, fontsize=17, va="top", ha="left")
    if legend:
        ax.legend(fontsize=fontsize, loc=legend_loc)
    hep.cms.label("", data=False, ax=ax, rlabel=right_label, fontsize=17)


def _centres(edges):
    edges = np.asarray(edges, float)
    return 0.5 * (edges[1:] + edges[:-1])


def gaussian_curve(width: ER.Width, edges, area):
    """Bin-averaged Gaussian core (unit-area normalisation of the histogram times its core weight)."""
    x = np.linspace(edges[0], edges[-1], 801)
    if not np.isfinite(width.core_sigma):
        return x, np.full_like(x, np.nan)
    # Peak height of the fitted core relative to the unit-area histogram is not stored; draw the
    # Gaussian with the fitted mean and sigma normalised to the core weight inside +-2 sigma.
    g = np.exp(-0.5 * ((x - width.core_mean) / width.core_sigma) ** 2) / (np.sqrt(2 * np.pi) * width.core_sigma)
    return x, area * g


def plot_delta_shapes(shapes, *, xlabel, text, right_label, path, xlim=(-0.2, 0.2), ylim=None,
                      marker_size=6.0, save_png=False, show_core=True, ylabel="(1/N) dN/d$\\Delta$", unit=""):
    """Unit-area Delta distributions (log y), one curve per detector-eta region.

    ``shapes``: {label: (edges, values, errors, Width)} with values already normalised to unit area
    (per unit Delta).
    """
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    for n, (label, (edges, y, e, w)) in enumerate(shapes.items()):
        c = _centres(edges)
        ok = y > 0
        color = COLORS[n % len(COLORS)]
        lab = f"{label}: $\\sigma_{{core}}$ = {w.core_sigma:.4f}{unit}" if np.isfinite(w.core_sigma) else label
        ax.errorbar(c[ok], y[ok], e[ok], fmt=MARKERS[n % len(MARKERS)], ms=marker_size, color=color, lw=1.0, label=lab)
        if show_core and np.isfinite(w.core_sigma):
            core = (np.abs(c - w.core_mean) < 2 * w.core_sigma)
            # Core weight: the unit-area histogram integral within +-2 sigma divided by the Gaussian
            # probability in +-2 sigma (0.9545), so the curve matches the core, not the tails.
            area = float(np.sum(y[core] * np.diff(edges)[core])) / 0.9545
            x, g = gaussian_curve(w, edges, area)
            ax.plot(x, g, color=color, lw=1.0, ls="--")
    ax.set_yscale("log")
    ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, fontsize=12)
    fig.tight_layout()
    return _save(fig, path, save_png)


def _width_arrays(rows, attr):
    values = np.array([getattr(w, attr) for w in rows], float)
    if attr == "core_sigma":
        errors = np.array([w.core_sigma_error for w in rows], float)
    else:
        errors = np.zeros_like(values)
    return values, errors


def plot_width_vs_eta(series, *, xlabel, text, right_label, path, sigma_ylim=None, mean_ylim=None,
                      xlim=(-3.0, 3.0), sigma_label="$\\sigma$", mean_label="mean", marker_size=6.0,
                      save_png=False):
    """Top: Gaussian-core sigma (filled) and RMS (open); bottom: core mean. ``series``: {label: (edges, rows)}."""
    plt, _ = _plt()
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=(3, 1.6)))
    for n, (label, (edges, rows)) in enumerate(series.items()):
        c = _centres(edges)
        color, marker = COLORS[n % len(COLORS)], MARKERS[n % len(MARKERS)]
        sigma, sigma_e = _width_arrays(rows, "core_sigma")
        rms, _ = _width_arrays(rows, "rms")
        mean, _ = _width_arrays(rows, "core_mean")
        ax.errorbar(c, sigma, sigma_e, fmt=marker, color=color, ms=marker_size, label=label)
        ax.plot(c, rms, marker, color=color, ms=marker_size, mfc="none", alpha=0.7)
        rax.plot(c, mean, marker, color=color, ms=marker_size)
    ax.plot([], [], "o", color="k", mfc="none", label="open: RMS")
    ax.set_ylabel(sigma_label)
    rax.axhline(0.0, color="k", lw=0.8)
    rax.set_ylabel(mean_label, fontsize=18)
    rax.set_xlabel(xlabel)
    if sigma_ylim is not None:
        ax.set_ylim(*sigma_ylim)
    if mean_ylim is not None:
        rax.set_ylim(*mean_ylim)
    ax.set_xlim(*xlim)
    _label(ax, text, right_label, fontsize=13)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_width_vs_pt(series, *, text, right_label, path, ylabel="$\\sigma$", ylim=None, xlim=(10., 1010.),
                     marker_size=6.0, save_png=False):
    """Gaussian-core sigma (filled) and RMS (open) vs ref pT, log x. ``series``: {label: (pt_edges, rows)}."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    for n, (label, (edges, rows)) in enumerate(series.items()):
        edges = np.asarray(edges, float)
        c = np.sqrt(edges[:-1] * edges[1:])
        color, marker = COLORS[n % len(COLORS)], MARKERS[n % len(MARKERS)]
        sigma, sigma_e = _width_arrays(rows, "core_sigma")
        rms, _ = _width_arrays(rows, "rms")
        ax.errorbar(c, sigma, sigma_e, xerr=[c - edges[:-1], edges[1:] - c], fmt=marker, color=color,
                    ms=marker_size, label=label)
        ax.plot(c, rms, marker, color=color, ms=marker_size, mfc="none", alpha=0.7)
    ax.plot([], [], "o", color="k", mfc="none", label="open: RMS")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_xlabel("$p_T^{ref}$ (GeV)")
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, fontsize=13)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_ref_vs_reco(edges, ref, ref_err, reco, reco_err, ratio, ratio_err, *, xlabel, ylabel, text,
                     right_label, path, xlim=None, ylim=None, ratio_ylim=(0.9, 1.1), marker_size=8.0,
                     ratio_label="reco / ref", labels=("ref $\\eta$", "reco $\\eta$"), save_png=False):
    """Overlay of the ref and reco eta distributions of the same jets, and reco/ref."""
    plt, _ = _plt()
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=(3, 1.4)))
    c, half = _centres(edges), 0.5 * np.diff(edges)
    for y, e, color, marker, label, z in ((ref, ref_err, "tab:blue", "s", labels[0], 3),
                                          (reco, reco_err, "black", "o", labels[1], 5)):
        ok = y > 0
        ax.errorbar(c[ok], y[ok], e[ok], xerr=half[ok], fmt=marker, color=color, ms=marker_size, label=label, zorder=z)
    rax.errorbar(c, ratio, ratio_err, xerr=half, fmt="o", color="black", ms=marker_size)
    rax.axhline(1.0, color="k", lw=0.8)
    for y in (0.98, 1.02):
        rax.axhline(y, color="0.6", lw=0.6, ls=":")
    rax.set_ylim(*ratio_ylim)
    rax.set_ylabel(ratio_label, fontsize=18)
    rax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)
    _label(ax, text, right_label)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_curves(series, *, xlabel, ylabel, text, right_label, path, xlim=None, ylim=None, hline=None,
                marker_size=6.0, save_png=False, legend_loc="lower center"):
    """Several step-like curves vs eta (purity, stability, ...). ``series``: {label: (edges, values)}."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(10, 8))
    for n, (label, (edges, values)) in enumerate(series.items()):
        c = _centres(edges)
        ax.plot(c, values, MARKERS[n % len(MARKERS)], color=COLORS[n % len(COLORS)], ms=marker_size, label=label)
    if hline is not None:
        ax.axhline(hline, color="0.6", lw=0.8, ls=":")
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, legend_loc=legend_loc, fontsize=13)
    fig.tight_layout()
    return _save(fig, path, save_png)
