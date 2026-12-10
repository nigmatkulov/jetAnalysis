"""Figures for 05_unfold2D_technical_closure.ipynb (Step 1 of the unfolding revisit).

mplhep CMS style through the shared helpers of ``response_binning_plots`` (as ``mc_closure_plots``); PDF always,
PNG optional. All figures read ``technical_closure.Trajectory`` grid arrays, so every method is drawn the same way.
"""

from __future__ import annotations

import numpy as np

from hist_analysis.python import technical_closure as TC
from hist_analysis.python.response_binning_plots import COLORS, MARKERS, _label, _plt, _save


def _ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.isfinite(a) & np.isfinite(b) & (b != 0), a / b, np.nan)


def plot_benchmark_eta(tr: TC.Trajectory, k: int, edges, *, path, right_label, text, cols=4,
                       ratio_gen_ylim=(0.8, 1.2), ratio_reco_ylim=(0.95, 1.05), save_png=True):
    """Per-interval eta_CM distributions (per unit eta) of one method and scenario at k iterations.

    Top: gen (the truth to recover, black line), reco (pseudo-data, open squares), unfolded (points) and refolded
    (dashed). Middle: reco/gen and unfolded/gen. Bottom: refolded/reco. Error bars: MC statistical uncertainty of
    gen and reco (for scale only: the technical closure has no statistical fluctuation); unfolded and refolded are
    drawn without errors.
    """
    plt, _ = _plt()
    iv = TC.grid_intervals(edges)
    n = len(iv)
    rows = int(np.ceil(n / cols))
    e = TC.ETA_EDGES
    xc = 0.5 * (e[1:] + e[:-1])
    width = np.diff(e)
    fig = plt.figure(figsize=(5.2 * cols, 6.6 * rows))
    outer = fig.add_gridspec(rows, cols, hspace=0.25, wspace=0.3, top=0.95, bottom=0.04, left=0.07, right=0.98)
    u, r = tr.unfolded[k], tr.refolded[k]
    for i, (a, b) in enumerate(iv):
        s = slice(i * TC.N_ETA, (i + 1) * TC.N_ETA)
        g = outer[i // cols, i % cols].subgridspec(3, 1, height_ratios=[3, 1.2, 1.2], hspace=0.06)
        a1, a2, a3 = (fig.add_subplot(g[0]), fig.add_subplot(g[1]), fig.add_subplot(g[2]))
        gen, reco = tr.gen[s] / width, tr.reco[s] / width
        a1.stairs(np.nan_to_num(gen), e, color="k", lw=1.4, label="gen (truth to recover)")
        a1.errorbar(xc, reco, tr.reco_err[s] / width, fmt="s", ms=3, mfc="none", color=COLORS[1], lw=1,
                    label="reco (pseudo-data)")
        a1.plot(xc, u[s] / width, "o", ms=3, color=COLORS[0], label=f"unfolded (k = {k})")
        a1.stairs(np.nan_to_num(r[s] / width), e, color=COLORS[2], ls="--", lw=1.2, label="refolded")
        top = np.nanmax(np.concatenate([gen, reco, u[s] / width]))
        a1.set_ylim(0, 1.45 * top if np.isfinite(top) and top > 0 else 1)
        a1.text(0.04, 0.94, f"{a:g}-{b:g} GeV", transform=a1.transAxes, fontsize=11, va="top")
        a2.errorbar(xc, _ratio(tr.reco[s], tr.gen[s]), _ratio(tr.reco_err[s], tr.gen[s]), fmt="s", ms=3,
                    mfc="none", color=COLORS[1], lw=1)
        a2.plot(xc, _ratio(u[s], tr.gen[s]), "o", ms=3, color=COLORS[0])
        a2.set_ylim(*ratio_gen_ylim)
        a3.plot(xc, _ratio(r[s], tr.reco[s]), "^", ms=3, color=COLORS[2])
        a3.set_ylim(*ratio_reco_ylim)
        for ax in (a1, a2, a3):
            ax.set_xlim(e[0], e[-1])
            ax.tick_params(labelsize=9)
        for ax in (a1, a2):
            ax.tick_params(labelbottom=False)
        a1.yaxis.get_offset_text().set_fontsize(8)
        for ax in (a2, a3):
            ax.axhline(1, color="k", lw=0.8)
        if i % cols == 0:
            a1.set_ylabel(r"$dN/d\eta_{CM}^{dijet}$", fontsize=11)
            a2.set_ylabel("reco/gen\nunf/gen", fontsize=8)
            a3.set_ylabel("refold/reco", fontsize=8)
        if i + cols >= n:
            a3.set_xlabel(r"$\eta_{CM}^{dijet}$", fontsize=12)
    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", ncol=4, fontsize=13, frameon=False, bbox_to_anchor=(0.98, 0.99))
    fig.text(0.07, 0.982, r"$\bf{CMS}$ $\it{Simulation}$", fontsize=18, va="center")
    fig.text(0.07, 0.966, f"{text} — {right_label}", fontsize=13, va="center")
    return _save(fig, path, save_png)


def plot_benchmark_ptave(trs: dict, k: int, edges, *, path, right_label, text, save_png=True):
    """Eta-integrated pTave spectra (sum over the grid cells where every drawn method has a value), per GeV.

    ``trs``: {label: Trajectory} of the same scenario. gen and reco are taken from the first trajectory.
    """
    plt, _ = _plt()
    iv = TC.grid_intervals(edges)
    pe = np.array([a for a, _ in iv] + [iv[-1][1]], float)
    w = np.diff(pe)
    xc = np.sqrt(pe[:-1] * pe[1:])
    common = np.ones(len(next(iter(trs.values())).gen), bool)
    for tr in trs.values():
        common &= np.isfinite(tr.gen) & np.isfinite(tr.unfolded[k])
    blk = lambda x, m: np.array([np.nansum(np.where(m[i * TC.N_ETA:(i + 1) * TC.N_ETA], x[i * TC.N_ETA:(i + 1) * TC.N_ETA], 0))
                                 for i in range(len(iv))])
    ref = next(iter(trs.values()))
    gen, reco = blk(ref.gen, common), blk(ref.reco, np.isfinite(ref.reco))
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(10, 12), sharex=True,
                                     gridspec_kw=dict(height_ratios=[3, 1.2, 1.2], hspace=0.05))
    a1.stairs(gen / w, pe, color="k", lw=1.5, label="gen")
    a1.plot(xc, reco / w, "s", mfc="none", color="k", ms=5, label="reco (pseudo-data)")
    a2.plot(xc, reco / gen, "s", mfc="none", color="k", ms=5, label="reco / gen")
    for n, (lab, tr) in enumerate(trs.items()):
        u = blk(tr.unfolded[k], common)
        rf = blk(tr.refolded[k], np.isfinite(tr.refolded[k]))
        rr = blk(tr.reco, np.isfinite(tr.refolded[k]))
        off = 1 + 0.012 * (n - len(trs) / 2)
        a1.plot(xc * off, u / w, MARKERS[n], color=COLORS[n], ms=5, label=f"{lab}: unfolded")
        a2.plot(xc * off, u / gen, MARKERS[n], color=COLORS[n], ms=5)
        a3.plot(xc * off, rf / rr, MARKERS[n], color=COLORS[n], ms=5)
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_ylabel(r"$dN/dp_T^{ave}$ (GeV$^{-1}$, MC weights)")
    _label(a1, text, right_label, fontsize=11, loc="lower left")
    for ax, lab in ((a2, "unf/gen, reco/gen"), (a3, "refold/reco")):
        ax.axhline(1, color="k", lw=0.8)
        ax.set_ylabel(lab, fontsize=12)
    a2.set_ylim(0.9, 1.1)
    a3.set_ylim(0.98, 1.02)
    a3.set_xlabel(r"$p_T^{ave}$ (GeV)")
    from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter
    a3.xaxis.set_major_locator(FixedLocator([50, 100, 200, 500, 1000]))
    a3.xaxis.set_major_formatter(ScalarFormatter())
    a3.xaxis.set_minor_locator(NullLocator())
    return _save(fig, path, save_png)


def plot_convergence(rows, *, metric, ylabel, path, right_label, text, save_png=True):
    """``metric`` vs k for every (method, scenario) in ``rows`` (dicts from ``technical_closure.metrics``)."""
    plt, _ = _plt()
    fig, ax = plt.subplots(figsize=(11, 8))
    keys = list(dict.fromkeys((r["method"], r["scenario"]) for r in rows))
    # Colour encodes the method, marker + line style the scenario, so no two curves share a style
    # (a single colour cycle repeated after 7 of the 16 curves).
    methods = list(dict.fromkeys(m for m, _ in keys))
    scenarios = list(dict.fromkeys(s for _, s in keys))
    styles = ["-", "--", ":", "-."]
    for m, s in keys:
        sel = [r for r in rows if r["method"] == m and r["scenario"] == s]
        i, j = methods.index(m), scenarios.index(s)
        ax.plot([r["k"] for r in sel], [max(r[metric], 1e-17) for r in sel],
                styles[j % len(styles)] + MARKERS[j % 7], color=COLORS[i % 7], ms=5, label=f"{m}, {s}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("D'Agostini iterations k")
    ax.set_ylabel(ylabel)
    _label(ax, text, right_label, fontsize=10)
    return _save(fig, path, save_png)
