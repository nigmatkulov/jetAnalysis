"""mplhep figures for the factorised JES/JER parametrisation (hist_analysis/python/jes_jer_eta.py).

Every fit figure prints the fitted parameter values, as requested for the derivation.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from hist_analysis.python import jes_jer_eta as J
from hist_analysis.python import smeared_gen_model as sgm

SAMPLE_LABELS = {
    "embedding_Pbgoing": "Embedded PYTHIA, Pb-going",
    "embedding_pgoing": "Embedded PYTHIA, p-going",
    "pythia_Pbgoing": "PYTHIA, Pb-going",
    "pythia_pgoing": "PYTHIA, p-going",
    "pythia_cp5_pp": "PYTHIA8 CP5, pp",
}


def _save(fig, path, save_png):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path.with_suffix(".pdf"))
    if save_png:
        fig.savefig(path.with_suffix(".png"), dpi=80)
    plt.close(fig)
    return path.with_suffix(".pdf")


def _label(ax, sample, fontsize=16):
    hep.cms.label("", data=False, ax=ax, rlabel=SAMPLE_LABELS.get(sample, sample), fontsize=fontsize)


def _slice_label(sl):
    return f"{sl[0]:g} < $p_T^{{ref}}$ < {sl[1]:g} GeV"


def plot_base(par: J.Parametrisation, path, save_png=False):
    """Base JER and JES versus ref pT in |eta| < 0.8, with fits and parameter values."""
    hep.style.use("CMS")
    b = par.quality["base"]
    fig, axs = plt.subplots(1, 2, figsize=(20, 8.5))
    pt = np.geomspace(30., 1000., 300)
    ok = b["ok"]
    for ax, key, err, func, params, names, chi2, ndf, ylab in (
        (axs[0], "sigma", "sigma_err", J.jer_base, par.jer_base, ("N", "S", "C"), b["jer_chi2"], b["jer_ndf"],
         r"JER = $\sigma$ (Gaussian core)"),
        (axs[1], "mu", "mu_err", J.jes_base, par.jes_base, ("c_0", "c_1", "c_2"), b["jes_chi2"], b["jes_ndf"],
         r"JES = $\mu$ (Gaussian core)")):
        ax.errorbar(b["pt"][ok], b[key][ok], b[err][ok], fmt="o", color="k", ms=5, label="MC, $|\\eta| < 0.8$")
        ax.plot(pt, func(np.clip(pt, *par.pt_clamp), params), "r-", label="fit (clamped outside the fit range)")
        ax.axvspan(par.pt_clamp[1], 1000., color="0.9")
        ax.set_xscale("log")
        ax.set_xlabel(r"$p_T^{ref}$ (GeV)")
        ax.set_ylabel(ylab)
        form = (r"$(N|N|/p_T^2 + S^2/p_T + C^2)^{1/2}$" if key == "sigma"
                else r"$c_0 + c_1\ln p_T + c_2\ln^2 p_T$")
        text = [form] + [f"${n}$ = {v:.5g}" for n, v in zip(names, params)] + [f"$\\chi^2$/ndf = {chi2:.1f}/{ndf}"]
        ax.text(0.40, 0.95, "\n".join(text), transform=ax.transAxes, va="top", fontsize=15)
        ax.legend(loc="lower left", fontsize=14)
        _label(ax, par.sample)
    return _save(fig, path, save_png)


def _param_text(values, quantity):
    if quantity == "jer":
        names, breaks = ("A_1", "m_1", "s_1", "A_2", "m_2", "s_2", "p_0", "p_1", "p_2", "B", "w"), (2, 5, 8)
    else:
        names, breaks = ("p_0", "p_1", "p_2", "p_3", "p_4", "B", "w"), (2, 4)
    return "  ".join(f"${n}$={v:.4g}" + ("\n" if i in breaks else "") for i, (n, v) in enumerate(zip(names, values)))


def plot_eta_curves(par: J.Parametrisation, quantity: str, path, save_png=False):
    """Normalised JER or JES versus eta in the twelve slices, with fits and parameter values."""
    hep.style.use("CMS")
    fig, axs = plt.subplots(3, 4, figsize=(30, 21), sharex=True)
    c = par.quality["eta_centres"]
    xs = np.linspace(-par.eta_clamp, par.eta_clamp, 601)
    params = par.jer_eta if quantity == "jer" else par.jes_eta
    for j, ax in enumerate(axs.flat):
        curve = par.quality["curves"][quantity, j]
        ax.errorbar(c, curve["y"], curve["e"], fmt="o", color="k", ms=4, label="MC / mean($|\\eta|<0.8$)")
        inside = (xs >= par.eta_low[j]) & (xs <= par.eta_high[j])
        ax.plot(xs[inside], J.eta_function(xs[inside], params[j], quantity), "r-", label="fit (populated range)")
        used = par._factor(params, np.full(len(xs), par.slice_pt_mean[j]), xs, quantity)
        ax.plot(xs, used, "b:", lw=1.5, label="applied at slice mean $p_T$")
        if quantity == "jes" and "jes_per_slice" in par.quality:
            ax.plot(xs[inside], J.eta_function(xs[inside], par.quality["jes_per_slice"][j], "jes"), "g--", lw=1,
                    label="independent slice fit (not used)")
        ax.axvspan(-J.CENTRAL, J.CENTRAL, color="0.92")
        ax.set_ylim((0.6, 1.9) if quantity == "jer" else (0.95, 1.04))
        fit = curve["fit"]
        if quantity == "jes":   # chi2 of the smooth (used) curve in this slice
            sel = np.isfinite(curve["y"]) & np.isfinite(curve["e"]) & (curve["e"] > 0)
            chi2 = float(np.sum(((J.eta_function(c[sel], params[j], "jes") - curve["y"][sel]) / curve["e"][sel]) ** 2))
            fit = type(fit)(params[j], fit.errors, chi2, int(sel.sum()), True)
        ax.set_title(f"{_slice_label(par.pt_slices[j])}   $\\chi^2$/ndf = {fit.chi2:.0f}/{fit.ndf}"
                     f"   norm = {curve['norm']:.4f}", fontsize=17)
        ax.text(0.02, 0.97, _param_text(params[j], quantity), transform=ax.transAxes, va="top", fontsize=11.5,
                family="monospace")
    axs[0, 0].legend(loc="lower left", fontsize=14)
    for ax in axs[-1]:
        ax.set_xlabel(r"$\eta^{ref}_{lab}$ (unflipped)")
    for ax in axs[:, 0]:
        ax.set_ylabel(("JER" if quantity == "jer" else "JES") + " / central mean")
    form = "gaus + gaus + pol2" if quantity == "jer" else "pol4"
    fig.suptitle(f"{SAMPLE_LABELS.get(par.sample, par.sample)}:  f($\\eta$) = {form}"
                 r" + B$\,$[exp(($\eta$-2.6)/w) + exp((-$\eta$-2.6)/w)]", fontsize=24)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)


def plot_closure(par: J.Parametrisation, path, save_png=False):
    """Model / per-cell Gaussian core (model averaged over each cell's pT spectrum)."""
    hep.style.use("CMS")
    c = par.quality["eta_centres"]
    fig, axs = plt.subplots(1, 2, figsize=(22, 9))
    for ax, quantity, lim in ((axs[0], "jer", 0.1), (axs[1], "jes", 0.01)):
        r = par.quality["closure"][quantity]
        mesh = ax.pcolormesh(np.arange(len(par.pt_slices) + 1), J.ETA_EDGES, r, cmap="RdBu_r",
                             vmin=1 - lim, vmax=1 + lim, shading="flat")
        fig.colorbar(mesh, ax=ax, label=f"{quantity.upper()} model / MC")
        ax.set_xticks(np.arange(len(par.pt_slices)) + 0.5)
        ax.set_xticklabels([f"{a:g}-{b:g}" for a, b in par.pt_slices], rotation=60, fontsize=12)
        ax.set_xlabel(r"$p_T^{ref}$ slice (GeV)")
        ax.set_ylabel(r"$\eta^{ref}_{lab}$")
        inner = np.abs(c) < 2.5
        lo, hi = np.nanpercentile(r[inner], [5, 95])
        ax.set_title(f"$|\\eta|<2.5$: 5-95% [{lo:.3f}, {hi:.3f}]", fontsize=16)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_factor_vs_pt(par: J.Parametrisation, path, save_png=False, etas=(0.0, 1.0, 1.4, 2.0, 2.4, 2.7, -2.7)):
    """The interpolated eta factor and the full JER/JES versus pT, to check smoothness."""
    hep.style.use("CMS")
    pt = np.geomspace(20., 1000., 400)
    fig, axs = plt.subplots(1, 2, figsize=(20, 8.5))
    for eta in etas:
        axs[0].plot(pt, par.jer(pt, np.full(len(pt), eta)), label=f"$\\eta$ = {eta:+.1f}")
        axs[1].plot(pt, par.jes(pt, np.full(len(pt), eta)), label=f"$\\eta$ = {eta:+.1f}")
    for ax, lab in ((axs[0], "JER model"), (axs[1], "JES model")):
        for x in par.slice_pt_mean:
            ax.axvline(x, color="0.8", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel(r"$p_T$ (GeV)")
        ax.set_ylabel(lab)
        ax.legend(fontsize=13, ncol=2)
        _label(ax, par.sample)
    return _save(fig, path, save_png)


def plot_dscb(rows, sample, path, save_png=False):
    """Response with Gaussian-core and DSCB fits (log scale), and the width ratio."""
    hep.style.use("CMS")
    regions = list(dict.fromkeys(r["region"] for r in rows))
    slices = list(dict.fromkeys(r["slice"] for r in rows))
    fig, axs = plt.subplots(len(regions), len(slices), figsize=(4.2 * len(slices), 4.2 * len(regions)),
                            sharex=True, squeeze=False)
    for row in rows:
        ax = axs[regions.index(row["region"]), slices.index(row["slice"])]
        edges, y, e = row["r_edges"], row["y"], row["e"]
        centres = 0.5 * (edges[1:] + edges[:-1])
        norm = y.sum()
        ax.errorbar(centres, y / norm, e / norm, fmt="o", color="k", ms=3)
        g, d = row["gauss"].values, row["dscb"].values
        fine = np.linspace(edges[0], edges[-1], 400)
        width = edges[1] - edges[0]
        ax.plot(fine, g[0] * np.exp(-0.5 * ((fine - g[1]) / g[2]) ** 2) / norm, "b-", lw=1.2)
        ax.plot(fine, d[0] * sgm.cb_density((fine - d[1]) / d[2], d[3], d[4], d[5], d[6]) / norm, "r--", lw=1.2)
        ax.set_yscale("log")
        ax.set_ylim(1e-6, 0.5)
        ax.text(0.03, 0.97, f"{row['slice'][0]:g}-{row['slice'][1]:g} GeV\n"
                f"$\\eta$ {row['region'][0]:g}..{row['region'][1]:g}\n"
                f"$\\sigma_G$={g[2]:.4f}\n$\\sigma_{{CB}}$={d[2]:.4f}\nratio {row['ratio']:.3f}"
                f"\n$\\alpha$={d[3]:.2f},{d[5]:.2f}\nn={d[4]:.1f},{d[6]:.1f}" + ("\n(at bound)" if row["at_bound"] else ""),
                transform=ax.transAxes, va="top", fontsize=10)
        del width
    for ax in axs[-1]:
        ax.set_xlabel(r"$p_T^{reco}/p_T^{ref}$", fontsize=14)
    fig.suptitle(f"{SAMPLE_LABELS.get(sample, sample)}: Gaussian core (blue, $\\pm$2 RMS) vs "
                 "double-sided Crystal Ball (red dashed)", fontsize=22)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return _save(fig, path, save_png)


def plot_dscb_ratio(rows_by_sample, path, save_png=False):
    """sigma(DSCB)/sigma(Gaussian core) versus pT slice, per eta region and sample."""
    hep.style.use("CMS")
    fig, ax = plt.subplots(figsize=(13, 8.5))
    markers = "osD^v"
    for k, (sample, rows) in enumerate(rows_by_sample.items()):
        for region in dict.fromkeys(r["region"] for r in rows):
            sel = [r for r in rows if r["region"] == region]
            x = [np.sqrt(r["slice"][0] * min(r["slice"][1], 1000.)) for r in sel]
            ax.plot(x, [r["ratio"] for r in sel], markers[k % 5] + "-", ms=6, lw=0.8,
                    label=f"{sample}, $\\eta$ {region[0]:g}..{region[1]:g}")
    ax.axhline(1.0, color="k", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel(r"$p_T^{ref}$ slice (GeV)")
    ax.set_ylabel(r"$\sigma_{DSCB} / \sigma_{Gauss\ core}$")
    ax.legend(fontsize=8, ncol=2)
    hep.cms.label("", data=False, ax=ax, fontsize=16)
    return _save(fig, path, save_png)
