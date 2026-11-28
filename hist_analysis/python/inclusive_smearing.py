"""Inclusive-jet comparison of reco, gen, and smeared gen (03_mc_jet_smearing_effect.ipynb).

All inputs are TH2 (pT on x, eta on y) except the legacy eta-dependent smeared histogram
``hGenInclusiveJetDefExtraPtEtaFlipped`` (eta on x, pT on y; 10 replicas at full weight,
filled only for events with at least two gen jets), which is transposed and scaled by 1/10.

Curves (all MC, no data/MC JER scale factor):
  reco          hRecoInclusiveJetPtEta{CM,Lab}        selected reco jets (jet ID), corrected pT
  gen           hGenInclusiveJetPtEta{CM,Lab}         all gen jets
  gen smeared   hGenInclusiveJetSmearedJesPtEta{CM,Lab}  every gen jet x (MC JES + MC JER),
                10 replicas at weight/10 (per-sample factorised parametrisation)
  legacy        hGenInclusiveJetDefExtraPtEtaFlipped  (lab only) eta-dependent JER, no JES

Spectra are per unit pT and eta. Ratios use independent-error propagation; gen and smeared gen
come from the same events, so their ratio errors are not independent (display only).
"""

from __future__ import annotations

from array import array
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from hist_analysis.python.forward_backward import fold_eta_histogram, forward_backward_ratio
from hist_analysis.python.notebook_setup import load_root

ROOT = load_root(batch=True)

EPS = 1e-6


@dataclass(frozen=True)
class Curve:
    label: str
    key: str
    color: str
    marker: str
    transposed: bool = False
    scale: float = 1.0


def curves(frame: str, include_legacy: bool = True):
    if frame not in ("cm", "lab"):
        raise ValueError("frame must be 'cm' or 'lab'")
    suffix = "CM" if frame == "cm" else "Lab"
    out = [Curve("reco", f"hRecoInclusiveJetPtEta{suffix}", "black", "o"),
           Curve("gen", f"hGenInclusiveJetPtEta{suffix}", "tab:blue", "s"),
           Curve(r"gen $\otimes$ (JES, JER)", f"hGenInclusiveJetSmearedJesPtEta{suffix}", "tab:red", "^")]
    if include_legacy and frame == "lab":
        out.append(Curve(r"gen $\otimes$ JER($\eta$), no JES (legacy)", "hGenInclusiveJetDefExtraPtEtaFlipped",
                         "tab:green", "v", transposed=True, scale=0.1))
    return out


def load(path, curve_list):
    """Detached TH2 (pT, eta) per curve label."""
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise OSError(f"Cannot open {path}")
    out = {}
    try:
        for curve in curve_list:
            hist = f.Get(curve.key)
            if not hist:
                raise KeyError(f"{path}: missing {curve.key} (reprocess with the current producer?)")
            if curve.transposed:
                hist = _transpose(hist, f"{curve.key}_T")
            else:
                hist = hist.Clone(f"{curve.key}_clone")
            hist.SetDirectory(0)
            if curve.scale != 1.0:
                hist.Scale(curve.scale)
            out[curve.label] = hist
    finally:
        f.Close()
    return out


def _edges(axis):
    return array("d", [axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)])


def _transpose(hist, name):
    out = ROOT.TH2D(name, hist.GetTitle(), hist.GetNbinsY(), _edges(hist.GetYaxis()),
                    hist.GetNbinsX(), _edges(hist.GetXaxis()))
    out.SetDirectory(0)
    out.Sumw2()
    for i in range(hist.GetNbinsX() + 2):
        for j in range(hist.GetNbinsY() + 2):
            out.SetBinContent(j, i, hist.GetBinContent(i, j))
            out.SetBinError(j, i, hist.GetBinError(i, j))
    out.SetEntries(hist.GetEntries())
    return out


def _bin_range(axis, low, high):
    """Half-open [low, high) as inclusive bin indices; low and high must be bin edges."""
    first, last = axis.FindBin(low + EPS), axis.FindBin(high - EPS)
    if abs(axis.GetBinLowEdge(first) - low) > 1e-6 or abs(axis.GetBinUpEdge(last) - high) > 1e-6:
        raise ValueError(f"[{low}, {high}) does not coincide with bin edges of {axis.GetName()}")
    return first, last


def pt_spectrum(hist, eta_range, name):
    """dN/dpT/deta in the eta range (per unit eta, per GeV)."""
    first, last = _bin_range(hist.GetYaxis(), *eta_range)
    proj = hist.ProjectionX(name, first, last, "e")
    proj.SetDirectory(0)
    proj.Scale(1.0 / (eta_range[1] - eta_range[0]), "width")
    return proj


def eta_distribution(hist, pt_range, name, rebin=1):
    """dN/deta/dpT in the pT range."""
    first, last = _bin_range(hist.GetXaxis(), *pt_range)
    proj = hist.ProjectionY(name, first, last, "e")
    proj.SetDirectory(0)
    if rebin > 1:
        proj.Rebin(rebin)
    proj.Scale(1.0 / (pt_range[1] - pt_range[0]), "width")
    return proj


def fb_ratio(hist, pt_range, name, rebin=1):
    """N(+|eta|)/N(-|eta|) in the pT range (forward = positive eta of the chosen frame)."""
    first, last = _bin_range(hist.GetXaxis(), *pt_range)
    proj = hist.ProjectionY(f"{name}_eta", first, last, "e")
    proj.SetDirectory(0)
    forward, backward = fold_eta_histogram(proj, name=name)
    if rebin > 1:
        forward.Rebin(rebin)
        backward.Rebin(rebin)
    return forward_backward_ratio(forward, backward, name=name)


def arrays(hist):
    n = hist.GetNbinsX()
    edges = np.array([hist.GetXaxis().GetBinLowEdge(i) for i in range(1, n + 2)])
    values = np.array([hist.GetBinContent(i) for i in range(1, n + 1)])
    errors = np.array([hist.GetBinError(i) for i in range(1, n + 1)])
    return edges, values, errors


def ratio_arrays(numerator, denominator):
    _, num, num_err = arrays(numerator)
    edges, den, den_err = arrays(denominator)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where((num > 0) & (den > 0), num / den, np.nan)
        err = ratio * np.sqrt((num_err / num) ** 2 + (den_err / den) ** 2)
    return edges, ratio, err


# ------------------------------------------------------------------------------- plotting
def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use("CMS")
    return plt, hep


def plot_overlay_ratio(hists: dict, curve_list, *, xlabel, ylabel, logy, xlim, ratio_ylim, text, path,
                       right_label, logx=False, save_png=False):
    """Overlay (top) and ratio to reco (bottom)."""
    plt, hep = _plt()
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=(3, 1.4)))
    reco = hists["reco"]
    for curve in curve_list:
        edges, values, errors = arrays(hists[curve.label])
        centres = 0.5 * (edges[1:] + edges[:-1])
        ok = values > 0
        ax.errorbar(centres[ok], values[ok], errors[ok], xerr=0.5 * np.diff(edges)[ok], fmt=curve.marker,
                    color=curve.color, ms=4, lw=1, label=curve.label)
        if curve.label != "reco":
            e, r, re = ratio_arrays(hists[curve.label], reco)
            c = 0.5 * (e[1:] + e[:-1])
            rax.errorbar(c, r, re, xerr=0.5 * np.diff(e), fmt=curve.marker, color=curve.color, ms=4, lw=1)
    rax.axhline(1.0, color="k", lw=0.8)
    for y in (0.9, 1.1):
        rax.axhline(y, color="0.6", lw=0.6, ls=":")
    if logy:
        ax.set_yscale("log")
    if logx:
        ax.set_xscale("log")
    ax.set_xlim(*xlim)
    rax.set_ylim(*ratio_ylim)
    ax.set_ylabel(ylabel)
    rax.set_ylabel("ratio to reco", fontsize=18)
    rax.set_xlabel(xlabel)
    ax.legend(fontsize=14, loc="best")
    ax.text(0.04, 0.05 if not logy else 0.05, text, transform=ax.transAxes, fontsize=15, va="bottom")
    hep.cms.label("", data=False, ax=ax, rlabel=right_label, fontsize=17)
    fig.tight_layout()
    return _save(fig, path, save_png)


def plot_fb(ratios: dict, curve_list, *, xlabel, text, path, right_label, ylim=None, xmax=None, save_png=False):
    """F/B overlay (top) and ratio to reco F/B (bottom)."""
    plt, hep = _plt()
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=(3, 1.4)))
    for curve in curve_list:
        edges, values, errors = arrays(ratios[curve.label])
        centres = 0.5 * (edges[1:] + edges[:-1])
        ok = values > 0
        ax.errorbar(centres[ok], values[ok], errors[ok], xerr=0.5 * np.diff(edges)[ok], fmt=curve.marker,
                    color=curve.color, ms=4, lw=1, label=curve.label)
        if curve.label != "reco":
            e, r, re = ratio_arrays(ratios[curve.label], ratios["reco"])
            rax.errorbar(0.5 * (e[1:] + e[:-1]), r, re, xerr=0.5 * np.diff(e), fmt=curve.marker, color=curve.color,
                         ms=4, lw=1)
    rax.axhline(1.0, color="k", lw=0.8)
    if ylim:
        ax.set_ylim(*ylim)
    rax.set_ylim(0.8, 1.2)
    if xmax is not None:
        ax.set_xlim(0., xmax)
    ax.set_ylabel("forward / backward")
    rax.set_ylabel("ratio to reco", fontsize=18)
    rax.set_xlabel(xlabel)
    ax.legend(fontsize=14)
    ax.text(0.04, 0.05, text, transform=ax.transAxes, fontsize=15)
    hep.cms.label("", data=False, ax=ax, rlabel=right_label, fontsize=17)
    fig.tight_layout()
    return _save(fig, path, save_png)


def _save(fig, path, save_png):
    import matplotlib.pyplot as plt
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path.with_suffix(".pdf"))
    if save_png:
        fig.savefig(path.with_suffix(".png"), dpi=80)
    plt.close(fig)
    return path.with_suffix(".pdf")
