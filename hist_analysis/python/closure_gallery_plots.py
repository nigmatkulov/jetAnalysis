"""Figures of the closure gallery in the style of ``02_mc_data_vz_reweighting.ipynb``.

User request (2026-12-10): "Make sure plotting style is similar to the one 02_mc_data_vz_reweighting.ipynb makes".
That notebook describes every figure once as panels of drawable items (``vz_reweighting_plots.Figure`` / ``Panel`` /
``Item``) and renders it with ROOT (``draw_root``: 800x800 canvas, main pad + ratio pad, ``root_style`` fonts and
margins, CMS header from ``plot_labels``) and, optionally, with native mplhep (``draw_mplhep``, saved under
``mplhep/``). The same renderer is used here for the per-interval eta_CM distributions; response matrices, k scans and
summaries use the same ``root_style`` canvas, pad, axis, legend and header helpers.

Values shown are those of ``closure_gallery.StepResult`` (MC cross-section scale), divided by the eta bin width.
"""

from __future__ import annotations

from array import array
from pathlib import Path
from uuid import uuid4

import numpy as np
import ROOT

from hist_analysis.python import closure_gallery as CG
from hist_analysis.python import vz_reweighting_plots as vzp
from hist_analysis.python.plot_labels import CMS_SIMULATION_HEADER
from hist_analysis.python.root_style import (
    DEFAULT_PLOT_STYLE, draw_cms_header, draw_text_block, save_canvas, set_2d_style, set_legend_style,
    set_palette_style, style_single_panel_axes,
)

# (ROOT colour, ROOT marker), as PLOT_STYLES in the v_z notebook
PLOT_STYLES = {
    "gen": (ROOT.kBlack, 20),
    "unfolded": (ROOT.kRed, 21),
    "reco": (ROOT.kBlue, 22),
    "folded": (ROOT.kMagenta, 26),
    "prior": (ROOT.kGreen + 2, 24),
}
# one style per iteration in the iteration overlays (k = 1, 3, k_case, 10, 30)
ITERATION_STYLES = vzp.styles_from_config({0: (ROOT.kRed, 21), 1: (ROOT.kBlue, 22), 2: (ROOT.kMagenta + 1, 33),
                                           3: (ROOT.kOrange + 7, 23), 4: (ROOT.kCyan + 2, 34)})
STYLES = vzp.styles_from_config(PLOT_STYLES)
# k-scan / summary curves: one (colour, marker) per case; Pb-going filled, p-going open (vzp.open_style)
CASE_STYLES = vzp.styles_from_config({"B_CR": (ROOT.kRed, 21), "B_G4": (ROOT.kBlue, 22),
                                      "fiducial": (ROOT.kOrange + 7, 20)})
ORIENTATION_LABEL = {"Pbgoing": "Pb-going", "pgoing": "p-going"}
CASE_LABEL = {"B_CR": "extended B_{CR}", "B_G4": "extended B_{G4}", "fiducial": "fiducial"}
STEP_LABEL = {"data": "data",
              "technical": "technical closure", "split": "split-sample closure",
              "regularization": "CP5 regularization (model form)",
              "regularization_pairwise": "CP5 regularization (pair by pair)"}
X_TITLE = "#eta_{CM}^{dijet}"
ENGINE_LABEL = {"roounfold": "RooUnfoldBayes", "numpy": "numpy D'Agostini"}
# y-axis unit of the eta_CM distributions (user 2026-12-10: no unit for now; set e.g. "nb" after a renormalisation)
Y_UNIT = ""


def dist_title(base="dN/d#eta_{CM}"):
    return base + (f" ({Y_UNIT})" if Y_UNIT else "")
RATIO_RANGE = (0.8, 1.2)
MC_HEADER_RIGHT = "pPb (8.16 TeV)"         # MC: no luminosity (PPB_HEADER_RIGHT carries the data luminosity)
# CMS header of every figure; a data notebook sets e.g. CMS_PRELIMINARY_HEADER and plot_labels.PPB_HEADER_RIGHT
HEADER_LEFT = CMS_SIMULATION_HEADER
HEADER_RIGHT = MC_HEADER_RIGHT
HEADER_RIGHT_MPLHEP = MC_HEADER_RIGHT


def _th1(name, edges, values, errors=None):
    """TH1D of per-bin values. Bins without an error get a negligible one (1e-9 relative): ROOT draws a histogram
    whose errors are all zero as a line even with "E1 X0", and the v_z renderer expects markers."""
    h = ROOT.TH1D(f"{name}_{uuid4().hex[:6]}", "", len(edges) - 1, array("d", np.asarray(edges, float)))
    h.SetDirectory(0)
    h.Sumw2()
    for i, v in enumerate(values):
        if np.isfinite(v) and v != 0:
            e = errors[i] if errors is not None and np.isfinite(errors[i]) else 0.0
            h.SetBinContent(i + 1, float(v))
            h.SetBinError(i + 1, max(float(e), 1e-9 * abs(float(v))))
    return h


def _ratio(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.divide(a, b, out=np.zeros_like(a), where=b > 0)


def _full_eta(values, cells, kept, n_eta):
    """Values of the kept cells of one interval on the full eta grid (0 where a cell is not kept)."""
    out = np.zeros(n_eta)
    out[np.asarray(kept)[cells] % n_eta] = values
    return out


def interval_figure(res: CG.StepResult, iv, cells, eta_edges, name):
    """vzp.Figure of one interval: gen, unfolded, reco, forward-folded (per unit eta); ratios unfolded/gen and
    folded/reco (reco and gen are on different axes: gen eta for gen/unfolded, reco eta for reco/folded)."""
    cells = np.asarray(cells)
    e = np.asarray(eta_edges, float)
    w = np.diff(e)
    n = res.n_eta
    rep = res.row_kind == "reported"
    fold = res.folded[rep]
    g = lambda v: _full_eta(v[cells], cells, res.kept, n) / w
    t, u, r, f = g(res.t), g(res.u), g(res.reco), g(fold)
    te, re_ = g(res.t_err), g(res.reco_err)
    # unfolded / folded errors: RooUnfold-propagated data-like statistical errors (None with the numpy engine)
    ue = g(res.u_err) if res.u_err is not None else None
    fe = g(res.folded_err[rep]) if res.folded_err is not None else None
    pos = np.concatenate([x[x > 0] for x in (t, u, r, f)])
    yr = (0.3 * pos.min(), 30.0 * pos.max()) if pos.size else None
    data = res.step == "data"
    hist = {k: _th1(f"{name}_{k}", e, v, err) for k, v, err in
            (("gen", t, te, ), ("unfolded", u, ue), ("reco", r, re_), ("folded", f, fe))}
    # ratio errors: unfolded (data-like stat) and gen (MC stat) in quadrature; folded/reco: folded error / reco
    zero = np.zeros_like(u)
    ru = _th1(f"{name}_ru", e, _ratio(u, t), _ratio(u, t) * np.sqrt(_ratio(ue if ue is not None else zero, u) ** 2
                                                                   + _ratio(te, t) ** 2))
    rf = _th1(f"{name}_rf", e, _ratio(f, r), _ratio(fe, r) if fe is not None else None)
    text = [f"{iv} GeV p_{{T}}^{{ave}}", f"{CASE_LABEL[res.case]}, {ORIENTATION_LABEL[res.orientation]}",
            f"{STEP_LABEL[res.step]}, k = {res.k}, {ENGINE_LABEL.get(res.engine, res.engine)}"]
    top = vzp.Panel([vzp.Item("hist", hist["gen"], "MC gen (prior)" if data else "gen", STYLES["prior" if data else "gen"]),
                     vzp.Item("hist", hist["unfolded"], "unfolded data" if data else "unfolded", STYLES["unfolded"]),
                     vzp.Item("hist", hist["reco"], "data reco" if data else "reco", STYLES["reco"]),
                     vzp.Item("hist", hist["folded"], "forward-folded", STYLES["folded"])],
                    dist_title(), yr, log_y=True, text=text, legend_bounds=(0.62, 0.62, 0.93, 0.88))
    bot = vzp.Panel([vzp.Item("hist", ru, "unfolded/MC gen" if data else "unfolded/gen", STYLES["unfolded"]),
                     vzp.Item("hist", rf, "folded/data" if data else "folded/reco", STYLES["folded"]),
                     vzp.Item("hline", value=1.0)],
                    "Ratio", RATIO_RANGE, legend=True, legend_bounds=(0.22, 0.75, 0.70, 0.95), legend_columns=2)
    return vzp.Figure([top, bot], X_TITLE, (e[0], e[-1]), name)


def index_figure(y, folded, labels_text, name, x_title, ratio_range=(0.9, 1.1)):
    """Reco rows (40-50 block or control-region rows) vs forward-folded on an index axis."""
    edges = np.arange(len(y) + 1) - 0.5
    hy = _th1(f"{name}_y", edges, y, np.zeros(len(y)))
    hf = _th1(f"{name}_f", edges, folded, None)
    pos = np.concatenate([np.asarray(y)[np.asarray(y) > 0], np.asarray(folded)[np.asarray(folded) > 0]])
    top = vzp.Panel([vzp.Item("hist", hy, "reco", STYLES["reco"]),
                     vzp.Item("hist", hf, "forward-folded reco", STYLES["folded"])],
                    dist_title("Entries"), (0.3 * pos.min(), 30 * pos.max()) if pos.size else None, log_y=True,
                    text=labels_text, legend_bounds=(0.62, 0.72, 0.93, 0.88))
    bot = vzp.Panel([vzp.Item("hist", _th1(f"{name}_r", edges, _ratio(folded, y), None), None, STYLES["folded"]),
                     vzp.Item("hline", value=1.0)], "folded/reco", ratio_range, legend=False)
    return vzp.Figure([top, bot], x_title, (edges[0], edges[-1]), name)


def _interval_arrays(res, cells, eta_edges, *values):
    e = np.asarray(eta_edges, float)
    w = np.diff(e)
    return [_full_eta(np.asarray(v)[cells], cells, res.kept, res.n_eta) / w for v in values]


def _context(res, iv, extra=None):
    return [f"{iv} GeV p_{{T}}^{{ave}}", f"{CASE_LABEL[res.case]}, {ORIENTATION_LABEL[res.orientation]}",
            extra or f"{STEP_LABEL[res.step]}, k = {res.k}"]


def _yrange(*arrays):
    pos = np.concatenate([a[a > 0] for a in arrays])
    return (0.3 * pos.min(), 30.0 * pos.max()) if pos.size else None


def fb_figure(res: CG.StepResult, iv, cells, eta_edges, name):
    """Forward/backward ratio vs |eta_CM| (forward = eta_CM > 0, ``closure_step3.fb_pairs``) of gen, unfolded and
    reco; lower panel: (F/B unfolded) / (F/B gen) and (F/B reco) / (F/B gen)."""
    from hist_analysis.python import closure_step3 as S3
    cells = np.asarray(cells)
    pairs = S3.fb_pairs(res, cells)
    if not pairs:
        return None
    e = np.asarray(eta_edges, float)
    fwd = [int(res.kept[i] % res.n_eta) for i, _ in pairs]
    edges = np.array([e[j] for j in fwd] + [e[fwd[-1] + 1]])
    if not np.allclose(np.diff(edges), np.diff(e)[fwd]):
        edges = np.arange(len(fwd) + 1, dtype=float)              # non-contiguous forward bins: index axis
    g, ge = CG.fb_ratio(res.t, res.t_err, pairs)
    u, ue = CG.fb_ratio(res.u, res.u_err, pairs)       # unfolded errors treated as independent (F/B correlations ignored)
    r, re_ = CG.fb_ratio(res.reco, res.reco_err, pairs)
    data = res.step == "data"
    top = vzp.Panel([vzp.Item("hist", _th1(f"{name}_g", edges, g, ge), "MC gen" if data else "gen", STYLES["gen"]),
                     vzp.Item("hist", _th1(f"{name}_u", edges, u, ue), "unfolded", STYLES["unfolded"]),
                     vzp.Item("hist", _th1(f"{name}_r", edges, r, re_), "data reco" if data else "reco", STYLES["reco"]),
                     vzp.Item("hline", value=1.0)],
                    "F/B ratio", (0.5, 1.6), text=_context(res, iv), legend_bounds=(0.62, 0.70, 0.93, 0.88))
    bot = vzp.Panel([vzp.Item("hist", _th1(f"{name}_ug", edges, _ratio(u, g), _ratio(u, g) * _ratio(ge, g)),
                              "unfolded/gen", STYLES["unfolded"]),
                     vzp.Item("hist", _th1(f"{name}_rg", edges, _ratio(r, g), None), "reco/gen", STYLES["reco"]),
                     vzp.Item("hline", value=1.0)], "Ratio to gen", RATIO_RANGE, legend=True,
                    legend_bounds=(0.22, 0.75, 0.70, 0.95), legend_columns=2)
    if data:                                              # data: ratios to MC gen are physics, not closure
        bot.y_title = "Ratio to MC gen"
    return vzp.Figure([top, bot], "|#eta_{CM}^{dijet}|", (edges[0], edges[-1]), name)


def iteration_figure(res: CG.StepResult, iv, cells, eta_edges, k, name):
    """Regularization at one k: original gen (prior, training MC), toy truth (CP5 gen, before folding), pseudo reco
    (folded toy) and unfolded pseudo reco; lower panel: unfolded / toy truth and original gen / toy truth."""
    cells = np.asarray(cells)
    u, uerr, _, _ = res.at(k)
    pr, t, y, uk, te = _interval_arrays(res, cells, eta_edges, res.prior, res.t, res.reco, u, res.t_err)
    (ue,) = _interval_arrays(res, cells, eta_edges, uerr) if uerr is not None else (None,)
    e = np.asarray(eta_edges, float)
    top = vzp.Panel([vzp.Item("hist", _th1(f"{name}_p", e, pr, None), "gen (embedding) = prior", STYLES["prior"]),
                     vzp.Item("hist", _th1(f"{name}_t", e, t, te), "toy truth t' (CP5 rew.)", STYLES["gen"]),
                     vzp.Item("hist", _th1(f"{name}_y", e, y, None), "pseudo reco (folded toy)", STYLES["reco"]),
                     vzp.Item("hist", _th1(f"{name}_u", e, uk, ue), f"unfolded, k = {k}", STYLES["unfolded"])],
                    dist_title(), _yrange(pr, t, y, uk), log_y=True,
                    text=_context(res, iv, f"{STEP_LABEL[res.step]}, k = {k}"), legend_bounds=(0.60, 0.62, 0.93, 0.88))
    bot = vzp.Panel([vzp.Item("hist", _th1(f"{name}_ut", e, _ratio(uk, t), _ratio(uk, t) * np.sqrt(
                                  _ratio(te, t) ** 2 + (_ratio(ue, uk) ** 2 if ue is not None else 0))),
                              "unfolded/toy", STYLES["unfolded"]),
                     vzp.Item("hist", _th1(f"{name}_pt", e, _ratio(pr, t), None), "prior/toy", STYLES["prior"]),
                     vzp.Item("hline", value=1.0)], "Ratio to toy", RATIO_RANGE, legend=True,
                    legend_bounds=(0.22, 0.75, 0.70, 0.95), legend_columns=2)
    return vzp.Figure([top, bot], X_TITLE, (e[0], e[-1]), name)


def prior_iterations_figure(res: CG.StepResult, iv, cells, eta_edges, ks, name, *, reference="prior"):
    """Prior (or toy truth) and the unfolded result at several k; lower panel: unfolded / reference."""
    cells = np.asarray(cells)
    e = np.asarray(eta_edges, float)
    ref_v = res.prior if reference == "prior" else res.t
    (ref,) = _interval_arrays(res, cells, eta_edges, ref_v)
    items = [vzp.Item("hist", _th1(f"{name}_ref", e, ref, None), "prior" if reference == "prior" else "toy truth",
                      STYLES["prior"] if reference == "prior" else STYLES["gen"])]
    ritems, arrays = [], [ref]
    for n, k in enumerate(ks):
        u, uerr, _, _ = res.at(k)
        (uk,) = _interval_arrays(res, cells, eta_edges, u)
        (ue,) = _interval_arrays(res, cells, eta_edges, uerr) if uerr is not None else (None,)
        arrays.append(uk)
        st = ITERATION_STYLES[n % len(ITERATION_STYLES)]
        lab = f"unfolded, k = {k}" + (" (chosen)" if k == res.k else "")
        items.append(vzp.Item("hist", _th1(f"{name}_u{k}", e, uk, ue), lab, st))
        ritems.append(vzp.Item("hist", _th1(f"{name}_r{k}", e, _ratio(uk, ref), _ratio(ue, ref) if ue is not None
                                            else None), None, st))
    top = vzp.Panel(items, dist_title(), _yrange(*arrays), log_y=True,
                    text=_context(res, iv, STEP_LABEL[res.step]), legend_bounds=(0.60, 0.58, 0.93, 0.88))
    bot = vzp.Panel(ritems + [vzp.Item("hline", value=1.0)],
                    "unfolded/" + ("prior" if reference == "prior" else "toy"), RATIO_RANGE, legend=False)
    return vzp.Figure([top, bot], X_TITLE, (e[0], e[-1]), name)


def gen_prior_figure(res: CG.StepResult, iv, cells, eta_edges, name):
    """Gen (toy truth of the step) vs prior (training gen of the response); lower panel gen / prior."""
    cells = np.asarray(cells)
    e = np.asarray(eta_edges, float)
    pr, t, te = _interval_arrays(res, cells, eta_edges, res.prior, res.t, res.t_err)
    gen_lab = "gen t' (CP5-reweighted)" if res.step.startswith("regularization") else "gen"
    # fiducial prior: matched truth / efficiency = inclusive training truth
    top = vzp.Panel([vzp.Item("hist", _th1(f"{name}_p", e, pr, None), "prior (embedding gen" + (", matched/eff." if res.case == "fiducial" else "") + ")",
                              STYLES["prior"]),
                     vzp.Item("hist", _th1(f"{name}_t", e, t, te), gen_lab, STYLES["gen"])],
                    dist_title(), _yrange(pr, t), log_y=True, text=_context(res, iv, STEP_LABEL[res.step]),
                    legend_bounds=(0.60, 0.76, 0.93, 0.88))
    bot = vzp.Panel([vzp.Item("hist", _th1(f"{name}_r", e, _ratio(t, pr), _ratio(t, pr) * _ratio(te, t)), None,
                              STYLES["gen"]), vzp.Item("hline", value=1.0)], "gen/prior", (0.7, 1.3), legend=False)
    return vzp.Figure([top, bot], X_TITLE, (e[0], e[-1]), name)


def overlay_figure(curves, ref, kept, n_eta, cells, eta_edges, name, *, text, ratio_title=None,
                   ratio_range=RATIO_RANGE):
    """Generic per-interval overlay: ``curves`` = list of (label, values on kept cells, errors or None, style key or
    vzp style); lower panel: every curve / the curve labelled ``ref``."""
    cells = np.asarray(cells)
    e = np.asarray(eta_edges, float)
    w = np.diff(e)
    arr = lambda v: _full_eta(np.asarray(v)[cells], cells, kept, n_eta) / w
    vals = {lab: (arr(v), None if er is None else arr(er), st) for lab, v, er, st in curves}
    rv = vals[ref][0]
    sty = lambda st: STYLES[st] if isinstance(st, str) else st
    top = vzp.Panel([vzp.Item("hist", _th1(f"{name}_{i}", e, v, er), lab, sty(st))
                     for i, (lab, (v, er, st)) in enumerate(vals.items())],
                    dist_title(), _yrange(*[v for v, _, _ in vals.values()]), log_y=True, text=text,
                    legend_bounds=(0.60, 0.62, 0.93, 0.88))
    bot = vzp.Panel([vzp.Item("hist", _th1(f"{name}_r{i}", e, _ratio(v, rv), None if er is None else _ratio(er, rv)),
                              None, sty(st)) for i, (lab, (v, er, st)) in enumerate(vals.items()) if lab != ref]
                    + [vzp.Item("hline", value=1.0)], ratio_title or f"ratio to {ref}", ratio_range, legend=False)
    return vzp.Figure([top, bot], X_TITLE, (e[0], e[-1]), name)


def _family(res, intervals, eta_edges, path, make, *, mplhep, save_png):
    """One PDF per interval from ``make(iv, cells, name)`` plus the booklet ``path/all_intervals.pdf``."""
    path = Path(path)
    book = Booklet(path / "all_intervals")
    for iv, cells in intervals.items():
        fig = make(iv, np.asarray(cells), f"{res.case}_{res.orientation}_{res.step}_{path.name}_{iv}")
        if fig is not None:
            book.add(render(fig, path / iv.replace("-", "_"), mplhep=mplhep, save_png=save_png))
    book.close()


def plot_extras(res: CG.StepResult, intervals: dict, eta_edges, path, *, iterations=(1, 3, 10, 30), mplhep=True,
                save_png=False):
    """F/B ratios (every step); for the regularization steps also gen vs prior, the overlays at every k of
    ``iterations`` (+ the chosen k) and prior / toy truth vs the unfolded iterations."""
    path = Path(path)
    kw = dict(mplhep=mplhep, save_png=save_png)
    _family(res, intervals, eta_edges, path / "fb_ratio",
            lambda iv, c, n: fb_figure(res, iv, c, eta_edges, n), **kw)
    ks = sorted(set(int(k) for k in iterations) | {res.k})
    if res.step == "data":
        _family(res, intervals, eta_edges, path / "prior_vs_iterations",
                lambda iv, c, n: prior_iterations_figure(res, iv, c, eta_edges, ks, n), **kw)
        return
    if not res.step.startswith("regularization"):
        return
    _family(res, intervals, eta_edges, path / "gen_vs_prior", lambda iv, c, n: gen_prior_figure(res, iv, c, eta_edges, n),
            **kw)
    for k in ks:
        _family(res, intervals, eta_edges, path / "iterations" / f"k{k}",
                lambda iv, c, n, k=k: iteration_figure(res, iv, c, eta_edges, k, n), **kw)
    _family(res, intervals, eta_edges, path / "prior_vs_iterations",
            lambda iv, c, n: prior_iterations_figure(res, iv, c, eta_edges, ks, n), **kw)
    _family(res, intervals, eta_edges, path / "toy_vs_iterations",
            lambda iv, c, n: prior_iterations_figure(res, iv, c, eta_edges, ks, n, reference="toy"), **kw)


def plot_chi2(df, path, *, k_case, intervals=("50-60", "60-70", "70-80", "120-130", "300-500"), save_png=False):
    """chi2/ndf vs k for the regularization steps, one figure per case x orientation x step and metric: shape chi2
    with the Hartlap-corrected toy covariance (``closure_split.interval_metrics``, primary) and the diagonal chi2
    (secondary); one curve per interval."""
    for (case, o, st), d in df.groupby(["case", "orientation", "step"], sort=False):
        for metric, title in (("chi2_ndf", "shape #chi^{2}/ndf (toy covariance, Hartlap)"),
                              ("chi2_ndf_diagonal", "#chi^{2}/ndf (diagonal, toy variance)")):
            curves = {}
            for n, iv in enumerate(intervals):
                g = d[d.interval == iv]
                if g.empty:
                    continue
                curves[f"{iv} GeV (ndf {int(g.ndf.iloc[0])})"] = (g.k.values, g[metric].values,
                                                                  ITERATION_STYLES[n % len(ITERATION_STYLES)], 1)
            plot_curves(curves, Path(path) / f"{metric}_vs_k_{case}_{o}_{st}", x_title="iterations k", y_title=title,
                        logx=True, text=[f"{CASE_LABEL[case]}, {ORIENTATION_LABEL[o]}, CP5 "
                                        f"{'pair-by-pair' if 'pairwise' in st else 'model form'}, k_{{chosen}} = {k_case[case]}"], save_png=save_png)


def render(fig, path: Path, *, mplhep=True, save_png=False, cms_left=None):
    """ROOT canvas (``path``) and the native mplhep mirror (``path.parent / 'mplhep' / path.name``), as the v_z
    notebook's ``render``. Returns the ROOT canvas."""
    path = Path(path).with_suffix(".pdf")
    cms_left = cms_left or HEADER_LEFT
    canvas = vzp.draw_root(fig, path, cms_left=cms_left, cms_right=HEADER_RIGHT, save_png=save_png)
    if mplhep:
        import matplotlib.pyplot as plt
        f = vzp.draw_mplhep(fig, path.parent / "mplhep" / path.name, cms_left=cms_left,
                            cms_right=HEADER_RIGHT_MPLHEP, save_png=save_png)
        plt.close(f)
    return canvas


class Booklet:
    """Multi-page PDF of ROOT canvases (one interval per page), like a compilation."""

    def __init__(self, path):
        self.path = str(Path(path).with_suffix(".pdf"))
        Path(self.path).parent.mkdir(parents=True, exist_ok=True)
        self.n = 0

    def add(self, canvas):
        canvas.Print(self.path + ("(" if self.n == 0 else ""), "pdf")
        self.n += 1

    def close(self):
        if self.n:
            c = ROOT.TCanvas(f"c_end_{uuid4().hex[:6]}", "", 10, 10)
            c.Print(self.path + "]", "pdf")


def plot_step(res: CG.StepResult, intervals: dict, eta_edges, path, *, mplhep=True, save_png=False):
    """Per-interval figures (``<interval>.pdf``), ``all_intervals.pdf`` (one page per interval), reco 40-50 rows,
    control-region rows (B_CR), free columns (extended)."""
    path = Path(path)
    book = Booklet(path / "all_intervals")
    tag = f"{res.case}_{res.orientation}_{res.step}"
    for iv, cells in intervals.items():
        c = render(interval_figure(res, iv, cells, eta_edges, f"{tag}_{iv}"), path / iv.replace("-", "_"),
                   mplhep=mplhep, save_png=save_png)
        book.add(c)
    lb = res.low_block()
    text = [f"{CASE_LABEL[res.case]}, {ORIENTATION_LABEL[res.orientation]}", f"{STEP_LABEL[res.step]}, k = {res.k}"]
    if lb is not None:
        book.add(render(index_figure(lb[0], lb[1], ["reco 40-50 GeV rows", *text], f"{tag}_low",
                                     "reco #eta_{CM} bin (40-50 GeV block)"), path / "reco_40_50", mplhep=mplhep,
                        save_png=save_png))
    cr = res.row_kind == "cr"
    if cr.any():
        book.add(render(index_figure(res.y[cr], res.folded[cr], ["control-region rows", *text], f"{tag}_cr",
                                     "control-region row (region x p_{T} bin x #eta group)", (0.8, 1.2)),
                        path / "control_region_rows", mplhep=mplhep, save_png=save_png))
    if res.free:
        book.add(plot_free_columns(res, path / "free_columns", save_png=save_png))
    book.close()


def _canvas(name, *, logx=False, logy=False, right_margin=None, left_margin=0.15):
    s = DEFAULT_PLOT_STYLE
    c = ROOT.TCanvas(f"c_{name}_{uuid4().hex[:6]}", name, s.canvas_width, s.canvas_height)
    c.SetLeftMargin(left_margin)
    c.SetBottomMargin(s.single_panel_bottom_margin)
    c.SetRightMargin(s.right_margin if right_margin is None else right_margin)
    c.SetTopMargin(s.top_margin)
    c.SetLogx(logx)
    c.SetLogy(logy)
    return c


def plot_free_columns(res: CG.StepResult, path, *, save_png=False):
    """Unfolded / true of the non-reported free columns (labels on the x axis)."""
    lab = [f[0] for f in res.free]
    r = _ratio([f[2] for f in res.free], [f[3] for f in res.free])
    h = ROOT.TH1D(f"h_free_{uuid4().hex[:6]}", "", len(lab), 0, len(lab))
    h.SetDirectory(0)
    for i, (l, v) in enumerate(zip(lab, r)):
        h.SetBinContent(i + 1, v)
        h.SetBinError(i + 1, 0)
        h.GetXaxis().SetBinLabel(i + 1, l.replace("fid4050", "40-50").replace("fail4050", "40-50 fail"))
    c = _canvas("free", left_margin=0.15)
    c.SetBottomMargin(0.35)
    style_single_panel_axes(h)
    h.GetXaxis().SetLabelSize(0.022)
    h.GetXaxis().LabelsOption("v")
    h.GetYaxis().SetTitle("unfolded / true (free columns)")
    h.SetMarkerStyle(21)
    h.SetMarkerColor(ROOT.kRed)
    h.SetLineColor(ROOT.kRed)
    h.SetMinimum(0.5)
    h.SetMaximum(1.5)
    h.Draw("P")
    line = ROOT.TLine(0, 1, len(lab), 1)
    line.SetLineStyle(2)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()
    keep = [h, line, *draw_text_block(c, [f"{CASE_LABEL[res.case]}, {ORIENTATION_LABEL[res.orientation]}",
                                          f"{STEP_LABEL[res.step]}, k = {res.k}"], x=0.2, y=0.86, text_size=0.03)]
    keep += draw_cms_header(c, HEADER_LEFT, HEADER_RIGHT)
    c._keep = keep
    save_canvas(c, Path(path).with_suffix(".pdf"), save_png=save_png)
    return c


def plot_curves(curves, path, *, x_title, y_title, logx=False, logy=True, text=(), x_labels=None, save_png=False):
    """TGraphs on one frame: ``curves[label] = (x, y, CurveStyle, line_style)``."""
    c = _canvas("curves", logx=logx, logy=logy)
    if x_labels is not None:
        c.SetBottomMargin(0.27)
    xs = np.concatenate([np.asarray(v[0], float) for v in curves.values()])
    ys = np.concatenate([np.asarray(v[1], float) for v in curves.values()])
    ys = ys[np.isfinite(ys) & (ys > 0)] if logy else ys[np.isfinite(ys)]
    lo, hi = (0.5 * ys.min(), 30 * ys.max()) if logy else (0, 1.4 * ys.max())
    frame = c.DrawFrame(xs.min() * (0.8 if logx else 1) - (0 if logx else 0.5), lo,
                        xs.max() * (1.25 if logx else 1) + (0 if logx else 0.5), hi)
    style_single_panel_axes(frame)
    frame.GetXaxis().SetTitle(x_title)
    frame.GetYaxis().SetTitle(y_title)
    if x_labels is not None:
        frame.GetXaxis().SetLabelSize(0)
        frame.GetXaxis().SetTitleOffset(2.6)
    leg = ROOT.TLegend(0.45, 0.62, 0.93, 0.88)
    set_legend_style(leg)
    leg.SetTextSize(0.025)
    if text:
        leg.SetHeader(" / ".join(text))
    keep = [frame, leg]
    for lab, (x, y, st, ls) in curves.items():
        g = ROOT.TGraph(len(x), array("d", np.asarray(x, float)), array("d", np.maximum(np.asarray(y, float), 1e-16)))
        g.SetLineColor(st.root_color)
        g.SetMarkerColor(st.root_color)
        g.SetMarkerStyle(st.root_marker)
        g.SetLineStyle(ls)
        g.SetLineWidth(2)
        g.Draw("LP")
        leg.AddEntry(g, lab, "lp")
        keep.append(g)
    leg.Draw()
    if x_labels is not None:
        for i, l in enumerate(x_labels):
            t = ROOT.TLatex(i, lo / (1.6 if logy else 1), l)
            t.SetTextAngle(90)
            t.SetTextAlign(32)
            t.SetTextSize(0.022)
            t.Draw()
            keep.append(t)
    keep += draw_cms_header(c, HEADER_LEFT, HEADER_RIGHT)
    c._keep = keep
    save_canvas(c, Path(path).with_suffix(".pdf"), save_png=save_png)
    return c


def plot_scan(df, path, *, metric, y_title, k_case, save_png=False):
    """metric vs k per step: one curve per case x orientation (p-going open markers, dashed)."""
    for st in [s for s in CG.STEPS if s in set(df.step)]:
        d = df[df.step == st]
        curves = {}
        for (case, o), g in d.groupby(["case", "orientation"], sort=False):
            sty = CASE_STYLES[case] if o == "Pbgoing" else vzp.open_style(CASE_STYLES[case])
            curves[f"{CASE_LABEL[case]}, {ORIENTATION_LABEL[o]} (k = {k_case[case]})"] = (
                g.k.values, g[metric].values, sty, 1 if o == "Pbgoing" else 2)
        plot_curves(curves, Path(path) / f"{metric}_vs_k_{st}", x_title="iterations k", y_title=y_title, logx=True,
                    text=[STEP_LABEL[st]], save_png=save_png)


def plot_summary(df, path, *, metric, y_title, save_png=False):
    """metric vs pT_ave interval per step (case's own k)."""
    for st in [s for s in CG.STEPS if s in set(df.step)]:
        d = df[df.step == st]
        names = list(dict.fromkeys(d.interval))
        curves = {}
        for (case, o), g in d.groupby(["case", "orientation"], sort=False):
            g = g.set_index("interval").loc[names]
            sty = CASE_STYLES[case] if o == "Pbgoing" else vzp.open_style(CASE_STYLES[case])
            curves[f"{CASE_LABEL[case]}, {ORIENTATION_LABEL[o]}, k = {int(g.k.iloc[0])}"] = (
                np.arange(len(names)), g[metric].values, sty, 1 if o == "Pbgoing" else 2)
        c = plot_curves(curves, Path(path) / f"{metric}_{st}", x_title="p_{T}^{ave} interval (GeV)", y_title=y_title,
                        text=[STEP_LABEL[st]], x_labels=names, save_png=save_png)


def plot_matrix(m, path, *, title_lines, x_title, y_title, log=True, zmin=1e-4, z_title="P(reco | gen)",
                boundaries_x=(), boundaries_y=(), save_png=False):
    """TH2 COLZ of a matrix (rows = y, columns = x), root_style 2D axes and palette."""
    m = np.asarray(m, float)
    h = ROOT.TH2D(f"h_m_{uuid4().hex[:6]}", "", m.shape[1], -0.5, m.shape[1] - 0.5, m.shape[0], -0.5, m.shape[0] - 0.5)
    h.SetDirectory(0)
    iy, ix = np.nonzero(m > 0)
    for a, b in zip(iy, ix):
        h.SetBinContent(int(b) + 1, int(a) + 1, float(m[a, b]))
    c = _canvas("matrix", right_margin=0.16, left_margin=0.15)
    c.SetTopMargin(0.17)
    c.SetLogz(log)
    set_2d_style(h)
    for ax in (h.GetXaxis(), h.GetYaxis(), h.GetZaxis()):
        ax.SetTitleSize(0.045)
        ax.SetLabelSize(0.035)
    h.GetXaxis().SetTitle(x_title)
    h.GetYaxis().SetTitle(y_title)
    h.GetYaxis().SetTitleOffset(1.4)
    h.GetZaxis().SetTitle(z_title)
    h.GetZaxis().SetTitleOffset(1.3)
    if log:
        h.SetMinimum(zmin)
        h.SetMaximum(1.0)
    h.Draw("COLZ")
    c.Update()
    keep = [h]
    try:
        set_palette_style(h, x1=0.855, width=0.025).SetY2NDC(1 - c.GetTopMargin())
    except RuntimeError:
        pass
    for b in boundaries_x:
        ln = ROOT.TLine(b - 0.5, -0.5, b - 0.5, m.shape[0] - 0.5)
        ln.SetLineColor(ROOT.kGray + 1)
        ln.SetLineStyle(2)
        ln.Draw()
        keep.append(ln)
    for b in boundaries_y:
        ln = ROOT.TLine(-0.5, b - 0.5, m.shape[1] - 0.5, b - 0.5)
        ln.SetLineColor(ROOT.kGray + 1)
        ln.SetLineStyle(2)
        ln.Draw()
        keep.append(ln)
    keep += draw_text_block(c, list(title_lines), x=0.15, y=0.925, text_size=0.024, line_spacing=0.035)
    keep += draw_cms_header(c, HEADER_LEFT, HEADER_RIGHT)
    c._keep = keep
    save_canvas(c, Path(path).with_suffix(".pdf"), save_png=save_png)
    return c


def plot_purity_efficiency(fm, intervals, eta_edges, path, *, orientation, mplhep=True, save_png=False):
    """Purity and efficiency vs eta per interval (one page each + booklet), vz-notebook panels."""
    path = Path(path)
    book = Booklet(path / "all_intervals")
    e = np.asarray(eta_edges, float)
    st = vzp.styles_from_config({"p": (ROOT.kBlue, 22), "e": (ROOT.kRed, 21)})
    for iv, cells in intervals.items():
        cells = np.asarray(cells)
        p = _full_eta(fm.purity[cells], cells, fm.kept, fm.n_eta)
        ef = _full_eta(fm.efficiency[cells], cells, fm.kept, fm.n_eta)
        fig = vzp.Figure([vzp.Panel([vzp.Item("hist", _th1(f"p{iv}", e, p, None), "purity", st["p"]),
                                     vzp.Item("hist", _th1(f"e{iv}", e, ef, None), "efficiency", st["e"])],
                                    "Fraction", (0.0, 1.3), text=[f"{iv} GeV p_{{T}}^{{ave}}",
                                                                  f"fiducial response, {ORIENTATION_LABEL[orientation]}"],
                                    legend_bounds=(0.62, 0.76, 0.93, 0.88))],
                         X_TITLE, (e[0], e[-1]), f"pe_{orientation}_{iv}")
        book.add(render(fig, path / iv.replace("-", "_"), mplhep=mplhep, save_png=save_png))
    book.close()
