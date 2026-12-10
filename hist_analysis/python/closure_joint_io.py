"""ROOT output and split-sample MC for the joint unfolding notebook (05_unfold2D_closure_step3_joint.ipynb).

``write_results`` (user request 2026-12-10): one ROOT file per run that keeps every unfolded distribution and what is
needed to recompute bias, variance and MSE without rerunning:

    <set>/<model>/unfolded/<scenario>/k<k>     TH2D unfolded yield (x = pT_ave interval edges, y = eta_CM), MC scale
    <set>/<model>/truth/<scenario>             TH2D true yield (fit-share combination of the orientations' truths)
    <set>/<model>/variance_<kind>/k<k>         TH2D per-cell variance of the unfolded yield, kind = total (MC response
                                               replica + data toy), response, data
    <set>/<model>/shape_cov_<tag>/<interval>   TH2D covariance of the normalised eta shape of one interval at the
                                               chosen k (tag = 'k_chosen') and at the k of the total-variance MSE
                                               (tag = 'k_total'); axes = eta bin numbers of the kept cells
    <set>/<model>/samples_total, samples_data  TTree (optional, ``save_samples``): one entry per (pair, k), branch
                                               'values' with the kept cells in the order of meta.kept
    meta                                       TNamed with a JSON string: k grid, chosen k, kept cells, edges, inputs

Masked (not kept) cells stay empty. Bias = unfolded - truth; MSE per cell = bias^2 + variance. The notebook's shape
chi2 uses the inverse of shape_cov times the Hartlap factor (n_pairs - ndf - 2) / (n_pairs - 1) (closure_step3.
shape_metrics); shape covariances are stored only at the chosen k and at k_total, so the shape chi2 at another k needs
save_samples=True.

``split_family`` / ``split_region_family`` (validation 2, finding M1): two statistically independent halves of an MC
family, each scaled back to the full cross-section scale. Every weighted cell with effective count n = w^2 / w2 and
scale c = w2 / w is drawn as two independent Poisson(n / 2) halves, content 2 c Poisson(n / 2) and Sumw2 2 w2. This is a
cell-level approximation of an event-level split (it treats the entries of a cell as equal-weight events).
"""
from __future__ import annotations

import json
from array import array
from dataclasses import replace

import numpy as np

from hist_analysis.python import response_binning as RB
from hist_analysis.python import closure_region as CR


# --------------------------------------------------------------------------------------------------
# ROOT output

def _th2(ROOT, name, values, kept, n_eta, pt_edges, eta_edges, title=""):
    h = ROOT.TH2D(name, title, len(pt_edges) - 1, array("d", pt_edges), len(eta_edges) - 1, array("d", eta_edges))
    h.SetDirectory(0)
    for v, j in zip(np.asarray(values, float), kept):
        h.SetBinContent(int(j) // n_eta + 1, int(j) % n_eta + 1, float(v))
    return h


def write_results(path, *, unfolded, truth, spreads, k_grid, k_chosen, k_total, intervals, kept, n_eta, pt_edges,
                  eta_edges, meta, save_samples=False):
    """Write the run's results (layout in the module docstring).

    ``unfolded[(set, model, scenario)]``: (len(k_grid), n_kept); ``truth[(set, model, scenario)]``: (n_kept);
    ``spreads[(set, model)]``: ``closure_step3.Spread`` (n_pairs, len(k_grid), n_kept); ``k_chosen`` / ``k_total``:
    {(set, model): k}; ``intervals``: {name: positions in kept}.
    """
    import ROOT
    from hist_analysis.python import closure_step3 as S3
    kept = np.asarray(kept)
    f = ROOT.TFile.Open(str(path), "RECREATE")
    try:
        def cd(*parts):
            d = f
            for p in parts:
                d = d.GetDirectory(p) or d.mkdir(p)
            d.cd()
            return d
        th2 = lambda name, v: _th2(ROOT, name, v, kept, n_eta, pt_edges, eta_edges)
        for (o, m, sc), u in unfolded.items():
            cd(o, m, "unfolded", sc)
            for ik, k in enumerate(k_grid):
                th2(f"k{k}", u[ik]).Write()
        for (o, m, sc), t in truth.items():
            cd(o, m, "truth")
            th2(sc, t).Write()
        for (o, m), sp in spreads.items():
            for kind in ("total", "response", "data"):
                cd(o, m, f"variance_{kind}")
                var = np.var(getattr(sp, kind), axis=0, ddof=1)
                for ik, k in enumerate(k_grid):
                    th2(f"k{k}", var[ik]).Write()
            for tag, ksel in (("k_chosen", k_chosen), ("k_total", k_total)):
                ik = list(k_grid).index(ksel[o, m])
                cd(o, m, f"shape_cov_{tag}")
                for iv, cells in intervals.items():
                    cov = np.cov(S3.shape(sp.total[:, ik], cells), rowvar=False)
                    eta = kept[cells] % n_eta
                    h = ROOT.TH2D(iv.replace("-", "_"), f"{iv} GeV, k = {ksel[o, m]}; eta bin; eta bin",
                                  len(eta), 0, len(eta), len(eta), 0, len(eta))
                    h.SetDirectory(0)
                    for a in range(len(eta)):
                        h.GetXaxis().SetBinLabel(a + 1, str(int(eta[a])))
                        h.GetYaxis().SetBinLabel(a + 1, str(int(eta[a])))
                        for b in range(len(eta)):
                            h.SetBinContent(a + 1, b + 1, float(cov[a, b]))
                    h.Write()
            if save_samples:
                for kind in ("total", "data"):
                    cd(o, m)
                    arr = getattr(sp, kind)
                    t = ROOT.TTree(f"samples_{kind}", f"{kind} spread samples")
                    pair, kk = array("i", [0]), array("i", [0])
                    vals = array("f", [0.0] * arr.shape[2])
                    t.Branch("pair", pair, "pair/I")
                    t.Branch("k", kk, "k/I")
                    t.Branch("values", vals, f"values[{arr.shape[2]}]/F")
                    for i in range(arr.shape[0]):
                        for ik, k in enumerate(k_grid):
                            pair[0], kk[0] = i, int(k)
                            vals[:] = array("f", arr[i, ik].astype(np.float32))
                            t.Fill()
                    t.Write()
        f.cd()
        meta = dict(meta, k_grid=list(map(int, k_grid)), kept=list(map(int, kept)), n_eta=int(n_eta),
                    pt_edges=list(map(float, pt_edges)), eta_edges=list(map(float, eta_edges)),
                    k_chosen={f"{o}/{m}": int(k) for (o, m), k in k_chosen.items()},
                    k_total={f"{o}/{m}": int(k) for (o, m), k in k_total.items()})
        ROOT.TNamed("meta", json.dumps(meta, default=str)).Write()
    finally:
        f.Close()


# --------------------------------------------------------------------------------------------------
# Split-sample MC

def _halves(w, w2, rng):
    """Two independent halves of weighted cells, each at the full scale: (wA, wB, w2_half)."""
    n = np.divide(w * w, w2, out=np.zeros_like(w), where=w2 > 0)
    c = np.divide(w2, w, out=np.zeros_like(w), where=w > 0)
    return 2 * c * rng.poisson(n / 2), 2 * c * rng.poisson(n / 2), 2 * w2


def _truth_from(resp_coords, rw, rw2, miss, mw, mw2, edges):
    coords = np.concatenate([resp_coords, miss.coords])
    dims = [len(e) + 1 for e in edges]
    flat = np.ravel_multi_index(tuple(coords.T), dims)
    uniq, inv = np.unique(flat, return_inverse=True)
    w = np.bincount(inv, np.concatenate([rw, mw]), len(uniq))
    w2 = np.bincount(inv, np.concatenate([rw2, mw2]), len(uniq))
    return RB.Sparse(np.array(np.unravel_index(uniq, dims)).T, w, w2, edges)


def split_family(fam: RB.Family, rng):
    """Two independent halves (A, B) of an extended ``RB.Family`` (as ``mc_closure.replica_family``)."""
    r = fam.response
    ra, rb, r2 = _halves(r.w, r.w2, rng)
    ma, mb, m2 = _halves(fam.miss.w, fam.miss.w2, rng)
    fa, fb, f2 = _halves(fam.fake.w, fam.fake.w2, rng)
    out = []
    for rw, mw, fw, tag in ((ra, ma, fa, "A"), (rb, mb, fb, "B")):
        resp = RB.Sparse(r.coords, rw, r2, r.edges)
        miss = RB.Sparse(fam.miss.coords, mw, m2, fam.miss.edges)
        truth = _truth_from(r.coords[:, [0, 1, 4]], rw, r2, fam.miss, mw, m2, fam.truth.edges)
        mm = RB.project(resp, (2, 3), fam.measured.w.shape)
        measured = RB.Dense2(mm[0] + fw, mm[1] + f2, fam.measured.xedges, fam.measured.yedges)
        fake = RB.Dense2(fw, f2, fam.fake.xedges, fam.fake.yedges)
        out.append(replace(fam, response=resp, miss=miss, truth=truth, measured=measured, fake=fake,
                           matched_truth=truth, matched_measured=measured, partition=fam.partition + f"_half{tag}"))
    return tuple(out)


def split_region_family(fam: CR.RegionFamily, rng):
    """Two independent halves (A, B) of a ``closure_region.RegionFamily`` (as ``closure_region.replica``)."""
    r = fam.response
    ra, rb, r2 = _halves(r.w, r.w2, rng)
    ma, mb, m2 = _halves(fam.miss.w, fam.miss.w2, rng)
    fa, fb, f2 = _halves(fam.fake.w, fam.fake.w2, rng)
    out = []
    for rw, mw, fw in ((ra, ma, fa), (rb, mb, fb)):
        resp = RB.Sparse(r.coords, rw, r2, r.edges)
        miss = RB.Sparse(fam.miss.coords, mw, m2, fam.miss.edges)
        truth = _truth_from(r.coords[:, [0, 1, 2]], rw, r2, fam.miss, mw, m2, fam.truth.edges)
        mm = RB.project(resp, (3, 4, 5), fam.measured.w.shape)
        fake = CR.Dense3(fw, f2, fam.fake.edges)
        measured = CR.Dense3(mm[0] + fw, mm[1] + f2, fam.measured.edges)
        out.append(CR.RegionFamily(resp, truth, miss, measured, fake, fam.source))
    return tuple(out)
