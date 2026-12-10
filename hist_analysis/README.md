# hist_analysis

Workspace for ROOT-file inventory, event diagnostics, inclusive-jet efficiency and selection studies, closure comparisons, JES/JER studies, beam-orientation checks, and unfolding prototypes built around the direction-specific and combined `pPb8160` outputs.

## Layout

- `notebooks/`: Jupyter workflows for inventory, event diagnostics, inclusive-jet validation, closures, JES/JER, beam orientation, and unfolding.
- `python/`: reusable PyROOT helpers for histogram I/O, projections, normalization, fitting, and plotting. `python/root_style.py` defines the shared `PlotStyle`, canvas geometry, axes, annotations, legends, and palette styling.
- `config/`: input locations, closure bins, the common eta range, and the standard dijet eta-cut index.
- `root_files/`: reusable analysis inputs and locally produced histogram
  bundles. Generated bundles live in the ignored `produced_histograms/`
  subdirectory.
- `output/`: generated PDFs, optional PNGs, and derived ROOT files. This directory is ignored by Git.

Notebook filenames use `_mc_` for MC-only validation workflows and `_data_`
for data-only workflows. The numeric prefix groups the analysis stage; the
data-versus-MC comparison is stage 07.

Every notebook begins with a detailed workflow guide defining its observable,
normalization, ratios or fits, statistical assumptions, and interpretation.
Each code cell also starts with a `Cell role` and `Interpretation` comment so
the executable step can be read together with the preceding physics Markdown.
Across the project, a histogram bin content denotes the stored weighted yield
`sum(w)`, while its usual variance is `sum(w^2)`. Unit-area normalization,
bin-width density normalization, and unnormalized yields are distinct and are
identified explicitly. Forward/backward ratios always use independent-error
propagation because their positive- and reflected-negative-eta bins are not a
subset relationship.

## Physics interpretation and known limitations

Temporary project reviews live under `review/` and are not committed. The
following limitations describe the analysis contract independently of those reports.
Older producer outputs omit events with fewer than two selected reco jets from
stored miss/category spectra. The updated producer fills those events in both
response families and the nominal training/test split. Inclusive-minus-matched
accounting also recovers their yield in older outputs, so their residual labelled
boundary migration can contain that historical omission. JER templates share events. The updated producer caches their common draws
before sorting; older outputs can use different draws after rank changes. The corrected calibration selector uses Unembedded JEC for PYTHIA, including
the Pb-going pPb payload for pp. Older outputs used Embedded JEC for all MC.
Job-dependent pPb normalization still requires validation before interpreting
production results.

Unit-area TH1 errors, trigger-scale errors, and comparison-ratio errors do not
encode the complete shared-event/normalization covariance. Fixed purity and
efficiency omit finite-MC response uncertainty. Use these diagnostics with that
scope; a final measurement needs an explicit covariance and nuisance treatment.
A zero-denominator F/B bin is undefined even though ROOT stores zero in it.

## Reusable histogram production

New bundle filenames include the jet-selection stem; legacy unsuffixed names
remain nominal-only. Missing requested inputs fail explicitly.

Run `notebooks/00_produce_reusable_histograms.ipynb` explicitly before the
consumer notebooks. It resolves 12 data sources (four triggers in three beam
orientations), seven official-MC sources (Embedding and PYTHIA in three
orientations plus ForestMiniAOD CP5), and standalone CUEP8M1 and CP5. It writes
one dedicated ROOT file per source below `root_files/produced_histograms/`.

Every output retains full histogram objects, ROOT metadata and keys, including all
official-MC unfolding truth, measured, response, miss, fake, and classification
families. Legacy Forward/Backward objects are skipped rather than copied.
It additionally stores raw weighted-yield nominal and systematic full dijet eta
(CM and Lab) TH1 projections for every available eta-cut index and every interval
in both `DIJET_PTAVE_BINS` and `TEST_DIJET_PTAVE_BINS`. Projection keys use the
readable form
`h<Level>DijetEta<Frame>_etaCut<value>_<standard|test>_ptAve<low>to<high>`,
for example `hGenDijetEtaCM_etaCut1p9_standard_ptAve60to70`.
The shared `DIJET_ETA_CUTS` table maps upstream indices 0–7 to
1.5, 1.6, 1.7, 1.8, 1.9, 2.4, 2.5, and 3.0. A decimal becomes `p`,
including `3p0`. These are cuts already applied to both jets upstream,
using the frame and selected jet collection of the source family; they are
not an extra selection on the projected dijet eta. The nominal production
accepts leading/subleading pT >= 50/40 GeV, |delta phi| >= 2pi/3, and
per-jet |eta| <= the selected cut. Its minimum pTave is 45 GeV, while the
configured reusable projection catalog starts at 50 GeV; that catalog does
not include the 45–50 GeV interval. Flow bins are excluded from these
projections. Run-ID diagnostics are copied but are not eta-cut-index families.
The `histogramProductionMetadata` `TNamed` records source path, size and
modification time, schema version 3, the full-only hemisphere convention, the eta-cut index-to-value table, shared
bin definitions, and the complete copied/projected
key inventories.

The shared data and dijet-closure consumers load these stored TH1 projections
when given a produced file. Standard file resolvers prefer the produced files
when available, while the production notebook explicitly resolves the original
sources. Custom ranges and older produced files without a stored projection use in-memory
projections of the retained TH2. Unfolding retains its in-memory TH2/THnSparse
projections so pT and eta acceptance migrations remain explicit. Explicit CP5
file overrides take precedence over the produced catalog, and non-`jetId` stems
continue to resolve their requested source selections. Old data sources inspected during this review have the previous eight-cut order
(indices 6/7 = 2.4/3.0; the updated standard 1.9 cut is now index 4). Regenerate them before running notebook 00; production
now rejects source-title disagreements before writing any bundles. The existing
official and standalone MC outputs also retain the previous nine-cut order
starting at 1.4. Rebuild their histogram outputs to adopt the new eight-cut order
starting at 1.5. The standalone analyzer macros already have the new table;
rerun them on stored generator inputs rather than generating new PYTHIA events. All notebook
`ETA_CUTS` settings use the shared table, including notebooks that formerly
used a different cut order. Rerun notebook 00 after
changing sources: the resolvers do not automatically regenerate or freshness-check
produced files. Plot normalization and F/B construction remain consumer-side; F/B
still divides unnormalized Forward and Backward yields with ROOT independent
errors. The existing EPPS21 theory ROOT file is validated in place and its
limited available theory pTave intervals are not expanded or reinterpreted.

Canonical filenames use single separators, for example
`official_mc_pythia_combined_jetId.root`, `standalone_cp5_pp_jetId.root`, and
`data_data_combined_jet80_jetId.root`. Readers prefer canonical files but also
accept older double-separator filenames and index-based projection keys.
Rerun notebook 00 to write the physical-value names; upstream copied keys
retain their indices for unfolding compatibility. The physical-cut table and production preflight are the durable naming contract.

## Data locations

The direction-dependent outputs are stored under:

- `/Users/gnigmat/cernbox/ana/pPb8160/exp/`
- `/Users/gnigmat/cernbox/ana/pPb8160/embedding/`
- `/Users/gnigmat/cernbox/ana/pPb8160/pythia/`

Within each generator directory, the direction-specific subdirectories are used for `Pbgoing` and `pgoing` outputs. Combined-orientation files live directly in the generator directory.

Per-forest pp CP5 outputs from `pp_analyzeMc_cp5tune.py` live directly under
`/Users/gnigmat/cernbox/ana/pPb8160/pythia/cp5tune/` and use the suffix
`_hist.root`; their matching execution logs use `_hist.log`. These files retain
the same histogram keys as pPb outputs, but Lab and CM eta are both stored eta,
and weighted histograms contain sums of the input `hiEvtAnalyzer/HiTree/weight`
values. They are not part of the direction-combination workflows unless a
notebook input is explicitly configured to use them.

## Python environment

Use the project environment from the repository root:

```bash
py-env/bin/python
```

Example:

```bash
py-env/bin/python -m jupyter notebook
```

Notebook setup is shared through `python/notebook_setup.py`. It locates PyROOT
from the active environment or dynamically through `root-config`; notebooks do
not add version- or machine-specific ROOT paths. The unfolding notebooks load
RooUnfold separately and use the adjacent `../RooUnfold` checkout by default;
set `ROOUNFOLD_ROOT` to override that location.

## Starting point

ROOT figures produced by MC, systematic, and simulation-only unfolding
notebooks default to a `CMS Simulation` left header and
`pPb 174.6 nb^{-1} (8.16 TeV)` on the right. Notebooks whose filenames contain
`data` instead default to `CMS Preliminary` with the same pPb luminosity and
energy; their configurable left label can later be changed to `CMS`. Notebooks expose
`CMS_HEADER_LEFT` and `CMS_HEADER_RIGHT` in their setup configuration and enable
the header through the shared `root_style.configure_cms_header` save path, so
both helper-generated and notebook-local canvases receive the same header.
The standalone pp tune workflow, `03_pythia_standalone_check.ipynb`, instead
defaults to `pp (8.16 TeV)` for both ROOT and mplhep output. Shared literal
labels live in `python/plot_labels.py`; mplhep helpers otherwise default to the
pPb MC header.

Every ROOT canvas saved through `python/root_style.py` can also be re-rendered
with mplhep while retaining the original ROOT output. Set the environment
variable `HIST_ANALYSIS_SAVE_MPLHEP=1` before starting Jupyter, or call
`configure_mplhep_export(True)` in a notebook. Python PDFs are written to an
`mplhep/` directory beside the ROOT PDFs. The canvas exporter handles TH1
plots, overlays, ratio pads, TH2 maps, and recursively nested multi-panel
canvases; set `HIST_ANALYSIS_SAVE_MPLHEP_PNG=1` or pass `save_png=True` to its
configuration function for PNG copies.
Plot-producing notebooks expose `SAVE_MPLHEP` and `SAVE_MPLHEP_PNG` in their
setup cells. Defaults are notebook-specific: several MC, systematic, and stage-07
workflows already enable PDF mirrors. The local configuration cell is authoritative
and overrides the environment setting when `configure_mplhep_export` is called.
The generic exporter copies the final displayed x- and y-axis limits from each
ROOT pad, including log-scale limits and independent limits in multi-panel
canvases. A specific call can override them with `mplhep_x_range` or
`mplhep_y_range` in `save_canvas`; the standalone histogram-aware mplhep
helpers retain their existing explicit `x_range`, `y_range`, and `ratio_range`
arguments.
The shared mplhep curve cycle supports eight simultaneous curves and alternates
filled and open circles, triangles, squares, and diamonds. CP5 remains a filled
red circle and CUEP8M1 an open blue circle regardless of their overlay order.

Run `notebooks/01_inventory.ipynb` first to check the configured directory tree,
find ROOT files, and inspect top-level object keys.

Use `notebooks/02_mc_event_histograms.ipynb` for event-level `pThat` and vertex-z
plots and for the gen/reco dijet overweight-protection diagnostic. The latter
uses the same discrete per-`pThat`-bin upper-tail threshold definition as
`macro/plotMcClosures.C::plotOverweightProtection`, followed by the configured
two-exponential threshold fits over 15–950 GeV. Its two-dimensional maps use
square canvases, the Bird palette, logarithmic z axes, shared palette geometry,
and optional threshold-fit overlays.

Use `notebooks/02_mc_data_vz_reweighting.ipynb` to derive and validate the
primary-vertex v_z weight. Run it from the repository root:

```bash
py-env/bin/python -m jupyter nbconvert --to notebook --execute \
  --output-dir /tmp/vz_reweighting hist_analysis/notebooks/02_mc_data_vz_reweighting.ipynb
```

It needs the merged MB data and MC outputs listed in `config/files.py`, read
through the usual resolvers. Reusable bundles must be bit-identical to the
original outputs, or the notebook stops. The event-level closure also needs
the HiForest files under `<generator>/<direction>/forest/`; set
`EVENT_LEVEL_CLOSURE = False` if they are absent. A full run takes about 80 s.

Only direction-specific pairings are analysed: MC Pb-going against data
p-going, MC p-going against data Pb-going, and CP5 (Pb-going) against
data p-going. The input is the post-selection `hVzUnweighted`, filled after
`isGoodEvent` and the overweight-event rejection, which holds exactly the events
that receive the weight. Both MC and data are in the stored frame: MC is flipped
when Pb-going, data when p-going. The pre-selection `hVzRaw` is not used,
because in data it contains events that fail the pPb filters, which pile up near
the beam spot. `eventWeight` divides by `fVzWeight`. The fitted function f is
therefore the MC/Data ratio of unit-normalized shapes. The multiplicative MC
weight is 1/f, valid only for |v_z| <= 15 cm, which is the event selection.
Never extrapolate it. The notebook also overlays the MC shapes, including CP5,
with ratios to Embedding Pb-going.

CP5 direction: the official CP5 sample is Pb-going. `pp_analyzeMc_cp5tune.py`
passes direction 1 (`isPbGoing`), so the stored CP5 v_z is flipped like the
other Pb-going MC. Its stored-frame mean is negative (-0.57 cm), as for Pb-going
embedding/PYTHIA (-1.40 cm), while p-going MC is positive (+1.41 cm). CP5 is
therefore paired with p-going data. Since 2026-11-27 production applies it:
the pp MC weight is the stored generator weight times 1/f.

Outputs go under `output/vz_reweighting/<date>/jetId/{root,mplhep}/`:

- `*_vz_reweighting_results.root`: one directory per pairing, holding the
  inputs, normalized shapes, ratios, `fVzWeight` (f), `fMcWeight` (1/f), the
  order scan, the closure, and a `fitSummary` JSON, plus one directory with
  the MC comparison;
- `*_vz_reweighting_summary.{json,md}`;
- `*_vz_reweighting_fVzWeight.C`: the pol8 parameters of each pairing in C++;
- the figures.

Production use (since 2026-11-27): `vzWeightParameters()` in
`processForestSimple.C` holds one parameter set per MC generator and beam
direction. These are the 2026-11-25 hVzUnweighted fits:

| Producer configuration | Parameter set |
|---|---|
| pPb `mcType` 1, Pb-going | embedding Pb-going |
| pPb `mcType` 1, p-going | embedding p-going |
| pPb `mcType` 2, Pb-going | PYTHIA Pb-going |
| pPb `mcType` 2, p-going | PYTHIA p-going |
| pp `mcType` 2, Pb-going | CP5 |

Any other pp MC configuration stops with an error, and data never uses a
function. `eventWeight` multiplies the pPb pT-hat weight, or the pp stored
weight, by `vzMcWeight` = 1/f(vz). That is evaluated at the stored-frame vz
after `isGoodEvent`, and a non-finite or non-positive f is an error. The
replaced legacy function was a single fit of combined embedding against
combined data, applied to every pPb MC sample. It is kept as
`LEGACY_POL8_PARAMETERS` in `python/vz_reweighting.py`. If the notebook is
rerun on new inputs, update the matching entries in `vzWeightParameters()`
together with the expected values in `tests/test_pp_processing.C`. Outputs
produced before this change carry the legacy weights and must be reprocessed.

Use `notebooks/02_mc_jet_efficiency_fakes.ipynb` for Lab-frame inclusive-jet
efficiency (`hRefSelInclusiveJetPtEtaLab / hGenInclusiveJetPtEtaLab`,
using reference pT and reference eta in the numerator), matched rate
(`Reco matched / Reco inclusive`), and fake rate
(`Reco unmatched / Reco inclusive`). The default production uses tight jet ID
(method 2) and the dz1p0 vertex filter (selection 0). It displays the unnormalized
matched-reference 2D distribution (`matched_ref_pt_eta_2d.pdf`) and direct two-dimensional rate maps,
eta-dependent rates in `config.histograms.SINGLE_JET_PT_BINS`, and pT-dependent
rates in configurable eta intervals. Numerator and denominator are projected
before each 1D division and are not normalized. All 1D curves use
`set_1d_style`; matched and fake rates use indices 0 and 1 on shared log-y
canvases. The default ROOT binomial errors describe weighted-MC efficiencies and
must not be interpreted as unweighted counting uncertainties.

Use `notebooks/02_mc_jet_selection.ipynb` to compare Reco, matched Ref, RefSel,
and Gen inclusive-jet eta shapes for the standard jet ID, track-maximum-only,
and no-selection stages in Lab and CM frames. It displays the underlying 2D maps,
then produces configured pT-interval full-distribution overlays and separate
ratio canvases containing Reco/Gen, Ref/Gen, and RefSel/Gen. The current `RECO_GEN_RATIO_OPTION='B'` and `REF_GEN_RATIO_OPTION='B'`
configuration (with RefSel fixed to B) requests ROOT binomial errors,
despite older notebook prose describing independent errors. This is a known
statistical limitation: independently normalized Reco/Gen, Ref/Gen, and
RefSel/Gen shapes are not numerator-subset efficiencies. The review preserves
the configured default; resolving its uncertainty prescription requires an
explicit analysis decision. Integral, eta-range, bin-width, and stored-yield
modes are supported; `LOG_Y` controls the full-distribution y-axis scale. CM
1D canvases include solid black boundaries at `|eta_CM|=2.4` and dashed black
boundaries at `|eta_CM|=1.9`, with both boundary types listed in the legend.
The MC outputs also provide RefSel inclusive-jet histograms for these three
selection stages in the unflipped-Lab, Lab, and CM frames.

The jet-selection notebook rebins eta with ROOT `Rebin` (`REBIN_ETA=1` by
default) before normalization. `NORMALIZATION_ETA_RANGES` supplies common
numerator/Gen windows per frame: Lab [-0.8,0.8), CM [-1.0,0.3). Normalization
boundaries must coincide with rebinned edges; both integral and bin-width modes
use these windows, while none preserves weighted yields. The jetId ratio display
is restricted to complete bins inside `JETID_VALIDITY_ETA_RANGES` (currently
Lab [-3.6,3.6), CM [-3,3)). These configurable display bounds do not establish
a calibrated jet-ID validity region. The producer coordinate convention is
etaCM = oriented etaLab - 0.465. NoSel/trkMax display ranges and raw histograms
are unchanged. The retained `raw_refsel_to_gen` result and final ROOT archive
provide the unnormalized RefSel/Gen ratio separately. RefSel/Gen always uses
`B`; `RECO_GEN_RATIO_OPTION` and `REF_GEN_RATIO_OPTION` independently select
`B` or independent errors. The shape-normalization covariance limitation still
applies to the requested B option.
For the jet-selection display, histograms are rebinned, independently normalized
in the configured eta window, then divided with the selected ROOT error option
(including B). There is no post-division scaling. Setting
`APPLY_RATIO_SHAPE_SCALING=False` skips ratio-input normalization while leaving
distribution overlays unchanged. B on normalized inputs differs from raw
weighted-subset errors; normalization-integral uncertainty/covariance is omitted.

The selection notebook now uses `project_selection_eta` for exact edge-aligned,
half-open **single-jet pT** intervals (not dijet pTave). Partial/out-of-range
intervals fail explicitly; pT flows are excluded and eta flows are retained but
excluded from normalization. Source display ranges cannot truncate projections.
Stored Sumw2 errors are preserved. `jet_selection_statistics.csv` records every
regular eta bin, denominator validity, weighted effective counts, and errors
from B, fixed-normalization independent division, and an independent-shape
delta-method calculation including the random normalization sums. The latter
still omits unavailable shared-event and numerator–Gen covariance. Legacy B
outputs/defaults remain for reproducibility with an explicit warning, and are
not certified efficiency or shape uncertainties. Reco and Ref are binned in
reconstructed pT; Gen and RefSel in truth pT. Raw RefSel additionally requires
unique truth matching before the weighted-subset interpretation is justified.
Targeted checks: `py-env/bin/python -m unittest tests.test_jet_selection
 tests.test_jet_selection_validation -v` (on one command line).


Use `notebooks/02_mc_jet_JES_JER.ipynb` to extract JES and JER from Gaussian fits to
inclusive-jet response slices, compare the configured reco/gen smearing cases,
scan pT and eta dependence, and draw the corresponding two-dimensional response
maps. The notebook also normalizes JER-versus-eta curves to unit central-bin mean

within `-0.8 < eta < 0.8` and writes those derived histograms to a ROOT file in
`output/jes_jer/`. Its production JER parameterization remains the fitted
Gaussian response width `sigma`. Separate diagnostic plots compare `sigma`
with the formally relative `sigma/mu`, propagating the fitted mean and width
errors independently, so JES non-closure is visible rather than absorbed into
the smearing width.

The section "Per-sample factorised JES/JER parametrisation for the producer" of the
same notebook (`GENERATOR = 'pythia_cp5'` selects Official PYTHIA8 CP5, pp) derives
the MC JES and JER that `processForestSimple.C` uses for smearing, for every sample
(embedding and PYTHIA in both directions, and CP5 pp). The implementation is
`python/jes_jer_eta.py`, with figures from `python/jes_jer_eta_plots.py`.

- **Estimator and base.** Gaussian core within ±2 RMS of
  `hRecoInclusiveJetJESPtEta` (ref pT, lab-frame unflipped ref eta). The base in
  |eta| < 0.8 uses the N-S-C form for JER and a quadratic in ln pT for JES.
- **JER eta factor.** gaus + gaus + pol2 plus a symmetric exponential edge term
  above |eta| ≈ 2.5, fitted per producer pT slice to curves normalised to a mean
  of 1 in |eta| < 0.8.
- **JES eta factor.** pol4 plus the same edge term, from one fit over all slices
  with coefficients quadratic in ln pT (no spikes or dips).
- **Application.** Applied for |eta| ≤ 3, interpolated in ln pT between slice mean
  pT values, pT clamped to [30.5, 800] GeV. No extrapolation: pT is capped per eta
  at the last populated slice (eta factor only; the central base is measured to 800 GeV).
  The edge term is kept in all slices: its unconstrained part is never evaluated
  (`EDGE_PT_MAX` can switch it off above a pT threshold). Known limitation: the base is about 6% narrow at 30-40 GeV
  (pT-hat turn-on region).
- **Outputs.** One `jesJerEta_<sample>.root` per sample under `output/jes_jer_eta/<date>/`
  (copy it to `aux_files/pPb_8160/smeared_gen/` for production); the producer records
  the loaded file and its input MD5 in the `jesJerParametrisation` TNamed.
- **Gaussian versus Crystal Ball.** A double-sided Crystal Ball comparison
  documents why the Gaussian core is the nominal width.
- **Inputs.** The section reads the original merged outputs given by
  `JES_JER_ETA_INPUT_BASE` (default `BASE_DIR`), because the reusable caches are not
  refreshed automatically after reprocessing.

Use `notebooks/02_mc_jet_eta_resolution.ipynb` for the jet eta and phi resolution and
its effect on inclusive eta distributions.
- **Input:** `hRecoInclusiveJetDeltaEtaRefPtEta` and `hRecoInclusiveJetDeltaPhiRefPtEta`.
  These are reco jets passing the jet selection with a ref match, binned in reco-minus-ref
  residual, ref pT and stored (lab, unflipped) ref eta. They are written by the producer
  from commit 5331cb9.
- **Resolution:** the Gaussian core (+-2 RMS, the JER estimator), the RMS, the mean (bias)
  and the tail fraction, versus detector eta and ref pT. A sample comparison and a
  Pb-going/p-going mirror check are included.
- **Effect:** ref and reco eta of the *same* jets in `FRAME`, at fixed ref pT. It is pure
  eta migration, with no pT migration, misses or fakes.
  - The comparison uses a deterministic within-bin quadrature (`NSUB`).
  - Its output bins default to the mapped TH3 edges, in which the ref distribution is exact.
  - It shows the reco/ref ratio, purity, stability, the forward/backward ratio and the
    migration across `ACCEPTANCES`.
  - It is limited to `|eta_det| <= DET_ABS_ETA_MAX` (2.5), because jet ID cuts on reco eta.
- **Configuration:** `PT_RANGES` edges must be TH3 ref-pT edges; a misaligned interval
  raises an error.
- **Outputs:** written to `output/jet_eta_resolution/<date>/<generator>_<direction>_<frame>/`.
- **Code and tests:** `python/eta_resolution.py`, `python/eta_resolution_plots.py`,
  `tests/test_eta_resolution.py`.

Use `notebooks/03_mc_jet_smearing_effect.ipynb` to compare, at inclusive-jet level,
reco, gen, and gen smeared with that MC JES and JER (`hGenInclusiveJetSmearedJesPtEta{CM,Lab}`):
- pT spectra in `ETA_RANGES_FOR_PT`;
- eta distributions and forward/backward ratios in `TEST_SINGLE_JET_PT_BINS`;
- for each, overlays and ratios to reco.

`FRAME` selects CM or flipped lab. In the lab frame the legacy
`hGenInclusiveJetDefExtraPtEtaFlipped` (no JES; scaled by 1/10) can be overlaid.

Use `notebooks/02_mc_jet_JEC_check.ipynb` to compare raw and JEC-corrected MC
inclusive-jet eta projections in configurable pT intervals. Each raw or
corrected histogram is projected in its own pT coordinate, exposing the bin
migration introduced by JEC. For each interval, the notebook writes a square
four-distribution overlay and a two-panel figure containing the Pb-going and
p-going corrected/raw ratios and their Pb-going/p-going double ratio. Select
the production and jet selection with `GENERATOR` and `FILE_STEM`, limit every
eta axis with `X_AXIS_RANGE`, and configure the distribution, corrected/raw,
and double-ratio y ranges independently. `CORRECTED_RAW_RATIO_OPTION` and
`CORRECTED_RAW_DIRECTION_RATIO_OPTION` accept ROOT `TH1::Divide` options `''`
(independent-error propagation) or `'B'` (binomial errors). Outputs use
`<generator>_<jetSelection>_<overlay|ratio>_pt_<low>_<high>.pdf` beneath
`output/mc_jet_JEC_check/`; set `SAVE_PNG = True` to also write PNG files.

Use `notebooks/03_mc_dijet_embedding_vs_pythia.ipynb` to compare Embedding and
standard PYTHIA Reco, matched-Ref, and Gen dijet distributions for a
configurable stored jet-eta acceptance. Set `INCLUDE_CP5 = True` to also load
the configurable pp `CP5_FILE` and produce standard-PYTHIA/CP5 and
Embedding/CP5 comparisons. `CP5_INPUT_SOURCE` accepts `cernbox`, `local`, or
`auto`; `local` uses
`$HOME/cernbox/ana/pPb8160/pythia/cp5tune/cp5_gen_dijet_histograms.root`, while
`CP5_DIJET_COMPARISON_FILE` overrides every default. Because the local
standalone file contains generator histograms only, its CP5 curves are added
only to the Gen section; Reco and matched-Ref retain the Embedding/PYTHIA
comparison. `PTAVE_BIN_SET` selects every half-open interval in
either `config.histograms.DIJET_PTAVE_BINS` or `TEST_DIJET_PTAVE_BINS`. Reco,
Ref, and Gen comparisons are launched from separate cells. For each pair, the
full CM-pseudorapidity distributions are normalized independently to unit
bin-content sum and overlaid above a ratio of the second sample to the first.
The notebook derives one common full-distribution y-axis range from all levels,
enabled samples, and pTave intervals before drawing. It also overlays the
unnormalized Forward/Backward ratios with a common configured `FB_RANGE` and
draws the corresponding pairwise F/B ratio. Both F/B construction and later
sample comparisons use ROOT independent-error propagation; no binomial option
is exposed. Combined and direction-specific pPb inputs use the standard MC
filename resolvers. Set `DIJET_EMBEDDING_VS_PYTHIA_OUTPUT_DIR` to redirect
output from `output/dijet_embedding_vs_pythia/`, and `SAVE_PNG = True` to write
PNG files alongside the default PDFs.

Use `notebooks/03_mc_fb_generator_check.ipynb` to inspect one Embedding,
standard PYTHIA pPb, or PYTHIA CP5 production at generator level. For either
the standard or compact test pTave bins, it overlays the independently
normalized CM- and Lab-frame dijet pseudorapidity shapes with a Lab/CM ratio
panel (default range 0.5--1.5), and draws the CM Forward/Backward ratio. The
latter is formed from the unnormalized stored
Forward and Backward projections with independent-error propagation; no
binomial option is exposed. `DIRECTION` selects Pb-going, p-going, or combined
pPb input, while `CP5_FILE` configures the pp input. Outputs go beneath
`output/mc_fb_generator_check/` by default.

Use `notebooks/03_pythia_standalone_check.ipynb` to compare the standalone pp
8.16 TeV PYTHIA CP5 and CUEP8M1 generator samples. The defaults resolve to
`$HOME/cernbox/ana/pPb8160/pythia/cp5tune/cp5_gen_dijet_histograms.root` and
`$HOME/cernbox/ana/pPb8160/pythia/cuep8m1tune/cuep8m1_gen_dijet_histograms.root`;
environment variables can override either file. `TUNES` enables both samples or
selects one for a single-tune check. The notebook overlays the tunes and draws
CUEP8M1/CP5 ratios for inclusive-jet and dijet full-eta and Forward/Backward
distributions. It also compares inclusive-jet pT spectra in five eta windows
(`[-3.2,-2.4)`, `[-2.4,-1.4)`, `[-1.4,1.4)`, `[1.4,2.4)`, and
`[2.4,3.2)`), event-weight distributions, and separate unweighted and weighted
pThat distributions. Full eta shapes use the selected display normalization. F/B
always divides unnormalized forward and backward weighted yields, and both F/B
and tune-to-tune ratios use independent-error propagation. Outputs go beneath
`output/pythia_standalone_check/` by default. Set `SAVE_MPLHEP = True` to retain
all ROOT figures and additionally export the final 1D comparisons, ratios, and
2D response maps as 8 x 8 inch mplhep CMS-style PDFs beneath the `mplhep/`
subdirectory. `MPLHEP_STYLE` configures the figure, axis, tick, annotation,
legend, CMS-label, marker, and colorbar font sizes; `annotation_y` controls the
vertical position of in-frame descriptive text. CP5 uses filled red circles,
CUEP8M1 uses open blue circles, and six additional deterministic color/marker
combinations support overlays with up to eight curves. `SAVE_MPLHEP_PNG` adds
200 DPI PNG copies. Dijet x-axis limits extend one projected bin width beyond
the configured absolute-eta selection so the final accepted bin is fully shown.
`MPLHEP_CMS_HEADER_LEFT` accepts `CMS Simulation`, `CMS Preliminary`, or `CMS`.
`MPLHEP_CMS_HEADER_RIGHT` accepts a math-text-capable label such as
`pp (8.16 TeV)` or `pPb 174.6 nb$^{-1}$ (8.16 TeV)`.
The notebook applies the same configurable header and tune semantics to its
ROOT canvases through `ROOT_PLOT_STYLE` and `ROOT_CURVE_STYLES`: CP5 is a filled
red circle and CUEP8M1 is an open blue circle. These settings are passed as
optional shared-plotting arguments, so other notebooks retain their defaults.
The default `DIJET_Y_RANGE = (0.00, 0.14)` fixes a common y-axis range for all
full dijet eta distributions. `MPLHEP_STYLE.capsize` controls the end-cap size
for both vertical statistical errors and horizontal bin-width bars.
Set `FULL_ETA_Y_RANGE` to an ordered `(low, high)` pair to enforce one common
y-axis range across every inclusive-jet and dijet full-eta figure; when unset,
the existing `INCLUSIVE_Y_RANGE` and `DIJET_Y_RANGE` controls remain active.
The mplhep renderer omits markers and error bars for bins whose content is zero
without modifying the source ROOT histograms. Its one-dimensional markers carry
horizontal error bars spanning half the bin width in each direction, in
addition to the stored vertical statistical uncertainties.
For each enabled tune it also draws the weighted
`hGenDijetPtAveOverPTHatVsPTHat` map and applies `TH2::FitSlicesY` to extract
the Gaussian mean of `pTave/pTHat` in every pTHat bin. The configurable
`FIT_SLICES_MIN_ENTRIES` controls the minimum slice population; the response
map and fitted-mean display ranges are configured independently. These
diagnostics are filled before the final dijet pT and delta-phi cuts and are
intended to expose rare upward migrations, not to impose an event veto.

Use `notebooks/03_mc_standalone_vs_official.ipynb` to validate standalone
generator-level dijet results against the corresponding official analysis
outputs. The default pairs are combined standard PYTHIA `pythia_jetId.root`
versus standalone CUEP8M1, and CP5 `HiForestMiniAOD_hist.root` versus
standalone CP5. For each tune and configured pTave interval, it overlays the
independently normalized dijet eta shapes with a Standalone/Official ratio and
the unnormalized Forward/Backward distributions with their corresponding
ratio. Every division uses independent-error propagation. The CUEP8M1 pair
compares stored pPb-oriented and standalone pp outputs as a validation
diagnostic rather than treating their collision systems as equivalent. Set
`SAVE_MPLHEP = True` to retain the ROOT PDFs and add parallel mplhep PDFs in
the output directory's `mplhep/` subdirectory; `SAVE_MPLHEP_PNG` adds PNGs.

Use `notebooks/03_mc_dijet_smearing_effect.ipynb` to compare nominal Gen, Gen with
the default pT smearing, Gen with eta-dependent smearing, nominal Reco, and Reco
with eta-dependent default JER smearing for one configured eta-cut index and
every interval in `config.histograms.DIJET_PTAVE_BINS`. `CURVE_CATALOG` holds
the available histogram keys, styles, and raw scale factors. Nominal Gen,
eta-dependent smeared Gen, and nominal Reco are required; add or remove other
catalog entries with `OPTIONAL_CURVE_LABELS`. Before normalization, raw
full-distribution overlays and ratios are written after scaling accumulated generator-smeared curves by
`1/N_SMEAR_RUNS` (20 by default) and accumulated Reco-smeared curves by
`1/N_RECO_SMEAR_RUNS` (10 by default). Set `N_RECO_SMEAR_RUNS = 1`
for current hybrid or stochastic production (`jerSmearingMode` metadata
`hybrid` or `stochastic`); keep 10 only for truth-to-pseudo-reco production.
Generator-smeared histograms still accumulate 20 trials in every mode.
The notebook does not infer these multiplicities from metadata, so check the
source production before making raw-yield comparisons. Normalized full-shape overlays, ratios to
Gen and eta-dependent smeared Gen, unnormalized forward/backward overlays, and
their ratios to both references are also written, for nine separate single-panel
canvases per pTave interval using the shared ROOT styles. Generator-level and
Reco-like full-distribution ratios have separate configurable ROOT division
options. Forward/Backward construction always uses independent propagation.
The later ratio of one F/B histogram to another has a separate user-configurable
error option, `''` or `'B'`.

Use `notebooks/07_dijet_data_vs_mc.ipynb` for separate, single-panel distribution
and Data/MC figures. Data are always present. `DRAW_OFFICIAL_MC=True`,
`DRAW_CP5=True`, and `DRAW_CUETP8M1=True` independently enable each comparison's
whole overlay/ratio pair. Official MC uses `GENERATOR` (embedding by default)
and distinguishes gen/reco with open/filled magenta circles. Data are black
squares, CP5 red filled circles and CUETP8M1 blue open circles. Input TH2s are
cached; overlay and ratio figures share the same normalized projections or
raw-projection F/B objects. All statistical divisions retain independent ROOT
errors. All MC ratios are Data/MC, including the explicitly approved pTave
inversion and official Data/gen plus Data/reco comparisons.

`DRAW_DATA_SYSTEMATIC=True` reads stored full/F/B total fractions and draws
matching-color brackets with short vertical ends at the exact systematic
endpoints. Statistical errors are separate; disabling the switch changes
only the brackets. No spectrum total is invented for pTave. `DRAW_EPPS21`
(default on for normal bins) draws the stored green total pPb/pp and F/B
bands in their explicitly labeled, exact-interval comparisons. It does not
invent an absolute theory spectrum or a Data/Theory division.

Output basenames distinguish `..._data_vs_<comparison>` from
`..._data_over_<comparison>`, with appropriate trigger/eta/pTave information.
`SAVE_MPLHEP` exports the same ROOT description under `mplhep/` using the
systematic notebooks' CMS style. The physics-only top-left selection block
uses italic anti-kT R=0.4, actual pT/eta/angular cuts and pTave interval;
beam/jet-selection names and trigger labels are omitted from that block.
Accepted eta-bin edges remain [-2,2]/[0,2] for default full/F/B plots.
Each overlay and ratio is a separate single-panel figure. Additional combined
figures overlay all selected models and Data in each configured interval:

- `MODEL_REGISTRY` defines stable IDs 0–4 for EPPS21, CP5, CUETP8M1,
  official gen, and official reco.
- `FULL_MODELS` and `FB_MODELS` select the combined full-eta and F/B curves.
  Their selections and `RATIO_COMBINATIONS` are independent of the legacy
  separate-family `DRAW_*` switches; remove a model from all selections and
  operands and disable its legacy switch to avoid loading it.
- `DEFAULT_REFERENCE_MODEL='pythia_cp5'` sets the default ratio reference.
  `RATIO_COMBINATIONS` defaults to Data/CP5, Data/official gen, and official
  reco/gen together. Only Data numerators receive experimental systematic
  brackets. Reco/gen retains independent ROOT errors; event covariance is not
  available in these histogram inputs.
- `PLOT_Y_LIMITS` controls both combined and separate eta plots independently:
  `full` for normalized full eta, `ratio` for ratios to MC (including F/B-to-MC
  ratios), and `fb` for F/B itself. Set an entry to `(low, high)` for exact limits
  or `None` for automatic scaling. pTave retains its own `RATIO_Y_RANGES` entry.
- Combined filenames end in `_data_vs_combined.pdf` or
  `_configured_ratios.pdf`. Exported ROOT keys identify both ratio operands.
  Optional missing MC files/keys are diagnosed and skipped without substitution.

EPPS21 remains in separate explicitly labeled comparisons because the stored
pPb/pp ratio is not an absolute normalized spectrum. Stored theory F/B is
(pPb/pp) F/B. Only exact available theory intervals are used; no Data/EPPS21
ratio is formed. `EPPS21_RATIO_RANGE` and `EPPS21_FB_RATIO_RANGE` control these
separate stored-observable figures. `COMPARISON_MODELS` is the one ordered list
for both EPPS21 figures (default: CP5, CUETP8M1, official gen and official reco).
It uses `MODEL_REGISTRY` IDs and is independent of `FULL_MODELS`, `FB_MODELS`
and legacy sample switches. Selected theory-comparison inputs are required:
missing files or keys fail explicitly. Full eta overlays all selected Data/MC
ratios with the stored pPb/pp band; F/B overlays Data and each selected MC F/B
with the stored (pPb/pp) F/B band. Full systematic brackets use each ratio's own
central value times the stored Data fractional total. F/B brackets use only the
stored Data F/B total, retaining its producer correlation treatment. No MC
systematic is inferred. `DRAW_DATA_SYSTEMATIC=False` removes these experimental
brackets while keeping statistics and theory bands. The full combined output is
`epps21_full_combined_ptave_<low>_<high>.pdf`; the existing F/B basename
`epps21_fb_data_fb_ptave_<low>_<high>.pdf` is retained. An empty selection skips
the full comparison and retains Data F/B.

Use `notebooks/03_mc_dijet_reco_smeared_to_gen_closures.ipynb` for the focused
closure comparison between nominal Gen and Reco smeared with the default
eta-dependent JER. It writes normalized full-distribution and unnormalized
Forward/Backward comparisons for every configured pTave interval. As in the
other closure notebooks, F/B construction always uses independent errors;
full-distribution and F/B-to-F/B comparison error options are configured
separately.

Use `notebooks/05_unfold2D_data.ipynb` to unfold the reconstructed data in 16
trigger-specific pTave intervals. MinimumBias supplies 50--80 GeV, Jet60
80--100 GeV, Jet80 100--120 GeV, and Jet100 120--500 GeV. The reconstructed
figures in `06_data_dijet_distributions.ipynb` also include the shared
500--1000 GeV interval from Jet100. `DATA_DIRECTIONS`
selects combined, Pb-going, or p-going data. `RESPONSE_DATASET` independently
selects `embedding`, direction-aware `pythia`, or the full `pythia_cp5`
MiniAOD production. `RESPONSE_DIRECTION` selects `combined`, `Pbgoing`, or
`pgoing` for pPb inputs; it is automatically normalized to `pp` for CP5. The selected response dataset supplies
one coherent set of Gen, Reco, migration, miss, and fake histograms.
`RESPONSE_VARIANT` selects the same `jer_def_extra`,
`nominal`, `controlled`, or `studied` response definitions available in the
regularization workflow.
The factorized calculation applies purity, unfolds matched migrations with
RooUnfoldBayes, and then corrects for efficiency; 5 iterations are the current
default and should be updated when the regularization result changes; it can be
overridden with `UNFOLD2D_DATA_ITERATIONS`. Before any pT projection or
unfolding, every trigger TH2 is multiplied
by its cumulative MinimumBias-scale weight from the provenance-compatible
combined-direction JSON written by `06_data_trigger_stitching.ipynb`; ROOT
scales the stored `Sumw2` errors at the same time. Stitching provides only the
common trigger exposure scale and is therefore independent of the selected
data/response direction. Set `TRIGGER_STITCHING_WEIGHTS_FILE` to select an
explicit compatible combined artifact. Stitching-weight uncertainties
are correlated normalization uncertainties: they are retained in output
metadata and are not added independently to each eta-bin statistical variance.
Output filenames include `data_stitched` so they cannot be confused with older
unweighted results. The workflow writes one ROOT result per direction with the
unfolded yield, transformed covariance, response diagnostics, purity and
efficiency, zero-efficiency/empty-bin accounting, trigger
provenance, and forward-folded reconstructed-level validation. Per-interval plots compare data
before and after unfolding in both unnormalized yield and independently
normalized eta shape; the normalized distributions are presentation-only
supplements to the unnormalized unfolded results. Per-interval response Gen and
Reco marginals, purity and efficiency, inclusive and purity-corrected data, and
matched and efficiency-corrected unfolded spectra expose every correction step
with linear y axes and ratios to the explicitly named nominal curve.

Use `notebooks/04_systematics_beam_orientation.ipynb` to compare p-going and
Pb-going single-jet and dijet eta projections. Gen and Reco levels are enabled
by default; Ref is supported through the commented `LEVELS` configuration. Direction
comparisons show ratios to the configured nominal, while the same-direction
frame overlays intentionally do not form ratios. The flipped-lab and CM
direction comparisons also include the combined-orientation file and use it as
the ratio denominator.

Use `notebooks/04_systematics_JER.ipynb` to estimate the reconstructed-dijet
JER shape uncertainty with embedding or Pythia MC. For every configured pTave
interval it overlays the JER Up, Down, and default CM eta projections after
scaling each to unit integral, and overlays their unnormalized Forward/Backward
ratios. Dedicated Up/Def and Down/Def plots are produced for both observables.
Forward/Backward construction always uses independent error propagation;
full-shape and subsequent F/B-to-F/B comparison ratios independently support
ROOT's standard or `B` division option. Both ratio families have independently
configurable polynomial fits, currently `pol2` for full distributions and
`pol1` for F/B; the notebook retains the
coefficients, parameter errors, covariance matrix, chi-square, degrees of
freedom, and fit probability, and prints the scalar results for later
systematic-uncertainty extraction. Initial polynomial coefficients are
configured separately for Up/Def and Down/Def in both the full-distribution
and F/B fit families. `FIT_WEIGHT_OPTION = 'W'` uses ROOT's unit-weight fit for
every non-empty bin; set it to `''` to use the histogram bin uncertainties.
Set `SHOW_FIT_RESULTS = False` to hide the compact parameter and
chi-square/ndf box while retaining the fitted curves and numeric summaries.
As in the `useFit` path of
`macro/systematics.C::calculateSystUncrtBinByBin` on `main`, the notebook
evaluates the fitted Up/Def and Down/Def functions at each bin center. With
`SYSTEMATIC_COMBINATION = 'average'`, it uses
`(|Up/Def - 1| + |Down/Def - 1|) / 2`. The notebook default is the more
conservative `'maximum'`, namely
`max(|Up/Def - 1|, |Down/Def - 1|)`.
Before the optional
smoothing step, the retained systematic histograms remain fractional; display clones
are scaled by 100 and plotted with the y-axis title
`JER Rel. Syst. Uncrt. (%)`, matching the macro's percent-plot convention.
Default MC submission uses `useEtaDependentJER=0` and writes both the base
`JerDown/Def/Up` and eta-dependent `JerDownExtra/DefExtra/UpExtra` families in
one pass, including both unfolding response families. Select the matching
family for the desired resolution model. Setting `useEtaDependentJER=1` makes
the standard family eta-dependent too, so corresponding families coincide.
The `JerDown`, `JerDef`, and `JerUp` inputs must come from one production with
one common `jerSmearingMode` and `useEtaDependentJER` setting. The templates
share events and common deterministic random deviates. Older producer versions
allowed an in-place response sort to change the hashed jet index (P03); the updated producer freezes that index and caches momenta.
They are not binomial subsets;
their comparison ratios therefore default to ordinary, not ROOT `B`, error
propagation. The extracted envelope is a shape uncertainty because each full
eta distribution is independently normalized. Evaluate any normalization or
selection-efficiency component separately if the measured result is not
shape-normalized.
Systematic bins that overlap the selected eta acceptance are included, even
when rebinning places their centers beyond the cut. For such boundary bins the
fit is evaluated at `ETA_CUT` (or `-ETA_CUT`) so it is never evaluated beyond
the accepted range; only bins fully outside the acceptance remain zero. Fits
also include every overlapping boundary bin by expanding ROOT's numerical fit
range to that bin's center, while the displayed fit curve remains restricted to
the physical eta acceptance.
Set `APPLY_SYSTEMATIC_SMOOTHING = True` to smooth both JER uncertainty families.
The F/B relative uncertainty becomes a running maximum from low to high
absolute eta. Full-CM smoothing runs outward independently in both directions
from the ROOT bin selected by `FULL_SMOOTHING_ORIGIN`, whose default is
`-0.465 + 0.00001` for the CM boost. Original unsmoothed histograms are retained.
Systematic-plot filenames contain `systematic_smoothed_` or
`systematic_nonsmoothed_` according to this option. All generated PDF and CSV
filenames also record the full/F/B fit functions, fit weighting, and systematic
combination before the final eta and pTave fields, for example
`fullFit_pol4_fbFit_pol2_weightsStd_systCombMax_etaCM_19_ptave_60_100`.

Use `notebooks/04_systematics_JEU.ipynb` to estimate the reconstructed-dijet
JEU shape uncertainty in MinimumBias, Jet60, Jet80, and Jet100 data. Each
trigger has its own configured pTave intervals. The notebook compares
unit-integral JEU Up, Down, and default CM eta projections and their
unnormalized Forward/Backward ratios, then draws dedicated Up/Def and Down/Def
comparisons. Forward/Backward construction always uses independent errors; the
later comparison-ratio error options are configured separately. The Up/Def and
Down/Def curves use independently configurable `pol2` full-CM and `pol1` F/B
fits, including configurable initial parameters and optional compact fit-result
text. `FIT_WEIGHT_OPTION = 'W'` gives every non-empty bin unit weight in the
ROOT fits; set it to `''` to use the histogram bin uncertainties. The relative
JEU systematic is evaluated from the fitted curves as
`(|Up/Def - 1| + |Down/Def - 1|) / 2` by default; set
`SYSTEMATIC_COMBINATION = 'maximum'` to use the larger absolute deviation.
The result is retained fractionally and plotted in
percent as `JEU Rel. Syst. Uncrt. (%)`. Bins overlapping the eta acceptance are
included; boundary-bin fit evaluation is clamped to `ETA_CUT`, while fully
outside bins remain zero. The fits themselves also include these overlapping
boundary bins, while displayed fit curves remain restricted to the acceptance.
`APPLY_SYSTEMATIC_SMOOTHING` optionally applies a low-to-high running maximum
for F/B and independent outward smoothing for full CM from the bin selected by
`FULL_SMOOTHING_ORIGIN` (default `-0.465 + 0.00001`). Both smoothed and original
unsmoothed objects are retained, and systematic filenames identify the selected
mode. Set
`DATA_DIRECTION` and `DATA_SELECTION` to choose the shared four-trigger data
production, and `DIJET_JEU_SYSTEMATICS_OUTPUT_DIR` to redirect its generated
plots.

The JEU output filenames use the same configuration tag convention as JER.
Pileup and pointing-resolution outputs use `systCombMax` because their
uncertainties are constructed from one variation.

Use `notebooks/04_systematics_pileup.ipynb` to estimate the reconstructed-dijet
pileup-filter shape uncertainty in MinimumBias, Jet60, Jet80, and Jet100 data.
The notebook overlays unit-integral `dz1p0`, `Gplus`, and optionally `Vtx1` full
CM eta projections and their unnormalized Forward/Backward ratios. It draws
`Gplus/dz1p0` and optional diagnostic `Vtx1/dz1p0` comparisons; only
`|Gplus/dz1p0 - 1|` defines the symmetric, double-sided uncertainty. Set
`SYSTEMATIC_EXTRACTION` to `fit` or `bin_by_bin`; outward running-maximum
smoothing is enabled by default. For fitted extraction,
`FIT_WEIGHT_OPTION = 'W'` gives every non-empty bin unit weight; set it to `''`
to use histogram bin uncertainties. Full-distribution and later F/B-to-F/B ratios
independently support standard or binomial errors, while F/B construction is
always performed with standard independent-error propagation.

Use `notebooks/04_systematics_pointing_resolution.ipynb` to estimate the dijet
pointing-resolution uncertainty in embedding or Pythia MC. It projects the Y
axis of matched-pair `hRecoDijetPtEtaCMPointingRes_<eta cut>` and pointing-reference
`hRefDijetPtEtaCMPointingRes_<eta cut>` in common half-open reconstructed-pTave
intervals. Both inputs require reference-matched dijets and use reconstructed
pTave. Reco applies the eta acceptance to reconstructed jets, while Ref applies
it to the matched reference jets. Full shapes are independently normalized to
unit integral. `REFERENCE_DEFINITION='refWithRecoPtAve'` selects this legacy
reference. Set it to `'refWithRefPtAve'` to use
`hRefDijetPtEtaCMPointingResRefPtAve_<index>` and the corresponding Lab key:
the same reference population is filled at the mean matched `refPt`, preserving
reference-pT migrations. Reco remains in reconstructed-pTave intervals. This
alternative includes pT migration as well as pointing effects. The new keys
require regenerated input; they never fall back to the legacy reference.
`PREFER_PRODUCED_INPUT` selects reusable versus original MC inputs, and the
notebook prints the resolved keys and paths.
Each Forward/Backward ratio is folded from its unnormalized full projection,
starting Forward at `FindBin(0 + 0.001)` and reflecting the bins below zero,
with independent errors. The one-sided uncertainty is
`|Reco/Ref - 1|`, evaluated from `pol2` full-shape and `pol1` F/B fits by
default or directly bin by bin. Outward running-maximum smoothing is optional
and enabled by default. For fitted extraction, `FIT_WEIGHT_OPTION = 'W'` gives
every non-empty bin unit weight; set it to `''` to use histogram bin
uncertainties. Full-shape Reco/Ref and the later F/B-to-F/B comparison
independently allow standard or ROOT option `B` errors.

The same notebook also produces a full-distribution-only Lab-frame estimator
from `hRecoDijetPtEtaLabPointingRes_<lab eta cut>` and
`hRefDijetPtEtaLabPointingRes_<lab eta cut>`. `LAB_ETA_CUT_INDEX` is configured
separately from the CM selection and defaults to `DIJET_ETA_CUTS.index(2.4)` (index 5), corresponding to
`|eta_Lab^jet| <= 2.4`. It reuses the configured pTave intervals, Reco/Ref fit,
one-sided uncertainty, ratio-band, CSV, and outward smoothing workflows, with
the Lab smoothing origin fixed at zero. No Lab Forward/Backward ratio is made.

JER, JEU, pileup, and pointing-resolution write the evaluated full-CM and F/B
relative uncertainties as headerless CSV files. The columns are eta-bin center,
unity, eta half-width, and fractional systematic uncertainty, respectively, so
they can be loaded directly with
`ROOT.TGraphErrors(path, "%lg,%lg,%lg,%lg")`. Bins overlapping the configured
eta acceptance are written (including a boundary bin cut through by rebinning),
while bins entirely beyond the acceptance are omitted. Beam orientation only
produces comparison plots and therefore has no extracted uncertainty to export.

### Shared systematic input methods and plot ranges

JER, JEU, pileup, and pointing-resolution expose `SYSTEMATIC_METHOD`:
`'direct_ratio'` retains the existing input ratio, while `'folded_deviation'`
supplies `1 + abs(1 - ratio)` to the same estimator. Both use
`python/systematic_methods.py`; the original JER helper names remain available
as compatibility aliases. Symmetric TH1 errors are retained, including at
unity. Empty zero-content/zero-error bins stay empty; nonfinite or asymmetric
folded inputs raise an error. F/B construction and existing ratio-error options
remain unchanged.

`SYSTEMATIC_EXTRACTION='fit'` (default) fits the selected inputs;
`'bin_by_bin'` uses their contents directly and skips fitting. Maximum/average
combination remains available for the two-sided JER/JEU sources. Pileup keeps
its Gplus/dz1p0 one-sided estimate (Vtx1 is diagnostic only); pointing keeps its
Reco/Ref one-sided estimate, for CM/full, CM/F/B, and Lab/full. Optional outward
running-maximum smoothing is independent of both selectors. Fits retain each
source's existing functions, seeds, weighting, and acceptance.

Direct-fit filenames and the four CSV columns remain unchanged. Folded outputs
append `_method_folded_deviation`; newly exported raw-bin outputs append
`_extraction_bin_by_bin`, after the pointing reference tag where applicable.
Rerun old untagged raw exports to use the new explicit total-notebook selection.
Both methods can coexist in one output directory. The total notebook's
`systematics_config` selects `method` and `extraction` per source, requires the
exact matching files, and records each method in provenance. It does not
recompute or fold uncertainties loaded from CSV.

`SYSTEMATIC_Y_RANGE=(0.0,5.0)` sets percent uncertainty plots to the same 0–5%
range for every ptAve interval, in each source notebook and the total notebook.
Change the tuple for another range, or use `None` for automatic limits. Ratio
plot ranges are configured independently. CMS/MPLHEP styling is retained;
folded ratio legends and axes explicitly show the transformation. Beam
orientation remains a comparison-only diagnostic without a systematic estimator.

### Total-systematics presentation and outputs

`04_systematics_total.ipynb` uses the source notebooks' CMS/MPLHEP header,
8-inch geometry, marker palette, typography, and percent uncertainty notation.
Mixed data/MC inputs use `CMS`; MC-only inputs use `CMS Simulation`.
`CMS_HEADER_LEFT` and `CMS_HEADER_RIGHT` explicitly override headers. Source
markers retain fixed colors when a subset is enabled; the total is a prominent
black stepped line with square markers. The legend prefers the shared upper
right position and relocates within the axes when curves or annotations occupy
that space. The compact annotation block likewise moves only when curves occupy
its usual upper-left location. Sample, direction, ptAve, per-jet eta, observable, selection, and
symmetric quadrature convention are annotated from the manifest.

The output root defaults to `output/systematics_total`, overridden by
`DIJET_TOTAL_SYSTEMATICS_OUTPUT_DIR`. Stable directories are
`<root>/<SELECTION>/<DIJET_BINNING>/<full|fb>/`, with figures under `mplhep/`.
Both/single-observable runs use the same locations for the same observable;
there is no `both/` or timestamp directory. `SAVE_PNG` optionally adds PNGs.

Figure/audit stems encode direction, enabled sources, selection, binning,
observable, shared full/F/B fits, construction, extraction, eta and ptAve.
A deterministic `cfg_<12 hex>` suffix identifies all declared source variants
and input-production directories, including pointing reference, weights,
combination, and smoothing; complete details remain in each interval's
`<stem>_provenance.json`. The tag excludes input content hashes and selected
interval lists, so rerunning the same configuration updates its existing files.
A different meaningful variant gets distinct filenames without a new run folder.
`individual_uncertainties/<source>/` archives use the same configuration prefix
to avoid collisions between equally named source CSVs from different productions.
Audit and headerless total CSV formats and numerical combination remain unchanged.

### Optional systematic diagnostic overlays

JER, JEU, pileup, and pointing-resolution expose two independent switches,
both disabled by default: `PLOT_SMOOTHED_VS_UNSMOOTHED` and
`PLOT_BINOMIAL_VS_STANDARD_ERRORS`. Their final diagnostic cells run after
nominal CSV exports. They reuse `python/systematic_diagnostics.py` and do not
change nominal choices, filenames, histograms, or total-systematics inputs.

The smoothing overlay compares the retained final fractional estimate before
smoothing with its outward-running-maximum result. It does not compare fitted
versus raw inputs. If smoothing is nominal, both retained histograms are reused;
otherwise a smoothed diagnostic clone is calculated without making it nominal.

The error-treatment overlay rebuilds variation/default ratios from the existing
projected/normalized inputs with actual ROOT `TH1::Divide` options `''` and `'B'`.
F/B construction stays standard. Each variant uses the selected direct/folded
method, fit/raw extraction, formula, seeds, fit range, weights, source estimator,
and nominal smoothing setting. In raw extraction, and normally with unit fit
weights, these curves coincide because the ratio central values are unchanged.
Option B can change weighted fits, including bin inclusion when it gives zero
errors at unity. These ratios are not demonstrated passed/total efficiencies;
this comparison tests the prescription's effect rather than establishing its
statistical validity. Neither treatment adds shared-event or normalization
covariance.

The figures use percent clones, the configured `SYSTEMATIC_Y_RANGE` (default
0–5%), CMS/MPLHEP styling, and explicit source/observable/context labels.
Diagnostic PDF names append `_diagnostic_smoothed_vs_unsmoothed` or
`_diagnostic_binomial_vs_standard_errors` to the nominal CSV stem; no diagnostic
CSVs are written. Each enabled overlay also saves an MPLHEP PDF in the existing
`mplhep/` subdirectory, even if nominal MPLHEP export is disabled. Retained
`result['diagnostics']` objects expose comparison curves, alternate raw ratios,
fit summaries, and outputs for inspection. Pointing includes CM/full, CM/F/B,
and Lab/full. These diagnostic variations do not establish a covariance model
for a final measurement.

Use `notebooks/05_unfold2D_gen_and_prior.ipynb` to compare nominal Gen dijet
`etaCM` projections with the mixed-Gaussian prior
`hGenDijetPtEtaCMMixedPrior_<eta cut>` in every configured half-open interval
from the selected shared pTave bin set. Producing these optional input
histograms requires configuring the C++ build with `-DDO_MIXED_PRIOR=ON`.
The prior is an equal mixture of a
broad left Gaussian (`mean=-0.5`, `sigma=0.96`) and a narrow right Gaussian
(`mean=0.7`, `sigma=0.64`), formed by reweighting the nominal
`mean=0`, `sigma=0.8` Gen shape. It writes raw weighted-yield and
independently normalized shape overlays with `Mixed prior / Gen` lower panels,
using the shared file resolvers, annotations, ROOT styles, and output helpers.
Set `UNFOLD2D_GEN_PRIOR_OUTPUT_DIR` to redirect PDFs from
`output/unfold2D_gen_and_prior/`. Set `PLOT_RAW_DISTRIBUTIONS = False` to skip
the unnormalized yield canvases while retaining the normalized shape plots, and
set `SAVE_PNG = True` for PNG copies.

All `05_unfold2D*` notebooks expose `PTAVE_BIN_SET`. Select `test` to use
`config.histograms.TEST_DIJET_PTAVE_BINS` or `standard` to use
`config.histograms.DIJET_PTAVE_BINS`; both are interpreted as ordered half-open
intervals. Shared projection, flattening/unflattening, sparse-response assembly,
miss/fake diagnostics, RooUnfold construction, Bayesian execution, ROOT output,
and unfolding plots live in `python/unfolding.py` and
`python/unfolding_plots.py`.

Use `notebooks/05_unfold2D_response_binning.ipynb` (Step 04) to validate the extended response and freeze the
analysis binning. It reads the `hUnfoldingExtended*` families of the direction-specific embedding merges
(`""`, `ControlledSample`, `StudiedSample`, `SmearedGen*`, `JerDefExtra`, eta-cut index 4) through
`python/response_binning.py` and:
- checks the bookkeeping identities: Truth = MatchedTruth + Miss, Measured = MatchedMeasured + Fake, the
  projections of the 5D response, full = controlled + studied, smeared-gen Truth = nominal Truth, the
  direct-fill histograms and the pair-diagnostic classes. Smeared-gen Sumw2 relations are inequalities,
  because Truth, MatchedTruth and Miss are separate fills;
- evaluates the analysis intervals `ANALYSIS_INTERVALS` (default `config.histograms.DIJET_PTAVE_BINS`) and, as a
  diagnostic, the purity rule on native 10 GeV bins from 50 GeV (purity = R_II/M_I with the full measured yield,
  stability = R_II/sum_i R_iI, both >= 0.5, relative stat. error of R_II <= 1%, both directions, no interval
  crossing the trigger boundaries `Thresholds.forced_edges` = 80, 100, 120 GeV);
- builds the extended layout (reco 45-50 GeV row block, one free eta-integrated fiducial gen 40-50 GeV column,
  MC-fixed out-of-selection and below-40 GeV columns), the shared mask (MC n_eff < 25) and the kernel condition
  number;
- estimates the smeared-gen errors in merged reco cells by split-half on the 60/40 event split
  (kappa^2 = sum f(1-f)(A/f - B/(1-f))^2 / sum Sumw2, with the nominal response and gen-only merges as controls).
Configuration: `DIRECTIONS`, `ANALYSIS_INTERVALS`, `THRESHOLDS`, `MIN_CELL_NEFF`, `REPRESENTATIVE_INTERVALS`, `INPUT_OVERRIDES`,
`SAVE_PNG` (default `True`). Outputs: `output/unfolding2D_tests/response_binning/<date>/` with PDF+PNG figures,
`step04_response_binning.json` (analysis and rule edges, mask, metrics, provenance) and a ROOT archive.

Use `notebooks/05_unfold2D_mc_closure.ipynb` (Step 05) for the MC closure of the 2D unfolding on the Step 04
layout (`python/mc_closure.py`, plots in `python/mc_closure_plots.py`):
- model: free columns = kept reported cells + one eta-integrated gen 40-50 GeV column, MC-fixed background, the
  Step 04 mask symmetrised in eta; D'Agostini without smoothing (`mc_closure.unfold`, same recursion as
  `dijet_eta_unfolding.iterate`, with the exact Jacobian);
- training = controlled half, test = studied half, exposure (1-f)/f with f = 0.6 and its binomial uncertainty;
- uncertainties: measurement (Jacobian), response statistics (replicas of the nominal training family, scaled
  Poisson per cell), exposure; the same-event comparison subtracts the reco-truth correlation;
- toys: MC folding shape with per-row weights from one data integral per trigger stream;
- tests T1-T8 (technical and split closure, smeared-gen response, noise-free stress tests, reco 45-50 GeV refold,
  paired replica-toy pulls and coverage, regularisation scan, bottom line), prior variations and limiting cases.
Configuration: `DIRECTIONS`, `ANALYSIS_INTERVALS`, `CONFIG` (`k_max`, `n_replicas`, `n_toys`, seeds), the acceptance
thresholds, `INPUT_OVERRIDES`, `SAVE_PNG`. Outputs: `output/unfolding2D_tests/mc_closure/<date>/` (PDF+PNG, `step05_mc_closure.json`,
ROOT archive with unflattened 2D histograms and the covariance).

**Unfolding test outputs (`output/unfolding2D_tests/`, since 2026-12-10).** One subdirectory per test:
`technical_closure/<date>/` (`05_unfold2D_technical_closure.ipynb`), `physical_closure/<date>/`
(`05_unfold2D_closure_step2.ipynb`), `split_sample_closure/<date>/` (`05_unfold2D_closure_split.ipynb`),
`regularization_per_orientation/<date>/` (`05_unfold2D_closure_step3.ipynb`), `regularization_joint/<date>/`
(`05_unfold2D_closure_step3_joint.ipynb`), `fiducial_response/<date>/` (`05_unfold2D_fiducial_response.ipynb`: purity, RooUnfoldBayes on the matched fiducial response, efficiency), `closure_gallery/<date>/` (`05_unfold2D_closure_gallery.ipynb`: reco, forward-folded, unfolded and gen for B_CR, B_G4 and fiducial at every closure step, response matrices; figures in the style of `02_mc_data_vz_reweighting.ipynb`), `extended_vs_fiducial/<date>/` (`05_unfold2D_extended_vs_fiducial.ipynb`: data unfolded with both responses; extended engine chosen with `UNFOLD_ENGINE`, `python/unfold_engine.py`), and the earlier `mc_closure/`, `response_binning/`, `validation/`,
`dijet_unfolding_study/`, `unfolding_audit_2026-11-11/` and `correction_study_2026-11-11/` (one-off study,
`review/UNFOLDING_CORRECTION_STUDY_2026-11-11.md`). `MANIFEST.md` there lists the old and new paths. The
outputs of `05_unfold2D_basics`, `05_unfold2D_regularization`, `05_unfold2D_regularization_tutorial`,
`05_unfold2D_data`, `05_unfold2D_studied_to_controlled` and `05_unfold2D_gen_and_prior` stay in their own
directories.

Use `notebooks/05_unfold2D_basics.ipynb` to construct a flattened dijet
`pTave`-eta response and run a Bayesian RooUnfold closure test for the configured
MC sample using the eta-dependent JER-default measured distribution and its
corresponding response, miss, fake, and pair-classification objects. Misses are
handled with an explicit factorization: the measured distribution is multiplied
bin by bin by the MC matched-reco/inclusive-reco purity, the signal-only result
is unfolded with the matched migration response, and the unfolded matched-truth
distribution is divided bin by bin by the MC matched-truth/inclusive-truth
efficiency. The notebook retains the conventional RooUnfold fake/miss treatment
as a validation reference and writes a direct comparison of the two methods.
This factorization keeps all pTave-eta migrations and is valid when simulation
describes the reco-bin purity and truth-bin efficiency. Zero-efficiency bins
with nonzero unfolded content or error stop the workflow.
A populated training-truth bin with a zero response column can nevertheless
remain silently zero; it is unmeasured, not a measured zero. Empty training-reco
bins likewise receive zero purity, even for populated data. Inspect support
before interpreting outputs. Mask or explicitly constrain unsupported bins
before reporting an inclusive truth result; these workflows do not supply
a validated extrapolation for zero-response bins.

The basics, data, and studied-to-controlled notebooks rebuild the dijet
forward/backward ratio for each selected correction chain and pTave interval.
The standalone comparisons show original Reco, unfolded, and Gen (MC Gen for
data). Each curve divides unnormalized positive-η yields by their reflected
negative-η partners with ROOT independent errors. The
`controlled_corrections/*_forward_backward.root` archive stores the ratios,
both folded yields, and the bins with zero backward yield or unsupported
truth partners. Those ratio bins are omitted from the figures.

Purity and efficiency
are treated as response inputs; their finite-MC uncertainty must be assessed
with response variations or toys rather than added again during each bin-wise
operation. The notebook writes the
flattened input spectra, response and miss/fake diagnostics, unfolded result,
closure ratios, covariance matrix, serialized response, and configuration
metadata to
`output/unfold2D/<generator>_<direction>_unfold2D_jerDefExtra_eta_<cut>_iter_<iterations>.root`.
`GENERATOR` accepts `embedding`, direction-aware `pythia`, or `pythia_cp5`.
For CP5, any leftover pPb `DIRECTION` value is automatically normalized to
`pp`. The CP5 response defaults to
`pythia/cp5tune/HiForestMiniAOD_hist.root` and can be overridden with
`CP5_UNFOLDING_FILE`.
Set `DIJET_UNFOLD2D_OUTPUT_DIR` to redirect these generated artifacts without
editing the notebook configuration.
Set `COMPARISON_TARGET` to `gen` or `ref` to choose the denominator and target
shown in the flattened and per-pTave closure plots. This is a comparison-only
choice: the RooUnfold response, training truth, inefficiency, and Bayesian prior
remain Gen-based. The Ref option loads and projects `hRefDijetPtEtaCM_<eta cut>`.
Set `PLOT_MISS_AND_FAKES` to include or suppress Miss and Fake curves and their
legend entries in the projection and flattened diagnostic plots; it does not
disable their use in constructing or validating the correction factors and the
reference unfolding response.
Because the basics notebook uses its response-training sample as pseudo-data,
the factorized reco input, response prior, and Gen target are algebraically
consistent. Its unfolded/Gen and refolded/reco ratios should therefore be unity
to numerical precision. This is a technical identity check, not an independent
closure test. Exact closure also requires support in every populated truth bin.
The projection/response diagnostics are produced for every configured pTave
interval; the flattened-response and final closure canvases are also saved as
PDFs in the same directory. For every pTave interval, the notebook extracts the
unfolded eta distribution, overlays it with the original gen and reco
projections, and plots reco/gen and unfolded/gen ratios. It also writes explicit
per-interval panels for purity versus efficiency, inclusive versus
purity-corrected reco, and matched versus efficiency-corrected unfolded yields.
All dijet-distribution panels use linear y axes and comparison panels include a
ratio to their named nominal curve.
Those component and ratio histograms are stored in the ROOT output. Unfolding
plots use the semantic styles from `python/root_style.py`: gen blue, reco red,
miss orange, fake green, and unfolded black. Set `SAVE_PNG = True` in the
notebook configuration to also write matching PNG files.

Before constructing `RooUnfoldResponse`, the notebook scales cloned truth,
measured, and response histograms by the common `RESPONSE_SCALE`. This keeps
small weighted response entries above RooUnfold's absolute matrix-sanitization
threshold. The unfolded histogram is scaled back by `1/RESPONSE_SCALE`, and its
covariance by `1/RESPONSE_SCALE^2`, before results are plotted or written.

Use `notebooks/05_unfold2D_studied_to_controlled.ipynb` for the independent
subsample closure test. It constructs the response, inefficiency, and fake
contribution exclusively from the reproducible 60% controlled MC subsample,
then unfolds the JER-default reconstructed distribution from the complementary
40% studied subsample and compares it with studied Gen truth. It applies the
controlled matched-reco/inclusive-reco purity to studied reco, unfolds with the
controlled matched-event migration response, and divides by the controlled
matched-truth/inclusive-truth efficiency. The conventional RooUnfold fake/miss
treatment is retained as a validation reference. The producer keys
`hRecoDijetPtEtaCMJerDefUnfoldControlledSample_<eta cut>` and
`hRecoDijetPtEtaCMJerDefUnfoldStudiedSample_<eta cut>` use the same data-driven
JER-smeared reconstructed coordinate as the controlled response matrix. Configure
`PLOT_MISS_AND_FAKES` to show or hide controlled Miss/Fake diagnostics and use
`DIJET_UNFOLD2D_STUDIED_CONTROLLED_OUTPUT_DIR` to redirect output from
`output/unfold2D_studied_to_controlled/`.
The controlled-to-studied workflow also plots every factorized correction step
in each pTave interval: correction factors, studied inclusive and
purity-corrected reco, matched unfolded, and efficiency-corrected unfolded.
The reconstructed AK4 jets use the data-driven default JER smearing. The
flattened space is restricted to the
configured eta acceptance on both response axes and all spectra. Standard
contiguous pTave bins are the default; the gapped test bins are only a quick
execution check. Before unfolding, a separate accounting check verifies that
each controlled truth/reco marginal equals its matched response projection plus
the effective miss/fake component. Because effective components are derived by
subtraction, this identity does not independently validate stored producer
miss/fake counts; see the audit for the required full-domain check.
A separate diagnostic canvas distinguishes
explicit selection/matching failures, pTave-boundary migrations, and the
effective response components. The response, purity, efficiency, misses, fakes,
and their diagnostics remain controlled-sample-only; studied objects supply
only the independent measured input and closure truth. The configured Bayesian
iteration count remains fixed for this workflow. The flattened controlled response matrix
is also saved by itself as `<output tag>_response_matrix.pdf` with a logarithmic
color scale; the matrix histogram remains stored in the ROOT output.
Eta-range restriction uses inclusive bin centers. Consequently, after eta
rebinning a bin spanning 1.8--2.0 (center 1.9) is retained for an acceptance
ending at 1.9, consistently for projections and both response axes.
Before unfolding, the notebook also saves one two-panel comparison per pTave
interval: controlled versus studied Gen shapes and controlled versus studied
reco shapes. Each displayed histogram is cloned and independently normalized
as `1/N dN/detaCM` using its bin widths, leaving all response and unfolding
inputs unchanged. Legends explicitly identify controlled/studied Gen or Reco. Lower
panels on the same canvas show the studied/controlled ratios with independently
propagated histogram uncertainties. The normalized comparison histograms and
ratios are stored in the notebook ROOT output.
The independent studied closure is not expected to be exactly unity in every
bin. Controlled and studied samples contain different weighted-event
fluctuations. Iterative Bayesian regularization also produces a bias--variance
tradeoff: increasing iterations generally improves refolded/reco agreement
while amplifying fluctuations and potentially worsening unfolded/studied-Gen
agreement. Both notebooks print an integral ratio, a yield-weighted L1
difference over all bins, and a mean relative difference over populated bins.
These summaries prevent nearly empty bins with unstable ratios from dominating
the closure interpretation.
The notebook also forward-folds the unfolded studied spectrum through the
controlled response and compares it with studied reco in flattened global bins
and in every pTave interval. Miss fractions persist through the controlled
response efficiency. Fake fractions are transferred bin by bin by multiplying
the folded matched-reco prediction by the controlled fake/matched-reco ratio;
no controlled/studied sample-size normalization is applied. The folded signal,
transferred fake component, total forward-folded spectrum, and
forward-folded/reco ratios are stored in the ROOT output; the fake-handling
decision is recorded in its metadata. `RECO_TO_GEN_RATIO_OPTION`,
`UNFOLDED_TO_GEN_RATIO_OPTION`, and `FORWARD_FOLDED_TO_RECO_RATIO_OPTION`
independently select ROOT standard (`''`) or binomial (`'B'`) displayed ratio
errors for flattened and per-pTave comparisons; the selected options are saved
in the ROOT metadata. The defaults are independent errors: unfolded/Gen and
refolded/Reco are not binomial efficiencies. These display uncertainties omit
shared-event covariance, which needs a separate correlated study.

The recommended unfolding validation order is:

1. Run `05_unfold2D_basics.ipynb` as a same-sample technical closure check.
2. Run `05_unfold2D_studied_to_controlled.ipynb` as the independent 60/40 MC
   closure test.
3. Inspect the prior deformation with `05_unfold2D_gen_and_prior.ipynb`.
4. Run `05_unfold2D_regularization.ipynb` to study the Bayesian iteration count.

Use `05_unfold2D_regularization_tutorial.ipynb` when teaching or auditing that
last step. Its twelve numbered stages plot the flattened response matrix and,
for every configured pTave interval, the response-training Gen and Reco
marginals, purity and efficiency, self-normalized toy truth, toy-truth/prior
shape comparison, globally rescaled truth and its forward-folded partner, the
experimental-error transfer, selected toys before and after smearing,
iteration-by-iteration unfolded comparisons to both truth roles, regularization
metrics, and the selected-iteration comparisons. `SELECTED_TOY_NUMBERS` uses
one-based labels and defaults to toys 1, 3, and 5; the same pseudo-experiments
are reused downstream. `DISPLAY_ITERATIONS` selects the iteration curves shown
before the complete sequential scan. Every per-pTave canvas carries an in-frame
interval annotation. Every multi-distribution comparison includes a lower ratio
panel to its explicitly identified nominal curve, using independent-error
propagation. Dijet pseudorapidity distributions use linear y axes; only the
bias--variance--MSE summary retains its configurable logarithmic scale. The
tutorial never loads the compiled parallel regularization backend.

The production regularization notebook writes the same twelve diagnostic
stages as the tutorial while retaining its compiled ensemble scan. Zero-based
`SELECTED_TOY_NUMBERS` defaults to `(0, 2, 4)`, corresponding to tutorial toys
1, 3, and 5, and is reused for unsmeared, smeared, iteration-comparison, and
optimal-iteration plots. `DISPLAY_ITERATIONS` controls only the displayed
selected-toy curves; the statistical scan still evaluates every iteration.

The regularization notebook uses the same factorized unfolding convention as
the closure notebooks and separates two truth roles explicitly.
`RESPONSE_DATASET`, `RESPONSE_DIRECTION`, and `RESPONSE_FILE_STEM` select the
MC that constructs the response matrix, purity, efficiency, and RooUnfold
Bayesian prior. `TOY_TRUTH_MODEL` independently chooses the known truth that is
forward-folded to generate pseudo-data: response-sample nominal Gen
(`response_gen`), the response-sample `mixed_prior`, direction-aware
`embedding` or `pythia`, standalone `pythia_cuep8m1`, full or standalone CP5
(`pythia_cp5` or `pythia_cp5_standalone`), a completely `custom` input, or
`gaussian` in the production notebook.
`TOY_TRUTH_DIRECTION` selects the pPb orientation and is automatically
normalized to `pp` for standalone tune inputs.
`UNFOLD2D_TOY_TRUTH_FILE` optionally overrides the resolved file, and
`UNFOLD2D_TOY_TRUTH_HISTOGRAM` overrides the default
`hGenDijetPtEtaCM_<eta-cut-index>` key. Set `TOY_TRUTH_MODEL='custom'` with the
file override to use any compatible TH2 truth distribution. The production
notebook records both overrides in its ROOT metadata; the tutorial separates
output directories by truth model and effective direction.
This choice does not replace RooUnfold's response-training Bayesian prior.
The CP5 option reads `CP5_TOY_TRUTH_HISTOGRAM` from `CP5_TOY_TRUTH_FILE`. The
Gaussian option generates only the eta shape; its pTave marginal is copied from
the configured response generator using `GAUSSIAN_PT_SOURCE_ETA_CUT_INDEX`.
Both regularization notebooks default to standalone CUEP8M1 toy truth
(`TOY_TRUTH_MODEL = 'pythia_cuep8m1'`) and the standard-acceptance
`hGenDijetPtEtaCM_4` truth histogram. The full scan defaults to 1000 toys and
15 Bayesian iterations; the tutorial uses 50 toys and six iterations. Both
use random seed 12345.
`UNFOLD2D_RESPONSE_DIRECTION` can override the configured `combined`,
`Pbgoing`, or `pgoing` response direction. The response direction controls the
migration matrix, misses, fakes, purity, efficiency, and Bayesian prior. Both
regularization notebooks deliberately keep `STITCHING_DIRECTION = 'combined'`:
the combined data provide the common MB exposure and per-bin relative
statistical precision, independently of the selected response direction.
`RESPONSE_DATASET` selects `embedding`, `pythia`, or `pythia_cp5`, while
`RESPONSE_VARIANT` selects one coherent stored response set:
`nominal` (the default), `jer_def_extra`, `controlled`, or `studied`. Each
variant switches the training truth, reconstructed spectrum, migration matrix,
misses, and fakes together. In particular, `nominal` uses
`hRecoDijetPtEtaCMJerDefUnfold_*`, while `controlled` and `studied` use their
corresponding `hRecoDijetPtEtaCMJerDefUnfoldControlledSample_*` and
`hRecoDijetPtEtaCMJerDefUnfoldStudiedSample_*` spectra. These are the
first-round default-JER reconstructed distributions used to fill the matching
response objects; `jer_def_extra` analogously uses
`hRecoDijetPtEtaCMJerDefExtraUnfold_*`. The variant is included in
full-notebook output and cache tags and in the tutorial output directory,
preventing results from different response definitions from overwriting or
reusing one another.
Output and cache names explicitly contain both `response-...` and
`toytruth-...` tags, and figures repeat both roles in their annotations. The
notebook forward-folds the selected toy truth with the inclusive response and
restores fakes through the binwise response-MC fake/matched-reco ratio. It does
one global exposure normalization before constructing the toys. The direct
MinimumBias--Jet60 overlap range is read from the validated trigger-stitching
artifact. The ratio of the MinimumBias data yield to the unscaled forward-folded
toy yield in that range multiplies the complete toy truth once. The notebook
then forward-folds the scaled truth; it does not tune individual pTave blocks.
The original truth, scaled truth, reference projection, two normalization
integrals, and global scale factor are stored in the ROOT output and metadata.
The compact `test` binning cannot resolve the 90--140 GeV overlap boundary; for
that code-check mode only, normalization falls back to its complete
MinimumBias-assigned interval and records that provenance explicitly.

### Statistical-uncertainty propagation

Trigger-stitched experimental distributions contribute their **relative per-bin
statistical uncertainties**. For reconstructed bin `i` assigned to trigger `T`,
let the unstitched data content and statistical error be `d_i` and `delta_i`,
and let the cumulative stitching weight be `w_T`. ROOT scaling gives stitched
content `D_i = w_T d_i` and error `Delta_i = w_T delta_i`, so the fractional
statistical uncertainty is

```text
r_i = Delta_i / abs(D_i) = delta_i / abs(d_i).
```

The common stitching weight cancels in the ratio. The fractional uncertainty is
then transferred to the independently normalized forward-folded toy mean:

```text
content_i = mu_i = forward_fold(toy_truth)_i
error_i   = sigma_i = abs(mu_i) r_i.
```

The stitched content `D_i` supplies the single global MinimumBias exposure
factor described above but does not reshape individual pTave blocks. With the configured
`EMPTY_DATA_UNCERTAINTY_POLICY = 'nearest_in_pt_block'`, a populated MC bin with
no usable data uncertainty copies `r_i` from the nearest populated data bin in
the same pTave block. Ties select the lower global eta bin, and the search never
crosses a pTave boundary. The workflow raises if an entire pTave block has no
data bin with positive content and positive statistical error. A source content
no larger than `TOY_EXPECTATION_ZERO_RELATIVE_TOLERANCE` times the largest
source bin is treated as numerical zero and set exactly to zero together with
its error.

A seeded common ensemble of `N_TOYS` inclusive-reco histograms is generated
with `x_i ~ Normal(mu_i, sigma_i)` for bins with nonzero original expectation.
Originally empty bins remain exactly zero. For populated bins, non-positive
Gaussian draws are rejected and redrawn until a positive dijet yield is
obtained. Only the bin contents fluctuate, while every toy retains the data
error `sigma_i`. Each toy is multiplied by full-MC purity,
unfolded with the matched-only response and its response-training Bayesian
prior, and divided by response-MC efficiency before its bias and variance are
evaluated against the known toy truth.
Before those errors are copied, every experimental trigger TH2 is multiplied
by its cumulative MinimumBias-scale weight from the provenance-compatible JSON
written by `06_data_trigger_stitching.ipynb`; ROOT scales its stored `Sumw2`
errors at the same time. The notebook requires exactly one JSON matching the
configured data direction, jet selection, dijet CM observable, eta projection,
and dijet eta-cut index. Set `TRIGGER_STITCHING_WEIGHTS_FILE` to select an
explicit artifact when needed. Stitching-weight uncertainties are correlated
normalization uncertainties and are recorded in metadata rather than added as
independent eta-bin statistical errors. The artifact path, tag, cumulative
weights, and histogram keys participate in cache validation, so an unstitched
or differently stitched toy cache is not reused.
The default `RESAMPLE_NEGATIVE_TOY_BIN = True` rejects non-positive Gaussian
draws in populated bins and redraws until each value is positive. This is a
lower-truncated Gaussian: for bins with small `mu_i/sigma_i`, the realized toy
mean and variance need not equal the nominal `mu_i` and `sigma_i^2`. Setting it
to `False` restores the strict bin-level stop controlled by
`STOP_ON_NEGATIVE_TOY_BIN`. `PTAVE_BIN_SET = 'test'` is a
fast workflow check, while `standard` is the intended analysis binning.
All response-MC, toy-truth, sparse-response, and data projections use the same configured
eta acceptance, expanded to complete histogram-bin edges when necessary. The
broad test intervals use MinimumBias for 50--100 GeV, Jet80 for 100--180 GeV,
and Jet100 above 180 GeV; the standard intervals retain the finer established
trigger transitions.

Purity, response, and efficiency are fixed in this statistical ensemble. Their
own uncertainties, the uncertainty of the stitching weights, and other
systematic uncertainties are not sampled. Nevertheless, the data statistical
fluctuation in each toy is numerically propagated through the fixed purity
correction, Bayesian migration, and efficiency correction before the ensemble
moments are calculated.

For every iteration, bin `i` uses
`bias_i = mean(unfolded_i) - toy_truth_i`, unbiased toy variance with the `N_TOYS-1`
denominator, and `MSE_i = bias_i^2 + variance_i`. The notebook plots averages
of these per-bin quantities in both absolute and truth-relative form; it never
**Mean metric** is `(1/N_bins) sum_i q_i` and retains yield-squared units. The
**Mean fractional metric** is `(1/N_valid) sum_i q_i/toy_truth_i^2`; it is
dimensionless and gives each valid bin equal fractional weight rather than
applying one global normalization to the absolute mean. Equal eta-bin widths
need no additional correction. `REGULARIZATION_SELECTION_MODE = 'absolute'`
is the default, so the recommended iteration preserves the intended larger
contribution from bins with larger absolute discrepancies. Set it to `relative`
when typical fractional per-bin performance is the desired objective, or to
`both` to report and store both minima. Because later closure and output code
requires one iteration, `both` uses the absolute minimum as that primary result.
Bins with zero or negligible toy truth
are reported and excluded from relative summaries. The first minimum of the global
configured MSE is reported as the recommended iteration count.

For the matched-only migration matrix, let `R_ij = P(reco i | truth j)` and let
`pi_j^(0)` be the normalized response-training truth prior. For toy `k`, Bayesian
step `n` calculates

```text
d_i^(n)   = sum_l R_il pi_l^(n-1)
B_ji^(n)  = R_ij pi_j^(n-1) / d_i^(n)
u_j^(k,n) = sum_i B_ji^(n) m_i^(k)
pi_j^(n)  = u_j^(k,n) / sum_l u_l^(k,n).
```

Zero-denominator reconstructed bins contribute zero. The unfolded matched-truth
content `u_j` is divided by the separately derived inclusive-truth efficiency
before entering the toy moments. The compiled backend performs this recurrence
from step 1 through `MAX_ITERATIONS` once per toy. At every step it accumulates
`S_jn = sum_k u_j^(k,n)` and `Q_jn = sum_k (u_j^(k,n))^2`; the mean and unbiased
variance follow from `S/K` and `(Q - S^2/K)/(K-1)`. This is algebraically the
same content calculation as the validated RooUnfold path, but avoids restarting
the first `n-1` updates when requesting result `n` and never constructs unused
per-toy covariance matrices.
Each worker thread accumulates partial `S` and `Q` arrays for its disjoint toy
chunk. These raw partial moments are summed over all workers first, in a fixed
worker order. Only then are the mean, unbiased variance, bias squared, and MSE
calculated using the total `K = N_TOYS`. The code does not calculate per-worker
metrics or average worker variances, which would give an incorrect result when
chunk sizes differ and would omit between-chunk mean fluctuations.

A minimum at iteration 1 or `MAX_ITERATIONS` is a boundary result, not evidence
that the physical optimum has been located. In particular, if the selected
minimum equals `MAX_ITERATIONS`, the configured scan cannot distinguish a true
minimum there from an MSE curve that is still falling or will turn later. Keep
the same seed, toys, response, truth, binning, and selection metric, increase
`MAX_ITERATIONS`, and rerun until the preferred minimum is interior with scan
points on its higher-iteration side. If it remains at the new upper boundary,
extend again. Changing any other configuration changes the statistical study
and is not a pure extension. This recommendation is conditional on the selected
response, toy truth, binning, and data uncertainty model.
`LOG_REGULARIZATION_METRICS_Y = True` uses logarithmic y axes
for the global and optional per-pTave Bias-squared, Variance, and MSE comparison
canvases; set it to `False` for linear axes. The legacy backend performs
`N_TOYS * MAX_ITERATIONS` separate RooUnfold calls. The default compiled C++17
backend instead advances every toy through the full iteration range once and
parallelizes toy chunks over `REGULARIZATION_SCAN_WORKERS`; zero selects the
available hardware threads. Build it with `cmake -S hist_analysis/cpp -B
build/regularization-scan -DCMAKE_BUILD_TYPE=Release` followed by `cmake --build
build/regularization-scan --parallel`. The bridge also accepts
`JETANALYSIS_REGULARIZATION_SCAN_LIBRARY` for a nonstandard library location.
Both backends skip per-toy covariance construction by default because those
matrices do not enter ensemble bias or variance. The selected final unfolding
still calculates and stores its full covariance. Set
`CALCULATE_TOY_COVARIANCE = True` in the notebook only when per-toy covariance
construction is explicitly needed by the legacy backend; it substantially
increases runtime. The compiled backend returns metric moments rather than all
unfolded histograms, so `STORE_ITERATION_DISTRIBUTIONS` must be `False`; select
the legacy backend for the optional complete unfolded-toy archive. Outputs are written
below `output/unfold2D_regularization/`; set
`DIJET_UNFOLD2D_REGULARIZATION_OUTPUT_DIR` to redirect them.
Every generated filename includes `_toyseed_<TOY_ENSEMBLE_RANDOM_SEED>`. With
`USE_INTERMEDIATE_CACHE = True`, the inclusive-reco toy distributions and all
per-iteration mean, bias, bias-squared, variance, and MSE distributions are
stored as compact ROOT caches beneath `output/unfold2D_regularization/intermediate/`.
With the legacy backend and `STORE_ITERATION_DISTRIBUTIONS = True`, a separate,
potentially large ROOT file also records the eta projections, flattened training inputs,
response matrix and accounting diagnostics, purity and efficiency, forward-fold
components, inclusive and purity-corrected toys, every efficiency-corrected
unfolded toy grouped by iteration, and every metric distribution. This is the
complete reproducibility input for the metric calculation; eta slices of a
flattened result can be recovered from its documented pT-block layout.
Cache metadata includes input-histogram fingerprints, binning, correction
factors, toy settings, iteration range, and seed. Compatible caches are loaded
on rerun, skipping toy generation and completed RooUnfold scans. An atomic scan
checkpoint is replaced after every completed Bayesian-iteration scan point. If
execution stops, the next run resumes at the following iteration. When complete
iteration distributions are enabled, their temporary ROOT archive is flushed
at the same boundary and must agree with the metric checkpoint before that
prefix is reused. Mismatched caches are regenerated, and a partial iteration is
never advertised as complete.
Because `MAX_ITERATIONS` participates in cache metadata and filenames, extending
the range creates a distinct scan cache rather than silently treating a shorter
boundary-limited result as complete.
The scan always unfolds and evaluates the complete flattened distribution.
Optional per-pT metric figures are diagnostic slices of the global-bin results
and never select independent iteration counts.
After selecting the global iteration count, the notebook always unfolds the
configured `ETA_COMPARISON_TOY_NUMBERS` at that iteration and deconvolutes the
target truth, mean unfolded ensemble, and selected unfolded toys into the
original pTave blocks. One unnormalized eta overlay and unfolded/truth ratio is
written per pTave interval. These projected histograms and ratios are also
stored in the final ROOT output; the iteration choice remains global.
The inspection cell below the scan accepts a zero-based toy model number, a
tuple of Bayesian iterations, and a stored random seed. It reads the complete
distribution ROOT file without unfolding again, reconstructs each pTave eta
distribution, and writes separate target-truth/unfolded overlays and
unfolded/target-truth ratio canvases. All overlay curves and ratios use markers
with `E1` uncertainty bars; the regularization notebook does not use ROOT's
line-only `HIST` drawing option for overlays.
A second inspection cell accepts a seed and a tuple of zero-based toy numbers.
It compares the stored inclusive-reco toy fluctuations with their common
forward-folded expectation and draws the toy/expectation ratio for every pTave
eta interval, again without generating or unfolding toys.

Use `notebooks/05_unfold2D_mc_direction.ipynb` for cross-direction or
cross-generator closure tests. `RESPONSE_DATASET`/`RESPONSE_DIRECTION` select
the coherent response, Gen, Reco, miss, and fake training set, while
`UNFOLD_DATASET`/`UNFOLD_DIRECTION` independently select the MC Reco spectrum
to unfold and the Gen truth used for closure. Each dataset accepts `embedding`,
`pythia`, or `pythia_cp5`; CP5 direction settings are automatically normalized
to `pp`. Its primary result uses the same
purity, matched-migration, and efficiency factorization as
`05_unfold2D_basics.ipynb`; the conventional inclusive RooUnfold fake/miss
result is retained as a saved validation object. The notebook uses the same
flattened bin mapping, RooUnfold response scaling, covariance, plotting styles,
and ROOT output objects as `05_unfold2D_basics.ipynb`. Truth, reconstructed,
miss, fake, and both response axes are restricted to the configured eta
acceptance before flattening; full-axis empty bins are not part of the
efficiency correction. Its output tag
records both the response-training and test directions. Configure
`FLATTENED_RATIO_TO_GEN_Y_RANGE` and `ETA_RATIO_TO_GEN_Y_RANGE` to set the
ratio-to-gen y-axis ranges for the flattened closure and per-pTave eta panels,
respectively. Set `DRAW_GRID` to enable or disable grid lines on all diagnostic
and closure canvases.

Use `notebooks/06_data_jet_distributions.ipynb` and
`notebooks/06_data_dijet_distributions.ipynb` for trigger-by-trigger
reconstructed-data beam-orientation checks. Set `SELECTION` to `jetId`,
`trkMax`, or `noSel`; the notebooks resolve the matching combined, Pb-going,
and p-going ROOT files for MinimumBias, Jet60, Jet80, and Jet100. Combined
filenames are `<trigger>_ak4_<selection>.root`; direction-specific filenames
are `<direction>/<trigger>_<direction>_ak4_<selection>.root`, with lowercase
trigger stems (`mb`, `jet60`, `jet80`, and `jet100`). For each trigger they draw raw two-dimensional maps in
the unflipped-Lab, flipped-Lab, and CM frames, using one common z-axis range for
all three orientations. The inclusive-jet notebook also draws selected raw-pT
versus unflipped detector-eta diagnostics from
`hRecoInclusiveJetRawPtEtaLabUnflipped`. They overlay pT or pTave spectra and
normalized eta projections with Pb-going/combined and p-going/combined ratio
panels. The pT
spectra are normalized in the configured 110--130 GeV interval. The dijet
notebook uses bin-width normalization for true unit-area `1/N dN/deta`
densities and also folds each raw CM eta projection into an unnormalized
Forward/Backward ratio, overlays the three orientations, and plots the
Pb-going/combined and p-going/combined F/B ratios with independent-error
propagation. Its eta projections are displayed through the configured eta cut
plus 0.1, and a final section collects the 16 selected intervals into two
legend-free square 4x4 figures: one for combined-orientation normalized CM
shapes and one for combined-orientation F/B curves. Inclusive-jet
and dijet projection intervals are independently configurable for MinimumBias,
Jet60, Jet80, and Jet100; inclusive-jet pT spectra also have a configurable eta
selection. In the inclusive-jet notebook, set `ETA_DISPLAY_RANGE` to limit the
eta axis and `ETA_Y_RANGE` to set a common y-axis range for the normalized eta
orientation overlays; leave either as `None` for the full axis or automatic
scaling. For every trigger and pT interval, the notebook also overlays the
Pb-going and p-going unflipped-Lab corrected/raw eta-yield ratios. These use
independent-error propagation and are displayed within
`CORRECTED_RAW_RATIO_RANGE`; a lower panel compares Pb-going to p-going within
`CORRECTED_RAW_DIRECTION_RATIO_RANGE`. Set `PPB_DATA_DIR`,
`DATA_JET_OUTPUT_DIR`, or `DATA_DIJET_OUTPUT_DIR` to override input and output
locations.

Use `notebooks/06_data_trigger_stitching.ipynb` to extract multiplicative
MinimumBias-scale weights for the MinimumBias, Jet60, Jet80, and Jet100 data
streams. The default projects `hRecoInclusiveJetPtEtaLab` over the half-open
range `-1.6 <= eta_Lab < 1.6`; `OBSERVABLE` and `FRAME` select inclusive jets
or dijets in Lab or CM coordinates. For dijets, `DIJET_ETA_CUT_INDEX` selects
the production-level single-jet acceptance, while `PROJECTION_ETA_RANGE`
selects the dijet-axis interval used for the pTave projection. The notebook
matches Jet60 to MB in 90--140 GeV, Jet80 to Jet60 in 110--180 GeV, and Jet100
to Jet80 in 130--200 GeV using ratios of unnormalized overlap integrals with
independent statistical-error propagation. It writes raw and rescaled adjacent
trigger comparisons, a final four-trigger overlay with ratios to MB, and the
local and cumulative weights in JSON and CSV beneath
`output/data_trigger_stitching/`. Every artifact filename records the data
direction, jet selection, observable, frame, projected eta range, applicable
dijet jet-eta cut, and all three trigger-matching ranges. The CSV repeats that
provenance in flat columns alongside the histogram keys, overlap integrals,
local factors, and cumulative MB-scale weights. Set
`DATA_TRIGGER_STITCHING_OUTPUT_DIR` to redirect those outputs.

For `DIRECTION = 'combined'`, the unfolding notebook reads
`<generator>/<generator>_<stem>.root`. For `pgoing` or `Pbgoing`, it reads
`<generator>/<direction>/<generator>_<direction>_<stem>.root`, matching the
production output naming convention.

Use `notebooks/03_mc_dijet_reco_to_gen_closures.ipynb` for the configurable
counterpart of `macro/plotMcClosures.C::plotDiJetClosures`. It projects the selected dijet
intervals from `config.histograms.DIJET_PTAVE_BINS` for every selected eta-cut index. It
compares full eta shapes to nominal Gen and compares forward/backward ratios to
the Gen forward/backward ratio. Before normalizing the shapes, it also writes a
raw-yield overlay of Reco, matched Ref, and Gen. The raw yields, normalized
shapes, and forward/backward ratios each have a separate comparison-to-Gen
figure. `NORMALIZATION='integral'` produces fractions per bin whose
bin-content sum is one; `bin_width` produces a density whose bin-width-weighted
integral is one. Projection normalization uses ROOT `TH1::Scale`, while
forward/backward and closure ratios use ROOT `TH1::Divide`. Forward and backward
inputs are not normalized before division.

Reco uses filled red circles, Ref open blue circles, and Gen filled green
upward triangles. Optional RefSel uses filled magenta downward triangles. Ratios to Gen
use the numerator's style, and eta-cut overlays distinguish cuts by line style.
Additional curves can be added by supplying their full CM
key template. Legacy Forward/Backward fields in `DijetClosureCurve` are accepted
for calling compatibility but are ignored. Signed-eta distributions and their
ratios show the whole histogram bins that overlap the selected jet eta
acceptance. F/B figures show absolute eta up to 0.1 beyond the
selected eta cut, and eta-cut overlays use the largest selected cut. Full-shape
ratio limits, F/B limits, and F/B double-ratio
limits are configured separately.
The annotation shows the generator alone for combined data, and appends
`p-going` or `Pb-going` for the corresponding directional sample.
It also records the levels, CM frame, pTave interval, jet eta
acceptance, leading/subleading thresholds, and delta-phi requirement. The ROOT
Forward/Backward ratios always use independent error propagation; ROOT's
binomial division option is invalid because Forward and Backward are separate
weighted populations. Options for subsequent closure ratios are configured
separately and may use binomial propagation only when their numerator is a
statistical subset of the denominator.

The PDF basenames have the form
`<generator>_<direction>_<observable>_etaCM_<eta*10>_ptave_<low>_<high>_<panel>`,
where the observable is `full_raw`, `full`, or `fb` and the panel is
`distributions` or `ratios_to_gen`. The output manager adds the selection
identity and keeps filenames stable within the dated renderer directories.

Standalone closure plots are square. For each selected eta cut with at least
16 configured intervals, four `grid4x4` PDFs summarize the first 16 intervals
in row-major order. The grids cover the configured full-eta shapes, their
ratios to Gen, F/B, and F/B ratios to Gen. Panels share the same x and y
ranges and meet at their edges, with enlarged tick labels on the outer axes.
Each panel shows its pTave interval at the top center. The first panel shows
the MC sample and orientation, and the second panel holds the marker legend.
The second row shows the eta and delta-phi cuts in column one and the
leading- and subleading-jet pT cuts in column two. Shared grid limits follow
the standalone plot ranges, including configured ratio limits. The usual
renderer and PNG export settings also apply to the grids.
With at least 16 configured pTave intervals, the notebook also saves four
4×4 grids per selected eta cut, in interval order. The grids show the
configured full-eta distributions, their ratios to Gen, the F/B
distributions, and their F/B ratios to Gen. Only the first 16 intervals
enter the grids.

The closure projection helpers identify pT and eta axes from their physical
ranges because some existing reference-jet files contain misleading axis
titles. Configured selection intervals are interpreted as half-open
`[low, high)` ranges.

## Display-ratio statistics

Most non-efficiency comparisons use ROOT independent-error propagation
(`RATIO_OPTION = ''`), including JEC, smearing/closure, run-dependence, and
studied/controlled unfolding ratios. This approximates correlated spectra and
does not supply a complete covariance treatment. Two preserved configuration
exceptions need an analysis decision: `02_mc_jet_selection.ipynb` sets `B` for
normalized shape ratios, and `04_systematics_pointing_resolution.ipynb` sets
`B` for full-shape and F/B-to-F/B comparison ratios. Their numerator-subset
interpretation is not established, so those errors should not be interpreted as
validated binomial efficiency uncertainties. The dedicated inclusive-jet
efficiency/fake-rate notebook retains binomial defaults for its subset fractions.
F/B construction itself always uses raw yields and independent errors,
irrespective of later comparison options.

## Generator-level jet x correlations

`processForestSimple.C` adds weighted `THnSparseD` objects for each existing
eta-cut index: `hGenDijetPtEtaCMXPb_<index>`, `hGenDijetPtEtaCMXp_<index>`,
and `hGenDijetPtEtaCMXPbOverXp_<index>`. Axes are `(pTave, etaCM_dijet, x)`.
They use the nominal, unsmeared selected generator dijet and its event weight,
without replica multiplication. The first two axes retain the existing
100 bins over 0–1000 GeV and 72 bins over −3.6–3.6. The last axis has 120
logarithmic bins over 1e−5–10 for x, or 1e−4–1e4 for the ratio; values outside
these ranges remain in flow bins. Estimates above one are retained.

With sqrt(sNN) = 8160 GeV and the existing proton-positive CM convention:

```
xp_jets  = (pT1 exp(+eta1CM) + pT2 exp(+eta2CM)) / 8160
xPb_jets = (pT1 exp(-eta1CM) + pT2 exp(-eta2CM)) / 8160
```

For pp these label the positive/negative light-cone estimates, not an actual
lead beam. The massless approximation uses jet pseudorapidity rather than
massive-jet rapidity. These are jet kinematic estimates, not generator incoming
parton Bjorken x. Consequently they do not reproduce the ISR/FSR correlation
in Fig. 1 of [CMS-HIN-16-003](https://arxiv.org/pdf/1805.04736).
The attempt in `main:DiJetAnalysis.cc` uses delta eta in both the exponential
and cosh; the exponential instead needs the pair's average eta in the
balanced-jet limit, and unequal pT requires the individual-jet sums above.

Notebook 00 copies these sparse objects unchanged. Select a half-open pTave
interval on axis 0, then use `Projection(2, 1)` for x versus etaCM. A mean x
computed from this distribution uses x-bin centers and therefore has finite
binning precision. Preserve flow bins and state their treatment when plotting.
The validation commands and review limits are recorded in [reusable histogram review](../review/REUSABLE_HISTOGRAM_REVIEW.md).

## Full-eta Forward/Backward folding

`processForestSimple.C` stores only full dijet eta distributions. Separate
Forward/Backward allocations, fills, and output keys are removed for nominal
Gen/Reco/Ref/RefSel, generator smearing, reconstructed JER/JEU, unfolding
measured companions, and weighted generator eta-shift diagnostics. Full,
response, miss/fake, classification, and event histograms retain their names,
binning, selections, weights, and fill order.

`python/forward_backward.py::fold_eta_histogram` produces detached unnormalized
Forward and Backward TH1 or TH2 objects from a full distribution. TH2 inputs
have pTave on x and eta on y. The positive half supplies Forward; the reversed
negative half supplies Backward, with |eta| edges. Contents and Sumw2 errors
are copied, never interpolated. Symmetric bins with zero as an edge are
required; asymmetric or zero-straddling bins raise an error. Eta underflow
maps to Backward overflow and eta overflow to Forward overflow; TH2 pT flow
bins are retained. The usual pT projection excludes pT flow bins.

Closure/systematic preparation folds the raw projection before eta rebinning
or normalization. F/B uses `TH1::Divide(..., "")`; zero denominators retain
ROOT's zero-content/zero-error result. Later comparison ratios keep their own
configured error option. Data, pointing, and data/MC consumers use the same
folding primitive through `data_distributions.forward_backward_from_full`.
The legacy C++ plotter uses the matching `cpp/eta_folding.h` implementation.
Its obsolete weighted-key F/B routine now reads the nominal full histogram,
and its former binomial F/B error option is corrected to independent errors;
this affects that routine's statistical errors, not the ratio definition.

Schema 3 reusable bundles omit hemisphere objects/projections even when their
source is an older ROOT file. Consumers use the full keys in both old and new
files; regenerate notebook 00 bundles to recover the storage saving. Existing
schema 2 full projections remain readable. Standalone generator ROOT inputs
need no format change for these consumers: their full histograms suffice.

A full histogram cannot recover the event's side of an exact bin edge after
reflection. For example, ROOT can place eta = -1.5 in the full bin whose
reflected center is in the 1.4–1.5 interval, while filling abs(eta) directly
places it in 1.5–1.6. Floating-point edges can produce the analogous positive
side difference, including around zero. Full-only folding with these small
differences was explicitly selected; no sparse edge corrections are stored.
Full distributions and total event yields are unchanged.

Validation used the first 1000 entries of real pp CP5 and Pb-going embedding
pT-hat-80 forests. Old/new processing selected 974 and 831 events respectively.
Each new output has 564 exactly unchanged retained objects (including response
contents/errors) and removes 378 hemisphere objects. All derived hemisphere
contents and errors agree on these samples. The read-only comparison command
in the top-level README also compares F/B projections in the shared standard
pTave intervals after eta rebinning by two.

An audit of the existing combined embedding/Pythia outputs found differences
in 442/58 backward bins respectively, with maximum relative content changes
0.1321%/0.03724%; Pythia also has 874 forward-bin differences, up to 0.09383%.
The checked MinimumBias and CP5 outputs match in both hemispheres. These counts
refer to native-bin TH2 comparisons (198 pairs per MC output; 24 for data),
not to changes in full histograms or to a claimed bound on all future samples.
Weighted/negative yields, zero denominators, flow bins, exact edges, C++/Python
agreement, old-source handling, and full-only reusable closure are covered by
`tests/test_forward_backward.py`.

The complete archived-file audit (including eta-shift histograms and flow bins)
checked 3379 rebinned F/B projections per MC output and 408 for MinimumBias.
Embedding had 11 differing ratio bins (maximum relative change 0.0001701%);
Pythia had 342 (maximum 0.002580%). Both contents and errors agree for all
checked MinimumBias and CP5 ratio bins. On each 1000-event before/after sample,
all 3005 F/B projections agree in contents and errors. Reproduce an archived
single-file audit with:

```bash
PYTHONPATH=. py-env/bin/python tests/compare_full_eta_outputs.py source.root --audit-existing
```

This audit reads old stored hemispheres only as validation references; analysis
consumers always derive their hemispheres from the full distribution.

A synthetic data check also exercises nominal/JEU threshold crossings, both
collision systems and beam orientations, and deliberately concentrates entries
on eta edges. Its 58 retained objects agree exactly and 48 hemisphere objects
are removed. Its folded F/B can differ substantially (up to 75% in this
artificial edge-dominated sample); the small archived-production differences
above are measurements, not a universal error bound. Run the current-side
check without forest inputs:

```bash
root -l -b -q -e 'gROOT->ProcessLine(".L JetCorrector.cc"); gROOT->ProcessLine(".L JetUncertainty.cc"); gROOT->ProcessLine(".L processForestSimple.C"); gROOT->ProcessLine(".L tests/test_dijet_full_eta_processing.C"); test_dijet_full_eta_processing();'
```

Validation also passed the Release build, CTest, all 49 Python tests, existing
pp/pPb/response/x-correlation ROOT checks, C++ plot-macro loading, module
compilation, and JSON/Python-cell syntax checks for all 31 notebooks. A
clean-kernel run of the reco-to-gen closure notebook used the new 1000-event
embedding output, one 50–100 GeV interval and the standard 1.9 acceptance;
all six PDFs were produced. The other full notebooks were not executed in
this change. Production sources and pre-existing ROOT artifacts were read-only.

Trigger-stitching key fallback is permitted only for the standard 1.9 cut
(index 4). An unindexed nominal histogram cannot substitute for the 2.4 cut
(index 5) or any other acceptance. Current production uses 2.4 and 2.5 at
indices 5 and 6; older outputs with 2.3/2.4 there require physical-cut metadata
remapping or regeneration. Histogram index alone is not a physical cut label.

### Direct 2D unfolding populations

MC production now writes six direct-fill pTave-versus-etaCM population TH2s for
both response families and nominal controlled/studied splits. The key bases are:

- `hGenDijetPtEtaCMMatchedRecoSelected`: selected geometrically matched truth;
- `hGenDijetPtEtaCMSelectedRecoFound` and
  `hGenDijetPtEtaCMSelectedRecoNotFound`: exclusive subdivisions of truth misses;
- `hRecoDijetPtEtaCMMatchedGenSelected`: selected geometrically matched reco;
- `hRecoDijetPtEtaCMMatchedGenFound` and
  `hRecoDijetPtEtaCMSelectedGenNotFound`: exclusive subdivisions of reco fakes.

Append `_<index>`, `JerDefExtra_<index>`, `ControlledSample_<index>`, or
`StudiedSample_<index>` for the corresponding family. Inclusive truth/reco
is the sum of its three exclusive components, including signed event weights.

Found counterparts are searched throughout the good-reco/gen collection;
rank-displaced pairs count as found but not selected. Existing response/miss/fake
definitions are retained. These diagnostics do not replace the sparse response
for restricted-domain efficiencies/purities. Regenerate MC outputs to obtain them.

### Extended leading-pair response

The optional cross-check ingredients are now stored in MC producer output as
`hUnfoldingExtended*`. Truth is the global gen-leading pair and reco is the
independently ranked good-reco leading pair in the same event, without geometric
matching or a reference-pT requirement. Truth category 1 means outside fiducial;
category 2 means the gen pair passes the existing pT, angular, and individual-jet
eta cuts. The population remains conditional on existing event and overweight
selection. It includes truth with zero/one good-reco jets.

| Key base | Type / axes |
|---|---|
| `hUnfoldingExtendedResponse` | THnSparseD: gen pTave, gen etaCM, reco pTave, reco etaCM, truth category |
| `hUnfoldingExtendedTruth` | THnSparseD: gen pTave, gen etaCM, truth category |
| `hUnfoldingExtendedMatchedTruth` | same truth axes, events with selected reco |
| `hUnfoldingExtendedMiss` | same truth axes, events without selected reco |
| `hUnfoldingExtendedMeasured` | TH2D: reco pTave, reco etaCM |
| `hUnfoldingExtendedMatchedMeasured` | same reco axes, events with a gen pair |
| `hUnfoldingExtendedFake` | same reco axes, events without a gen pair |

Append `_<index>`, `JerDefExtra_<index>`, `ControlledSample_<index>`, or
`StudiedSample_<index>`. All 224 histograms retain event weights and Sumw2,
with the existing coordinate binning and flow bins. The MC-only
`unfoldingExtendedContract` TNamed records the convention. Each family fills
once per event, using only the first reco smearing replica.

Truth equals the response truth marginal plus miss; measured equals the reco
marginal plus fake, including flows and category. Outside-fiducial feed-in is
a response contribution rather than an extended fake. A future consumer must
retain the truth category when flattening, account for restricted-domain
misses/fakes and guard bins, and report category 2 with its covariance. Do not
combine this response with the old fiducial fake subtraction. Category separation
does not guarantee identifiability; zero-response or degenerate truth columns
need explicit treatment and independent closure/prior/guard tests.

 This is global Gen
versus Reco, not reco-conditioned Ref versus Reco. Existing four-dimensional
unfolding notebooks do not consume this new five-dimensional response.


### Extended response with reco control regions

`hUnfoldingRegion*` (MC) repeats the extended response for the same event, weight,
pair (global leading two jets), measured momenta and controlled/studied routing,
and classifies the pair at gen and reco level with
`analysis_contract::dijetRegion` (`AnalysisContract.h`). All regions require both
jets within |eta_CM| <= cut and |dphi| >= 2pi/3:

| Region | Leading pT (GeV) | Subleading pT (GeV) |
|---|---|---|
| 0 | none of the regions | |
| 1 | >= 50 | >= 40 (signal region, identical to `passesDijetSelection`) |
| 2 | >= 50 | 35-40 |
| 3 | >= 50 | 30-35 |
| 4 | 40-50 | >= 35 |
| 5 | 40-50 | 30-35 |

The 30-35 GeV slices are separate because the per-sample JES/JER
parametrisation is clamped below 30.5 GeV.

| Key base | Type / axes |
|---|---|
| `hUnfoldingRegionResponse` | THnSparseD: gen pTave, gen etaCM, gen region (0..5), reco pTave, reco etaCM, reco region (1..5) |
| `hUnfoldingRegionTruth` | THnSparseD: gen pTave, gen etaCM, gen region; every event with two gen jets |
| `hUnfoldingRegionMiss` | same truth axes; reco region 0 or fewer than two reco jets |
| `hUnfoldingRegionMeasured` | TH3D: reco pTave, reco etaCM, reco region (1..5) |
| `hUnfoldingRegionFake` | same reco axes; events without two gen jets |

Suffixes as for the extended family (`""`, `JerDefExtra`, `ControlledSample`,
`StudiedSample`), 160 histograms in all, plus the `unfoldingRegionContract`
TNamed. There is no smeared-gen counterpart. Identities: truth = response gen
marginal + miss; measured = response reco marginal + fake; the reco-region-1
slice equals `hUnfoldingExtendedResponse`, with gen region 1 = category 2 and
gen regions 0, 2-5 = category 1. Data output adds `hRecoDijetPtEtaCMRegion`
(TH3D: reco pTave, etaCM, region 1..5, |eta_CM| <= 1.9, JEC-corrected momenta);
its region 1 equals `hRecoDijetPtEtaCM`.

### Statistical errors on final systematic-source distributions

JER, JEU, pileup, and pointing-resolution notebooks expose
`STAT_UNCERTAINTY_SCALE` in their configuration cells (1.0 preserves the original
errors; saved notebook values may select a display scale). It must be a finite,
positive real number (booleans are rejected). Set it to `0.5` or `2.0` to halve
or double the displayed statistical errors. Rerun configuration and plotting
cells after changing it; the analysis errors remain available unchanged.

Only full and F/B variation/default ratio plots opt in: both direct ratios
and `1 + |1 - variation/default|`, including their systematic-band overlays.
Scaling happens after fits, extraction, and optional smoothing for that
selection. Pointing resolution includes CM Reco/Ref and F/B double ratios and
Lab Reco/Ref. Original normalized eta and F/B distribution overlays keep their
unscaled errors.

These workflows use symmetric TH1 statistical errors. For non-default factors
the shared `systematic_plotting.statistical_plot_copies` helper detaches fresh
TH1 clones and changes only their bin errors; both ROOT and MPLHEP render the
copies, without drawing an additional unscaled dataset. Every rerun starts
from the original analysis ratio, so scaling does not compound. At `1.0` the
existing rendering path is used without making copies.

Analysis ratio errors, fits, fit errors, systematic estimates, smoothing
diagnostics, band widths, and CSV contents/schema/names remain unchanged.
No scale annotation is added. Beam orientation is a comparison-only workflow
without systematic extraction, and total systematics consumes fractional CSV
uncertainties; neither notebook is changed.

Regression checks: `MPLCONFIGDIR=/tmp/mplconfig py-env/bin/python -m unittest
 tests.test_systematic_stat_scaling tests.test_systematic_methods
 tests.test_systematic_diagnostics` (write the command on one line). These use
real ROOT fits and both renderers, check factors 1.0/0.5/2.0, compare central
values, fit parameters/errors, raw and smoothed uncertainties, band widths and
CSV bytes, and verify repeated plotting does not mutate the original errors.

### Separate Data/MC and nPDF notebooks

`07_dijet_data_vs_mc.ipynb` now contains only experimental Data/MC comparisons.
`SELECTED_MC_MODELS=None` preserves the existing switches, `FULL_MODELS`,
`FB_MODELS`, and `RATIO_COMBINATIONS`. Set it to a list of registry IDs to select
all overlays and Data/MC ratios together. Alongside `official_mc_gen`,
`official_mc_reco`, `pythia_cp5`, and `pythia_cuetp8m1`, the existing catalog IDs
`official_mc_embedding_Pbgoing`, `official_mc_embedding_pgoing`,
`official_mc_pythia_Pbgoing`, and `official_mc_pythia_pgoing` select separate
beam-specific generator-level embedding/unembedded samples. Their names follow
the source catalog; the beam samples are never combined with each other.
Official reco retains `hRecoDijetPtEtaCMJerDefExtra_<cut>`. Beam-specific gen
uses `hGenDijetPtEtaCM_<cut>`; the pp tune inputs retain their unsuffixed gen key.

`07_dijet_data_vs_npdf.ipynb` selects `NPDF_MODELS` and `COMPARISON_MODELS`
(CP5, CUETP8M1, both, or empty). EPPS21 × CT18 uses the unchanged stored pPb/pp
and (pPb/pp) F/B central histograms and asymmetric theoretical total bands.
Full eta overlays Data/PYTHIA ratios with pPb/pp; no Data/nPDF division is made.
F/B overlays Data markers/statistical errors/optional systematic brackets with
PYTHIA statistical bands and the explicitly labeled theory observable. CP5 is
red; CUETP8M1 is blue and hatched. PYTHIA bands have no markers or error bars.
`DRAW_DATA_SYSTEMATIC` controls only experimental brackets, including their
unchanged fractional scaling on Data/PYTHIA. Outputs use
`DIJET_DATA_VS_NPDF_OUTPUT_DIR` (default `output/dijet_data_vs_npdf/normal`).

Both notebooks call `python/dijet_comparison.py`; each execution owns an
independent detached TH2 cache. Legacy flat bundles can supply persisted eta projections; the current shared
consumer identifies them using the immediate `produced_histograms` parent.
Dated bundles currently use their retained raw TH2 fallback instead. Both paths
apply the same configured projection and rebinning, but the latter does extra I/O. Normalization, raw-hemisphere
F/B construction, independent ROOT ratio errors, source keys, and experimental
total loading remain shared. The original normal/test MC binning is unchanged.

`NPDF_TRIGGER_BINS` in `config/histograms.py` records exact theory assignments:
MB: 50–60, 60–70, 70–80; Jet60: 80–90 and 90–120; Jet100: 120–160 and
200–300 GeV. The last three wider intervals are added to the JEU, pileup, JER,
pointing, and total uncertainty workflows through dedicated shared helpers.
Other trigger assignments and compact test bins are unchanged. Each wider
interval is calculated from its inputs; uncertainties are never interpolated
or averaged from adjacent normalized distributions. Beam orientation remains a
comparison-only diagnostic and is not added to the experimental total.

`00_produce_reusable_histograms.ipynb` defaults to additive `npdf_missing`
production for the relevant cached sources at the standard eta cut. It creates
only missing projections from retained raw TH2s, preserving existing objects
and source provenance. Explicit `full` mode rebuilds selected sources and now
also includes the three wider intervals. Standalone pp projections use additive unsuffixed keys such as
`hGenDijetEtaCM_standard_ptAve90to120`; no indexed eta-cut selection is invented.
Their raw TH2s and all existing keys remain available.

`python/npdf_comparison.py` registers both supplied predictions:
`epps21_pPb_pp_pdf_scale_uncertainties_eta1p9_symmetric_cl68_fitresidual.root` and
`ncteq15hq_pPb_pp_pdf_scale_uncertainties_eta1p9_symmetric_cl68_fitresidual.root`.
Select `NPDF_MODELS=('epps21_ct18',)`, `('ncteq15hq',)`, or both (the default).
Both use exact `ptLLL_HHH_eta1p9` directories, `ratio_central` and
`ratio_total_band` for full eta, and `forward_backward_pPb_over_pp` and
`forward_backward_total_band` for F/B. Final total TGraphAsymmErrors include
stored PDF, scale and final central statistical contributions. EPPS21 includes
nuclear and CT18 baseline PDF errors; nCTEQ uses nuclear-only PDF errors with
pp member 0 fixed, as specified by its metadata. Neither component is recombined
or rescaled here. Both stored PDF confidence levels are 68%; loading checks this.
The user confirmed identical collision energy and jet/dijet selections.

Both files also contain 50–70 GeV. Set `EXTRA_MB_PTAVE_BINS=((50,70),)` to
project this additional interval from raw data and PYTHIA. With experimental
systematics enabled, its own matching total artifacts are required; adjacent
interval totals are never averaged. The seven established intervals remain the
default. Green EPPS21 and magenta nCTEQ bands share the same renderer. Plot
stems include model combination, jet selection, jet etaCM acceptance and pTave.
Missing selected files warn explicitly; missing or malformed central/total
objects and unsupported eta cuts fail rather than substitute uncertainties.

### Exact output identities and repeatable outputs

All 31 analysis notebooks that create plots/derived artifacts now declare
`OUTPUT_SELECTIONS` from their configured input methods, jet acceptance, and
pT intervals. `python/output_naming.py` provides `output_filename`,
`OutputSelection`, and `OutputDirectory`. The shared helpers preserve this
layout through directory arguments, so ROOT, MPLHEP, CSV, JSON, and diagnostic
outputs use the same identity.

A single-interval filename has an exact prefix such as
`jetId_etaCM1p9_ptAve90to120_<existing_descriptive_stem>.pdf`. Comparisons also
record independently verified pp-reference acceptances, e.g. `etaCP5GenCM1p9`.
Those values are checked against the input's indexed histograms, including
contents, errors and bin edges, rather than copied from the Data acceptance.
Mixed Data/response selection methods are named by role when they differ.
Existing useful stems and ROOT histogram keys are retained.

Numeric selection labels in filenames are rounded to at most three decimal
places, with `p` for a decimal point and `m` for a minus sign; for example,
`-1.2650000000000001` becomes `m1p265`. Metadata retains lossless decimal
spelling and defines the exact selection identity. If distinct exact identities
round to the same filename, the sidecar check rejects the collision rather than
overwriting the other configuration. Analysis boundaries are never rounded. Multi-interval artifacts have a `ptAveBins<identifier>` (or `jetPtBins`)
tag. Their adjacent `<filename>.selection.json` records the complete exact
bin list, trigger assignments where present, eta selections and logical legacy
name. Distinct bin sets with the same outer endpoints remain distinguishable.
Digest collisions are checked against the full declaration. A legacy stem that
cannot distinguish two configured narrow intervals is rejected; an explicit
`.file(..., selection=OutputSelection(...))` resolves the ambiguity safely.
Long method stems are shortened with a checked identifier to stay within the
filesystem filename limit; selection numbers remain explicit.

Each notebook writes beneath its workflow root as
`YYYY-MM-DD/<noSel|trkMax|jetId>/root/` and
`YYYY-MM-DD/<noSel|trkMax|jetId>/mplhep/` (America/Chicago date).
Logical observable subdirectories may appear beneath the renderer directory.
Same-date reruns with the same configuration use identical filenames and replace
those files automatically. All newly generated filenames use single underscores,
including legacy descriptive stems. Selection sidecars retain exact physics
identities and execution metadata; execution identifiers do not enter filenames.
Outputs from other configurations and previous dates are retained. Readers support
both deterministic artifacts and previous run-suffixed outputs, with strict
physics metadata checks. Related audit, provenance, total CSV and diagnostic
files are resolved through their declared logical names even when stems are shortened.

Reusable bundles keep their existing dataset/direction/selection stem and add
the full indexed eta-cut catalog plus the exact standard/test bin-set identity.
Bundles are produced beneath `root_files/produced_histograms/YYYY-MM-DD/<selection>/root/`.
Existing dated compatible caches are reused; legacy flat caches are copied into
the dated layout after metadata verification. Extension adds missing projections to the configured destination, copying a
compatible older bundle there when needed. Full production recreates that same
destination by default; `overwrite=False` explicitly rejects existing files. Cache selection, cut
mapping, schema and interval declarations are verified before reuse. Missing
selection metadata is an error; projections without declared interval/schema
provenance are not reused (a verified retained raw TH2 can still be projected).
Pure generator bundles use `jetSelectionNA` in the new identity: their historical
`jetId` collection stem is retained for input compatibility, and does not imply
that reconstructed jet ID was applied to generator jets.

Event plots and unselected inclusive maps do not acquire fictitious dijet cuts:
non-applicable fields say `etaCutNA`/`ptAveNA`. Inclusive projections use `jetPt`
and explicitly named eta projection ranges; Lab ranges are not called CM cuts.
Mixed inclusive/dijet workflows record both sets and select the appropriate
observable identity for individual figures. Spectrum normalization intervals
and JES/JER fit/projection ranges are included in the complete configuration.

Example:

```python
from hist_analysis.python.output_naming import OutputDirectory, OutputSelection

outputs = OutputDirectory(output_root,
    OutputSelection(DATA_SELECTION, ETA_CUT_VALUE, PTAVE_BINS))
plot_file = outputs.file('dijet_eta_data_vs_mc.pdf',
    selection=OutputSelection(DATA_SELECTION, ETA_CUT_VALUE, [(90, 120)]))
```

`06_data_runId_dependence.ipynb` now explicitly warns and records skipped
run/interval diagnostics when counts cannot be normalized, instead of creating
an invalid distribution. Other nonempty comparisons keep their definitions.
The gen/prior workflow still requires the actual mixed-prior TH2; naming changes
do not authorize substituting another physics distribution when it is absent.


### PDF central versus standalone CP5

`notebooks/03_pdf_vs_cp5.ipynb` compares selected pp member-0 central predictions with the
existing standalone CP5 catalog, for `pdf_family="CT18"` or `"nCTEQ15HQ"`.
`config/theory.py` centralizes the exact supplied filenames for this notebook,
notebook 07's registry, and notebook 00's EPPS21 validation. The EPPS21 name now
includes `eta1p9_symmetric_cl68`; the nCTEQ15HQ filename is unchanged.

`PTAVE_BINS` defaults to shared `NPDF_PTAVE_BINS`; any subset and the additional
stored (50, 70) interval are supported. Only the supplied 1.9 CM jet acceptance
and existing jetId catalog contract are supported. The metadata defines
`pdf_central` as pp member 0 at muR=muF=pTave; CT18 is the proton central in the
EPPS21 artifact, while nCTEQ15HQ uses its own proton central.
`PDF_CENTRAL_KEY` selects `pdf_central_mirrored` (default) or `pdf_central`.
Mirrored input is the stored reflected-bin average M=(I+P)/2, with its stored
marginal statistical errors; no additional smoothing is applied. Missing or
unknown keys fail instead of substituting another histogram. Neither pPb
`npdf_central` nor pPb/pp ratio products are substituted. The existing
nPDF workflow's confirmed common energy and selections apply here too.

`python/pdf_cp5_comparison.py` verifies CP5's acceptance using indexed source
histograms and checks exact half-open pTave edges. Shared common-edge alignment
sums CP5's 0.1 eta bins into the theory's uniform 0.2 bins with independent
variances. It fails if this discards nonzero yield. Stored partially accepted
edge bins are retained without fractional-bin interpolation. `ETA_NORMALIZATION`
uses the shared `integral` default, or `bin_width` for unit-area density; both
samples use the same mode. Uniform theory source-width factors cancel. Fixed
normalization rescales diagonal errors without estimating cross-bin covariance.

F/B is folded from unnormalized aligned spectra and divided with ROOT's
independent errors. Zero backward bins retain ROOT numerical zeros and are
masked in display copies. Original input retains its statistical fluctuations; mirrored input is
symmetric by construction. The shared independent-error F/B convention uses
stored marginal errors for either choice, without propagating the mirrored
cross-bin covariance. Mirrored PDF F/B therefore has unity values in populated
bins but may have nonzero error bars. No nuclear, proton-PDF, scale or
fit-residual uncertainties are added.

Each family/interval produces etaCM and RFB ROOT and MPLHEP PDFs (optional
200 DPI PNGs). Shared output identities include jet selection, theory and CP5
eta acceptances, interval, observable, PDF family, and normalization. Figures and integral/zero-denominator validation JSONs go beneath
`output/pdf_vs_cp5/` (override with `PDF_VS_CP5_OUTPUT_DIR`); `CP5_GEN_FILE`
overrides the standalone input explicitly. Start from the repository root.


The PDF/CP5 notebook additionally writes separate `cp5_over_pdf` figures for
normalized etaCM shapes and for `(F/B)_CP5 / (F/B)_PDF`, using independent ROOT
ratio errors. The denominator is the selected family's chosen pp central histogram.
Undefined source F/B bins and zero PDF denominators are omitted from display
copies. Raw numerical histograms retain ROOT's zero-denominator convention.
`PLOT_Y_LIMITS['RFB']` controls the F/B overlay window (default `(0.5, 1.5)`),
while `CP5_OVER_PDF_Y_LIMITS['etaCM']` and `['RFB']` independently control the
comparison-ratio windows (also default `(0.5, 1.5)`). Set a range to `None` for
automatic limits. Plot limits do not alter stored bin contents or errors.

The chosen `PDF_CENTRAL_KEY` applies to both overlays and both CP5/PDF ratios.
It is included in plot filenames, legend labels and validation summaries to
identify original versus mirrored results. Switching keys changes PDF values
and stored errors only; CP5 preparation and all selection/normalization
settings remain the same.


### Supplied-theory test prerequisites

The full Python test discovery includes an integration check in
`tests/test_npdf_comparison.py::test_supplied_predictions_match_final_root_totals`.
It requires both exact ROOT artifacts named in `config/theory.py` under
`hist_analysis/root_files/`, including their 68% confidence-level metadata and
central/total objects for every registered interval. These supplied inputs are
local analysis data, not generated by test discovery or bundled with source
commits. A source-only checkout without them cannot pass that integration test;
a missing file is not an optional-model skip in this test. Synthetic comparison
tests exercise arithmetic and selection separately. Use the repository-root
project interpreter, with PyROOT available, as described above.


Output presentation preserves descriptive ROOT-pad annotations in MPLHEP exports,
including Lab projection cuts and configured reco-selection roles. Data/response
comparisons label their roles separately; generator catalog method names are not
presented as applied generator jet IDs. Shared linear comparison legends account
for plotted statistical errors and graph uncertainty extents when choosing a
corner. Output management does not change histogram contents or uncertainty
calculations.

The standalone MPLHEP `save_2d` helper accepts `vmin` (default `0.001`) and
`vmax` (default `None`, automatic upper limit) for the linear color scale.
For example, `save_2d(h2, output=path, x_label="x", y_label="y",
vmin=0.001, vmax=100)` fixes the palette limits without changing bin contents.
Use `vmin=None` to restore an automatic lower limit.

2D MPLHEP exports explicitly mask zero-content cells, revealing the axes
background; native ROOT maps use `COLZ1` to suppress zero cells even with a
negative displayed minimum. This is cell transparency, not a transparent full
image background. Stored ROOT contents/errors (including flow bins) are retained.
Color limits on standalone `save_2d` use normalization rather than data cutoffs,
so a small nonzero cell below `vmin=0.001` remains visible at the low-end color.

### Comparisons against local reference inputs

`notebooks/04_systematics_old_vs_new.ipynb` reads the legacy
`root_files/old_distributions/pPb8160_dijet_published_distributions.root`
and the configured archive from `04_systematics_total.ipynb`. Set
`NEW_ROOT_FILE` to the current total-systematics archive. The notebook checks
its selection metadata against `EXPECTED_NEW`, shifts the legacy signed Lab
eta coordinates by −0.465 for CM display, and pairs compatible bins for the
total-uncertainty overlays and tables. The local legacy archive can be
reconstructed from the five source PDFs in `root_files/old_distributions/`
by running `py-env/bin/python -m hist_analysis.python.extract_published_dijet`
from the repository root with PyROOT, mplhep, and Poppler's `pdftoppm`.
The extraction command replaces the archive after validating the result.

`notebooks/06_data_jet_corrections_comparison.ipynb` uses the original data
outputs under `PPB_DATA_DIR` (default `BASE_DIR / "exp"`). It reads the
`_noResiduals`, `_oldResiduals`, and nominal new-residual files for each
trigger and orientation. The raw and corrected projections each apply the
same half-open interval on their own pT axis and use detector-frame eta.
The comparison checks the raw-jet and vertex histograms against the
L2-relative sample. A mismatch excludes the old-residual curve or stops the
run for the new-residual sample. Ratios to L2-relative use independent
statistical errors. The shared-event covariance is unavailable, so the
comparison is diagnostic.

`notebooks/07_dijet_data_vs_extended_theory.ipynb` reads the supplied
`root_files/extended-comparison.root` (override with `EXTENDED_THEORY_FILE`)
and reconstructed data resolved under `PPB_DATA_DIR`. It compares normalized
signed CM eta shapes with the pPb EPPS21 × CT18 and pp CT18 central spectra.
`CAMPAIGN` selects `combined`, `nov09`, or `nov18`. It aligns whole eta
bins and retains the accepted theory bin edges. The curves and Data/Theory
ratios use stored data Sumw2 and theory integration errors with fixed
normalization constants. PDF, scale, experimental systematic uncertainties,
and normalization covariance are omitted. The archive records the theory
file checksum. See [the supplied campaign metadata](root_files/extended-comparison.md).

The supplied reference ROOT files and legacy PDFs are local inputs.

### Notebook ROOT histogram archives

Notebooks using `NotebookRootOutput` create one deterministic archive in their
existing `OUTPUT_DIR` (`<workflow>/<date>/<jetSelection>/root/`). The filename is
the notebook stem plus `.root`, passed through the existing `OutputDirectory`
selection/analysis naming convention. For example, notebook 02 writes
`events/<date>/jetId/root/jetId_etaCutNA_ptAveNA_02_mc_event_histograms.root`.
No execution identifier or timestamp is added to the filename. Rerunning the
configuration cell recreates that file; rerunning a plot cell replaces its keys.
Execute cells sequentially through the final archive cell to include all results
and final configuration metadata.

`python/notebook_output.py` streams native ROOT objects without changing their
live names, ownership, contents, binning, flow bins, or errors. Shared canvas
exporters snapshot temporary plotted histograms before their helpers return.
The final notebook cell additionally collects retained histograms and graphs
from mappings, sequences, and analysis dataclasses. Stable ROOT directory paths
identify their source variables or figures:

- `plots_<logical figure>/...`: exact plot-time histogram/graph snapshots;
- `results/<variable>/...`: retained distributions, projections, ratios and diagnostics;
- `exports/<legacy export stem>/...`: previously explicit histogram exports,
  including unfolding response objects, covariance matrices and metadata;
- `notebookConfiguration`: JSON configuration, selection identity, and object manifest.

Punctuation in logical path components receives a deterministic digest to avoid
name collisions. Existing explicit notebook ROOT exports are consolidated into
this archive; their original object keys remain under `exports`. PDF, PNG, CSV,
JSON and intermediate unfolding caches retain their existing locations and
behavior. Notebook 00 retains its downstream reusable `root_files/` catalog and
also bundles produced histograms under `production/<source>/...` in
`output/reusable_histograms/<date>/<jetSelection>/root/`. Notebook 01 is an
inventory and produces no histograms. The legacy comparison and jet-correction
comparison write figures and their own diagnostics. The local unfolding study
notebooks use workflow-specific output files. Notebook 04 total systematics saves both
fractional uncertainty curves and the percent values displayed in its plots;
these magnitudes carry zero statistical bin errors.

Native ROOT round-trip, archive overwrite, and notebook wiring checks:

```bash
py-env/bin/python -m unittest tests.test_notebook_output -v
```

MPLHEP PDF exports use 200 dpi for embedded raster content; text and vector
elements remain vector. PNG exports and notebook previews retain their own
existing resolution settings.

### Geometric pPb dijet unfolding study

The `05_unfold2D_eta_*`, `05_unfold2D_study_*`, and
`05_unfold2D_validation.ipynb` notebook entry points are local work in progress.
The shared helpers and regression tests are available in the source checkout.

For the two-method study with eta-dependent hybrid JER, use
`05_unfold2D_eta_01_responses`, `05_unfold2D_eta_02_closure_and_toys`, and
`05_unfold2D_eta_03_bottom_line_and_data` from the repository root with `py-env`.
The loader checks the producer metadata. For an archived hybrid file with
`useEtaDependentJER=false`, it uses the full-sample `JerDefExtra` response,
matched reco spectrum and same-event objects together. For a hybrid production
run with `useEtaDependentJER=true`, it uses the standard keys, whose reco
kinematics already include eta dependence. Set `ETA_UNFOLDING_MC_FILE` to
select a different full-sample input. Set `ETA_UNFOLDING_SPLIT_MC_FILE` to a
compatible eta-enabled hybrid file for controlled-to-studied closure. The
base-resolution splits in the archived file are rejected. The split notebook
checks weighted sums and Sumw2 for both responses. Hard-event independence
still requires the source-level campaign audit.

The eta-dependent notebooks use the matched-only RooUnfold result as a
geometric benchmark. The explicit Method A model uses the geometric response
and an additive reco complement. The same-event bridge and Method B retain
misses in the independent gen denominator. Method B archives five aggregate
sidebands and fixes their reco templates at the specified exposure, with
optional external rate covariance. The iteration uses the full predicted
reco mean including those templates, so it handles bins below the expected
background without clipping. This binary-category pilot cannot distinguish
the individual jet threshold, eta and angular failure reasons in its
out-of-selection templates. The archived 500–1000 GeV interval remains an
internal diagnostic bin. No publication selection is implied by the outputs.

Both methods unfold the full signed etaCM dijet spectrum jointly with pTave.
After unfolding, project each pTave interval and divide the unnormalized
positive-etaCM yield by its mirrored negative-etaCM yield at the same |etaCM|.
Build the reco and generator F/B ratios from their own full signed spectra in
the same way. The response takes the full spectrum as input. The F/B ratios
and ratios of F/B ratios are derived afterward, with their correlations
propagated from the underlying spectra.

The notebooks write fresh run directories under `output/unfolding2D_tests/dijet_unfolding_study/`.
They provide ROOT and JSON diagnostics for both responses, ROOT covariance
and spectra for closure, and paired toy studies. Toy coverage and the
bottom-line benchmark are conditional on fixed response and stitching scales.
`RUN_DATA` defaults to false because the stitched trigger/exposure audit,
held-out coverage, and full response and systematic covariances are required
before adopting a data result. Single-panel figures in this study are 6 × 6 in.

The following notebooks describe the earlier geometric study.

Run the five `05_unfold2D_study_0*` notebooks from the repository root with
`py-env`. They use PyROOT, the local RooUnfold checkout (override with
`ROOUNFOLD_ROOT`), NumPy, Matplotlib and mplhep. The workflow uses the standard
17 pTave intervals, 38 regular CM eta bins and independently ranked leading
Gen and nominal-JER Reco pairs. See [the producer contract](../AnalysisContract.h)
for the inclusive 50/40 GeV, individual jet |etaCM| ≤ 1.9 and azimuthal cuts,
and for the data/MC beam-orientation signs.

1. **01_response** checks the four sparse axes and independently accounts for
   excluded matches, then saves the matched matrix and marginals, restricted
   domain fake and miss complements, purity, efficiency, migrations and binned
   resolution proxies. Its response slices select the displayed pT interval on
   both axes.
2. **02_full_mc** applies the response to its own Reco for three and four
   iterations as an internal consistency check.
3. **03_split_mc** checks the stored controlled/studied sums and Sumw2, then
   fits studied Reco with the controlled response at 1, 3, 4, 8 and 12
   iterations. The split is entry-disjoint by producer construction.
   Verification of duplicate events requires source-level identity.
4. **04_regularization** tests four scenarios with 1,000 toys each and
   iterations 1–12. The alternatives use standalone pp CP5 truth, Embedded
   truth, increased measurement variance, and the controlled response.
5. **05_data** verifies the compatible trigger artifact and its overlap
   integrals, then archives stitched Reco and F/B. It unfolds and refolds
   when a validated iteration is supplied. The data result depends on
   independent closure and trigger efficiency, prescale and overlap evidence.

Write $M_{ij}$ as the weighted migration matrix with measured row $i$
and truth column $j$. The matched projections determine
$P_i=\sum_j M_{ij}/R_i$ and $\epsilon_j=\sum_i M_{ij}/G_j$.
The matched-only RooUnfold response operates on $P_i R_i$. The post-fit
inverse efficiency yields the fiducial estimate. Forward folding uses
$M_{ij}/G_j$ followed by division by $P_i$. This assumes a transferable
Reco fake-to-matched ratio. Keep the optional extended and geometric
responses separate. The measured covariance is conditional on fixed training
and scales. Refolded/Reco and unfolded/Reco include the covariance with the
input. MC closure uses the fiducial same-event association Sumw2 as the
Reco–Gen cross covariance. Its inclusive yield and Sumw2 marginals must
match the geometric inputs within float precision. It supplies the joint
weight moments only. The Bayesian response still uses geometric matches.
F/B uses ROOT division of raw mirrored yields for the central values plus
the covariance cross term where available. Toy F/B uses paired positive and
negative yields from the same draw and records undefined ratios as NaN.

Data stream assignment follows the standard regularization configuration.
Use MB below 80 GeV, Jet60 for [80,100), Jet80 for [100,120), and Jet100
for [120,1000) GeV. Raw-bin contents and Sumw2 are checked against unit
counts. Multiply each assigned bin by its cumulative stream scale $w_i$.
The toy expectation $\mu_i$ comes from a single truth normalization using
the directly measured MB overlap. Draw $w_i\,\mathrm{Poisson}(\mu_i/w_i)$,
giving variance $w_i\mu_i$. This leaves a well-defined exposure for a bin
with zero observed events. The increased-variance scenario doubles $w_i$
in the statistical model. The model omits uncertainty in weights and
detector response, and assumes independent event counts between assigned
bins. A trigger yield ratio over an overlap does not measure absolute
efficiency or establish event-level overlap.

Bias and variance use ensemble moments with divisor $N$. The study checks
MSE directly against bias squared plus variance. Average squared truth
errors within each supported pT block after dividing by the squared mean
truth-bin yield in that block, then give the pT blocks equal weight.
Bootstrap paired toy risks across iterations and report the standard error
of the paired difference from the minimum. Pulls and coverage compare toys
to known truth using RooUnfold's fixed measurement covariance linearized at
the expected Reco input. Coverage includes regularization bias. A minimum at
iteration one is a boundary result for the tested family. A response subset
is a training-sensitivity check, not a response uncertainty model.

Each execution creates a fresh run subdirectory under
`hist_analysis/output/unfolding2D_tests/dijet_unfolding_study/`. Inspect `summary.json`,
`migration.npz`, `toys.npz`, ROOT files and the `mplhep/` figures there.
Every toy trajectory and F/B ensemble is saved. Read the saved NPZ arrays
to revisit the results without repeating the scan. Set `RESPONSE_CACHE`
to a prior `corrections.root` for a compatible input; the helper verifies
identity and checksums. Set `TRIGGER_STITCHING_WEIGHTS_FILE` to select an
explicit compatible JSON, `DIJET_UNFOLDING_STUDY_OUTPUT` to change the
output location, `DIJET_UNFOLDING_TOYS` for a pilot, or
`DIJET_UNFOLDING_DRAW=0` for numerical checks without plotting. The default
stitching artifact uses the 2026-11-11 production and eta cut index 4.
