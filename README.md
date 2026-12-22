# Auditing molecular transition boundaries on binned disease axes

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![Python](https://img.shields.io/badge/Python-3.13-3776AB)
[![Preprint](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.10.772996-green)](https://doi.org/10.64898/2026.12.10.772996)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25543932.svg)](https://doi.org/10.5281/zenodo.25543932)
![Status](https://img.shields.io/badge/status-preprint%20posted-blue)

Code, derived data and figures for a five-gate audit of molecular transition
boundaries detected on binned disease-progression axes, benchmarked against
ground truth and applied to a boundary in SEA-AD astrocytes that **we reported
ourselves**.

The study withdraws its own earlier specificity claim. A fixed 44-marker
astrocyte panel in SEA-AD middle temporal gyrus returns a transition at CPS
0.207. Audited here, that boundary survives dropping the 23 markers the assay
cannot adjudicate, but one donor of 84 moves it past the donor gate, and 753 of
1,000 expression-matched random panels land within 0.05 CPS of it. The value we
previously reported, below 0.001, arose because the observation was a
clustering boundary while the null was accumulated from a principal-component
breakpoint; scored like for like the value is 0.753. The cause is structural:
reading a boundary at the first change of cluster label puts it on the first
midpoint for two-thirds of random nine-bin labellings, and for 99.9% of
pure-noise draws on this cohort's grid.

The same audit run on neuropathological staging returns a different position, so
it is not a procedure that rejects everything.

## Archived release

The version the manuscript cites is **v2.4.0**, archived at Zenodo as
[10.5281/zenodo.25543932](https://doi.org/10.5281/zenodo.25543932). Earlier
versions remain citable at their own DOIs. v2.3.0
([10.5281/zenodo.25539490](https://doi.org/10.5281/zenodo.25539490)) predates
the specificity-gate correction and does not regenerate Figure 2; v2.2.0
([10.5281/zenodo.25342433](https://doi.org/10.5281/zenodo.25342433)) carries the
figure labels v2.3.0 corrected.
`run_all.py --verify` passes all three stages on that release.

### Running the acceptance check

`run_all.py --verify` regenerates every table and every figure and then requires
git to report no change, so it is a full rebuild rather than a spot check. On two
cores it takes about an hour; the grid-bias step alone draws 40,000 nine-bin
panels for each of twelve configurations and for the random-labelling baseline.

Progress is written to stderr, one line per configuration. Send the run through
`tee`, not `tail`:

```bash
python3 run_all.py --verify 2>&1 | tee verify.log
```

`tail` and `head` hold their input until the program exits, so a run piped into
either shows nothing at all and reads as a hang while it is working normally. If
in doubt, check the process: at ~100% CPU it is computing, not stuck.

## Preprint

Posted on bioRxiv, 16 December 2026 —
<https://doi.org/10.64898/2026.12.10.772996>

The four-axis audit this study examines is a separate, earlier preprint,
<https://doi.org/10.64898/2026.08.24.746808>, and is preserved in this
repository under `previous-study/`.

## Authors

YoungOuk Kim<sup>1</sup>† (corresponding), WooMyung Heo<sup>1</sup>†,
Se Jin Park<sup>2</sup>†, YoungChul Kim<sup>1</sup>, Ye Eun Cho<sup>2</sup>

<sup>1</sup> BioXP Research Institute, Donghae, Gangwon-do, Republic of Korea
<sup>2</sup> Department of Food Biotechnology and Environmental Science, Kangwon
National University, Chuncheon 24341, Republic of Korea

† These authors contributed equally.
Corresponding author: YoungOuk Kim — yo.kim@bioxp.biz

## Quick start

```bash
python run_all.py              # every table, then every figure
python run_all.py --tables     # tables only
python run_all.py --figures    # figures only, from the tables already present
python run_all.py --verify     # acceptance gate: prove every deposited table
                               # and figure is the output of the deposited
                               # code (about an hour)
```

Requires Python ≥ 3.13 with numpy, scipy, pandas, scikit-learn and matplotlib.
The versions this study was run under are pinned in `requirements.txt`. Nothing
has to be downloaded: every input the pipeline reads is in `analysis_py/inputs`.

## One table, one writer

Each table in `analysis_py/data` is written by exactly one script, and
`run_all.py` runs them in the only order in which they may be run. This is not
housekeeping. An earlier version of this pipeline had two scripts writing one
file name under different normalisation conventions, and running them in the
wrong order silently changed a reported result — the same class of defect this
study reports. The constraint is now enforced by the layout rather than by a
reader noticing it.

| Script | Writes |
|---|---|
| `detection.py` | `detection_astrocyte`, `hmox1_donors`, `bin1_donors` |
| `final.py` | `observed_components`, `reconstruction_fragility`, `nulls`, `restriction`, `independence`, `independence_distinct`, `leave_one_donor`, `bootstrap`, `bin_composition` |
| `conditions.py` | `boundary_conditions` |
| `staging.py` | `pathology_axes`, `pathology_peraxis`, `pathology_engine`, `pathology_null` |
| `benchmark.py` | `benchmark`, `benchmark_meta` |
| `region_grid.py` | `region_grid_bias` |
| `grid_bias.py` | `grid_bias` |
| `correction_sensitivity_20260625.py` | `supplementary/SuppTable_S2_correction_sensitivity` (+ its readme) |

`run_all.py --verify` derives this same mapping from the code with the AST and
fails if it disagrees with what is on disk, because the constraint above was
stated here and not checked, and three tables had drifted from their scripts by
the time anyone looked: one read by a figure that no script wrote, one whose
deposited bytes were not what its script produced, and one whose script pointed
at input paths that no longer existed.

`engine.py` is the boundary-detection engine: a Python transcription of the R
engine used in the earlier study, validated against the committed outputs of
that study before it was used here. `paths.py` resolves every path from the
repository root, so the pipeline runs wherever it is cloned.

## Repository layout

```
AD-Boundary-Audit/
├── run_all.py              this study: entry point
├── analysis_py/            this study: code
│   ├── engine.py           19-component boundary-detection engine
│   ├── detection.py  final.py  conditions.py  staging.py
│   ├── benchmark.py  region_grid.py  grid_bias.py
│   ├── correction_sensitivity_20260625.py   writes supplementary/S7
│   ├── fig1.py … fig5.py   figures; style.py
│   ├── inputs/             donor-level inputs (read, never written)
│   ├── data/               tables the pipeline writes
│   └── figures/            figures the pipeline writes
├── supplementary/          this study: supplementary tables
└── previous-study/         the earlier four-axis audit, untouched
                            (run_all.R, R/, data/, output/; see its README)
```

The two studies both number their figures 1 to 5, which is why the earlier one
sits in its own directory. Its deposited top-level layout is preserved under the
tag `v1.0-four-axis-audit`.

## Inputs and what is not redistributed

`analysis_py/inputs` holds donor-level tables derived from the SEA-AD middle
temporal gyrus snRNA-seq release. The release itself is controlled-access and is
**not** redistributed here; obtain it from [sea-ad.org](https://sea-ad.org) or
the Sage Bionetworks AD Knowledge Portal
(`SEAAD_MTG_RNAseq_final-nuclei.2024-02-13.h5ad`).

| File | What it is |
|---|---|
| `donor_mean_Astrocyte.csv` | per-donor mean log-normalised expression, astrocytes, 84 donors with a CPS |
| `donor_sumsq_Astrocyte.csv` | matching sums of squares |
| `detection_by_donor_Astrocyte.csv` | per-donor, per-gene detection rate |
| `detection_controls.csv` | the same detection audit across cell types, for the ambient band |
| `donor_meta.csv` | donor metadata: CPS, staging, covariates |
| `cps.xlsx` | the three published CPS fits compared in the axis-uncertainty analysis |
| `SEAAD_44panel_bin_means.csv` | the 44-marker bin matrix as deposited by the earlier study, used as the reference the reconstruction is checked against. Byte-identical to `previous-study/data/SEAAD_44panel_bin_means.csv`; kept here under the same name so the pipeline runs standalone and so one file does not travel under two names |

The single extraction pass that produces the first five from the h5ad is
documented in the manuscript's Methods. It needs the controlled-access object
and is therefore not part of `run_all.py`.

## Reproducibility notes

- All random procedures use seed 42. The grid simulations in `region_grid.py`
  and `grid_bias.py` use scikit-learn k-means with ten restarts. The engine
  itself does not: `_kmeans_global` enumerates every k=3 label assignment and
  returns the global optimum, which is what R's `kmeans(nstart=10)` reaches on
  the nine-point grids of this study, and reaching it by enumeration removes
  R's RNG from the comparison. Enumeration costs 3^n, so it is valid only on
  the small grids its docstring names; `detect_boundaries` now asserts that
  bound rather than stating it.
- The `segmented` R package changes three components' values depending on
  whether it is installed. Those components are excluded from every analysis
  reported here, and the Python engine reproduces the remaining 16 against the
  earlier study's committed outputs. The synthetic benchmark runs on a
  twenty-bin grid, where enumeration is not available, so it passes
  `kmeans_labels="skip"` and scores 14 components rather than 16. Both k-means
  components are among those dropped; the gate thresholds in `benchmark.csv`
  are therefore on 14 and are not comparable component-for-component with the
  real-data tables.
- `run_all.py` regenerates every table in `analysis_py/data`, the supplementary
  tables in `supplementary/`, and every figure in `analysis_py/figures` from
  `analysis_py/inputs` and `previous-study/data` alone. `--verify` additionally
  requires git to report that the regenerated bytes are the deposited bytes.

## The earlier study

The four-axis reproducibility audit that this study audits is preserved intact
in `previous-study/`: entry point `run_all.R`, code in `R/`, data in `data/`,
committed outputs in `output/`. Run it from inside that directory, not from the
repository root. The state as deposited, with those files at the top level, is
tagged `v1.0-four-axis-audit`.

Readers should note that the present study withdraws the specificity claim made
for the CPS 0.207 boundary in that work, and reports that its nine-algorithm
consensus is substantially redundant: across 300 matched random panels the 16
branch-independent components return a median of 10 distinct values per panel,
and Ward and k-means return the same first boundary in 83.3% of panels.

## License

MIT for code; shared derived data CC BY 4.0. See `LICENSE`.

## Supplementary tables

`supplementary/` holds the two tables this study cites, numbered in its own
series as S1 and S2. They carried the numbers S3 and S7 in the earlier study,
whose own files keep those names under `previous-study/`, because that study
is deposited as it was.

| File | Cited as | Origin |
|---|---|---|
| `SuppTable_S1_drivers.csv` | Supplementary Table S1 — nucleus-level z of the panel markers by bin | the earlier study's `output/tables/SuppTable_S3_drivers.csv` |
| `SuppTable_S2_correction_sensitivity.csv` | Supplementary Table S2 — sensitivity to the 2026-06-25 SEA-AD metadata correction | written by `analysis_py/correction_sensitivity_20260625.py` |
