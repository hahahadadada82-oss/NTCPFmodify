# Halpern acceleration for nonnegative CP tensor factorization

This MATLAB repository contains the code for the paper experiments. It separates
numerical runs from figure export: solve once, retain the recorded runs, and
regenerate the figures without refitting any tensor. The synthetic studies,
Enron fitting, and MNIST fitting and classification use three independent
experiment workflows.

## 1. Environment

Start MATLAB in the repository root (with its JVM enabled). The archived
experiments used MATLAB R2024a on Windows. Use a MATLAB-supported compiler
for the L-BFGS-B MEX interface.

| Requirement | Used for |
| --- | --- |
| MATLAB | All experiments, analysis, and vector PDF export |
| [Tensorlab](https://www.tensorlab.net/) | Bound-constrained inexact Gauss–Newton; the adapter calls `nlsb_gndl`, `cpdgen`, `mtkrprod`, and `mpcg` |
| [L-BFGS-B-C](https://github.com/stephenbeckr/L-BFGS-B-C) and a MEX compiler | L-BFGS-B baseline; the recorded upstream source revision is `164463486a20a5185dd087c2636b6b278a297e4b` |
| MATLAB Statistics and Machine Learning Toolbox | MNIST's downstream linear classifier and classification figure |
| Python 3.9+ | Rebuilding the prepared Enron tensor from the email CSV; not required when using the prepared tensor |

Tensorlab and Tensor Toolbox are separate packages. Preserve their original
license notices when installing or redistributing third-party code. The setup
does not download external solvers. For the synthetic runner, set
`opts.tensorlab_root` and `opts.lbfgsb_root` if auto-discovery does not find
them, and `opts.mingw_root` on Windows if the compiler is in a nondefault
location. The real-data script configuration uses corresponding `settings`
fields.

An AHALS/HER-only run does not need Tensorlab or L-BFGS-B. Run time is
machine-dependent; a new execution is not expected to match the reported
wall-clock times exactly. Avoid concurrent jobs when comparing elapsed times.

## 2. Synthetic experiments

Use the paper presets from the MATLAB Command Window:

```matlab
run_paper_experiments('screen', 'plan');
run_paper_experiments('screen', 'new');
```

`run_experiments` is an alias for the same entry point. The optional third
argument is a scalar structure of path and protocol overrides. Run
`plan` first, and check the listed input bank, tolerances, method count,
safeguard policy, and output paths. The solver budgets, method sets, and
thresholds belong to the preset.

| Action | What it does |
| --- | --- |
| `plan` | Prints the cases, methods, number of jobs and output paths; no solver runs |
| `new` | Runs the selected preset |
| `resume` | Continues an interrupted run with the same saved protocol and compatible sources |
| `analyze` | Recomputes saved-run summaries without a solver run |

| Preset | Cases | Outer KKT tolerance | Inner tolerance | Purpose |
| --- | --- | ---: | --- | --- |
| `screen` | C01–C06, rank 5 | `1e-6` | `0.1` | Complete unchecked 23-configuration screen; source of the common rank-five inputs |
| `highcol` | C03 and C04, rank 5 | `1e-4` | `0.1` | Separate unchecked batch on the saved screen inputs |
| `inner_c02` | C02, rank 5 | `1e-6` | `0.3,0.01,1e-4` | Unchecked sensitivity sweep; `0.1` comes from the main screen |
| `inner_c04` | C04, rank 5 | `1e-4` | `0.3,0.01,1e-4` | Unchecked sensitivity sweep at the moderate threshold |
| `safeguard_c02` | C02, rank 5 | `1e-6` | `0.1` | 25 paired problems per selected Halpern variant |
| `safeguard_c04` | C04, rank 5 | `1e-4` | `0.1` | 100 paired problems; OFF versus ON |
| `rank25_c02` | C02, rank 25 | `1e-6` | `0.3` | Unchecked; fresh rank-25 inputs |
| `rank25_c04` | C04, rank 25 | `1e-4` | `0.3` | Unchecked; fresh rank-25 inputs |

Run the main screen first or point to an existing input bank. Pass
overrides like this:

```matlab
opts = struct('results_root', 'D:/NTCPF_results', ...
    'screen_root', 'D:/archived_study/01_screen');
report = run_paper_experiments('inner_c04', 'plan', opts);
report.output_dirs
```

| Option | Meaning |
| --- | --- |
| `results_root` | Destination root; defaults to `allatonce/results`. Supplements are written below `paper_supplements/`. |
| `screen_root` | Input `01_screen` directory that contains the individual rank-five case directories. Defaults to the screen under `results_root`. |
| `rank25_source` | Optional saved rank-25 case directory containing `manifest.mat` and its input bank; never an R5 directory. Selects the inputs, not saved solver outcomes. |
| `rank25_c02_inner_tolerance` | Override for C02 rank 25 only; defaults to `0.3`. Use a new destination if it changes. |
| `safeguard_c02_theta`, `safeguard_c02_interval` | C02 verification overrides; defaults are 1 and 5. |
| `tensorlab_root`, `lbfgsb_root`, `mingw_root` | Optional external dependency locations. |

Use the same preset and options with `resume`. Keep each result directory's
`manifest.mat`, `instances/`, `initials/`, and `runs/` together. In particular,
do not rename or delete individual files to bypass an incompatible resume
check. The cleanup changes source fingerprints even if the arithmetic is
unchanged. Keep the original checkout to resume older results with their
recorded sources; use the matching saved input bank for a fresh run under
the new checkout. Figure export can operate independently on compatible
archived results.

### Rank-five screen

The 23 configurations are the four baselines (AHALS, HER, GN, and L-BFGS-B),
the 18 combinations `{HA,HFA,HFB} × {N,R,E} × {BF,AF}`, and
`AHALS-HC-N-BF`. The main screen uses no Halpern safeguard. The benchmark computes the profile reference using all
screened configurations; limiting the displayed curves must not change that
reference. HER's own restart is part of HER, not the Halpern safeguard.

| Case | Generating factors | Pairwise column cosine | Observation noise |
| --- | --- | ---: | --- |
| C01 | Dense | 0.20 | No |
| C02 | Dense | 0.20 | Yes |
| C03 | Dense | 0.95 | No |
| C04 | Dense | 0.95 | Yes |
| C05 | Sparse | Not prescribed | No |
| C06 | Sparse | Not prescribed | Yes |

The common size is `200 × 200 × 200`. Each case has ten independent tensors
and ten initializations per tensor, shared across methods. The noisy cases
use two half-normal noise stages with level parameters `[3,3]`, not 3%
total relative noise. The sparse factor zero fraction is 0.8. The
iteration and time caps are 1,000 and 600 seconds per solver run, respectively.
The block inner sweep cap is 500 and the ridge coefficient is `1e-30`.

The saved class directories are
`allatonce/results/studies/<study_name>/01_screen/<case_tag>/`.
Use the path printed by the preset when setting up figure export.

### C03/C04 outer tolerance comparison

Use the same tensors and starting factors for both protocols. The archived
C03/C04 experiment at `1e-4` is a distinct batch from the `1e-6` screen,
not a relabeling of strict-run endpoints. Use the same 1,000-iteration and
600-second caps, the same inner tolerance `0.1`, and leave the safeguard off.
Choose the saved rank-five input bank when preparing a new protocol. If resuming
an existing `1e-4` batch, select its own manifest and results. Do not overwrite
or reuse `1e-6` run records as if they were `1e-4` solves.

### Inner-tolerance sensitivity

Both presets use ten tensors and ten starts each. The `0.1` reference does
not need another solve. On C02, the runner reads it from the saved main
screen; on C04, keep the `highcol` results when a moderate-threshold
reference is needed. The
primary C02 comparison is AHALS, HFA-E-BF, HFB-E-BF, and HFB-R-AF. The
primary C04 comparison is HER and HFB-E-AF. Full method identifiers are
`AHALS-HFA-E-BF`, `AHALS-HFB-E-BF`, `AHALS-HFB-R-AF`, and
`AHALS-HFB-E-AF`.

GN and L-BFGS-B do not use the AHALS inner-sweep setting. Their saved C02
controls can be reused across the inner thresholds only as matched
observations; they are not new independent trials. Confirm the saved tensor,
start, KKT criterion, and budgets for each comparison. An old inner result
directory cannot be resumed as a different outer-tolerance study.

### Safeguard verification

These presets plan paired OFF and ON runs. If using a different setup outside
the paper presets, a new results root is needed when changing the check
window, the required decrease fraction, the methods, or pairing counts.

The paper reports 25 checked C02 runs per selected method (HFA-E-BF, HFB-E-BF,
and HFB-R-AF). The archived C02 paper summary does not identify the check
window and required decrease fraction; the C02 preset uses a specified
default of `q=5` and `theta=1`, not an assumption about the historical
values. Use the original manifest to determine those values when exact
reproduction is required. The formal C04 comparison uses HFB-E-AF on
100 pairs with outer tolerance `1e-4`, inner tolerance `0.1`, `q=5`, and
`theta=0.1`. A fresh ablation computes the OFF arm as
well as the ON arm, not just ON. Use the dedicated ablation reports to compare
completed-check rejection, hit counts, paired hit time, and terminal quality.
Zero completed checks are not zero rejections; hit-time ratios require hits in
both arms. The Halpern check does not replace the KKT check at actual iterates.

### Higher-rank experiments

Each rank-25 preset creates a new shared rank-25 tensor and initialization
bank; it does not reinterpret a rank-five instance. Use ten tensors and
ten starts each. Pass `rank25_source` to retain an archived input bank. Use an independent
results root for each protocol rather than overwriting a completed rank or
using a rank-five output directory.

| Case | Outer KKT tolerance | Inner tolerance | Included in the comparison |
| --- | ---: | ---: | --- |
| C02 | `1e-6` | `0.3` | Four baselines, HFA-E-BF, HFB-E-BF, HFB-R-AF |
| C04 | `1e-4` | `0.3` | Four baselines, HFB-E-AF, HFB-E-BF, HFB-N-AF |

The rank-25 inner tolerance is independent of the rank-five parent
configuration. C02's three additional baseline batches in the paper were
run separately on the same paired inputs. The saved end times are times of the last accepted
in-budget point. They are not interchangeable with time to KKT, which is
defined only for hits.

## 3. Real data

### Enron

Run Enron at prescribed rank 5, with one prepared `200 × 200 × 196` tensor
and ten paired initializations. Use the archived prepared tensor for exact
input reproduction, or rebuild a fresh tensor from the full email CSV if it
is not available. An LFS pointer, ZIP, or HTML page renamed `emails.csv`
is not an input. The rebuild selects 200 addresses and a deterministic
196-week window and counts directed weekly messages. It does not imply
identity to an unspecified historical tensor. The optional automatic
download requests the archived Enron LFS object, which may not be available
under all account or network configurations. Dataset preparation and the
optional `collinearity` diagnostic are not included in solver time. The
diagnostic describes observed fibers and sampled unfoldings, not the
unknown true CP factors.

Open `run_real_paper10.m` and edit its **USER CONFIGURATION** block. Set
`settings.prepared_file` to a prepared MAT file, or `settings.csv_file` to
the original email CSV and `settings.python_executable` if Python is not
on the path. Leave `settings.auto_download=false` when supplying data
locally. Set `settings.action` to `prepare` for one run, then `plan` and
`new` in subsequent runs of `run_real_paper10`. Use `resume` on the same
study to continue an interrupted run. The paper configuration uses
`kkt_tolerance=1e-4`, inner tolerance `0.3`, and no Halpern safeguard. Keep the manifest and the ten saved histories
for each method needed by the offline figure. The plotted Enron method list is HER, GN, L-BFGS-B,
HFA-E-BF, HFB-E-BF, HFB-R-AF, and HA-R-AF. The final figure places the
median trace above the best-terminal-fit trace and shares a single legend.
The display cutoff does not change the solver cap or the selected best run.

### MNIST

Use the official MNIST training and test splits. The preparation step can
fetch the four standard image and label IDX archives automatically, or read
existing IDX or IDX.gz files from `dataset/mnist/` or `settings.data_root`.
The expected names are `train-images-idx3-ubyte`,
`train-labels-idx1-ubyte`, `t10k-images-idx3-ubyte`, and
`t10k-labels-idx1-ubyte` (with optional `.gz` extensions).

Sample 1,000 training images
per digit with seed 1, scale pixels to `[0,1]`, and fit a `28 × 28 × 10000`
training tensor at prescribed rank 20. Use ten shared starts,
`kkt_tolerance=1e-4`, inner tolerance `0.3`, 600 seconds,
1,000 outer iterations, and no Halpern safeguard. The official test set does
not enter tensor factorization. For each fitted dictionary, use nonnegative
least squares to encode the official 10,000 test images, then use the linear
one-vs-one SVM trained on the paired training codes and labels to score them.
Standardization is fitted on the training data only. Record a separate test
accuracy for every start; classifier scores are not solver stopping criteria.

Edit the **USER CONFIGURATION** block of `run_mnist_paper10.m`. Run
`run_mnist_paper10` with `settings.action` set to `prepare`, `plan`, and
`new`, in that order. After fitting, set it to `classify` and rerun the
script to use the completed saved solutions. The final figure
places the median fitting panel (first 100 seconds with an inset of the first
5 seconds) above the held-out classification panel.

## 4. Paper figures and saved outputs

Run the offline exporter only after the numeric inputs are available:

```matlab
plot_paper_figures;                              % All four result figures
plot_paper_figures('synthetic');                 % Figures 5 and 6 only
plot_paper_figures('enron', struct('enron_time_limit', 5));  % Optional 5-s display
plot_paper_figures('mnist');                     % Figure 8 only
```

The default result root is `allatonce/results` and the default figure
destination is `paper_figures/` under it. The default outputs include vector
PDFs and editable FIG files; set `opts.save_fig=false` for PDFs only. Override the root or destination
with `opts.result_root` or `opts.output_dir`. For archived locations, pass
`opts.main_profile_dirs`, `opts.endpoint_source`, `opts.enron_dir`, or
`opts.mnist_dir` as appropriate; the Enron and MNIST folders are rank
result directories, not the parent dataset directory. The selector
`'profiles'` or `'endpoints'` exports just the corresponding synthetic
figure. Keep panel descriptions in LaTeX captions, not as plot titles.

| Figure | Numeric input | Output PDF |
| --- | --- | --- |
| 5 | Original 100-by-23 all-method KKT costs for C01, C02, C05, and C06 | `main_kkt_profiles_selected.pdf` |
| 6 | `endpoint_distribution_by_run.csv` and `endpoint_distribution_summary.csv` for each displayed case | `endpoint_quality_selected_8_2x3.pdf` |
| 7 | Enron rank-5 manifest and accepted fitting histories | `enron_fitting_profiles.pdf` |
| 8 | MNIST rank-20 histories (or saved median MAT file) and per-trial classification MAT/CSV | `mnist_median_fit_inset_100s_5s_wide.pdf` and `mnist_classification_wide.pdf` |

The fitting curves show the unregularized data-fitting objective. The median
time trace carries each run's last accepted in-budget value forward; it does
not interpolate a new objective. Best-terminal-fit plots use the saved run
with the smallest valid terminal objective, not a splice of values from
different starts. These traces answer different questions from a KKT profile.
When reporting endpoint quality, include valid terminal points regardless
of KKT status. A missing or undefined direction error (for example, because
a recovered factor column is zero) is counted separately.

The original solver records and external datasets are not generated by the
figure scripts. Do not substitute values estimated from existing PDFs for
missing numerical records. Run the corresponding experiment or supply its
saved MAT/CSV inputs.

KKT counts and endpoint quantiles are in `quality_summary.csv`; matched
baseline comparisons are in `paper_paired_endpoint_summary.csv`. The latter
reports separate counts for joint KKT hits and valid terminal time/fit pairs.
Guarded runs additionally record completed-check statistics in
`safeguard_summary.csv`. Paired ON/OFF summaries are saved in the preset's
`comparison/` directory. Inner-sweep summaries are in
`inner_tolerance_summary.csv`; its C02 screen rows are explicitly labelled
as reused results. For Fig. 7 in LaTeX, include the PDF without the older EPS
fallback, and refer to *top* (median) and *bottom* (best terminal fit) in the
caption. The default display window is 10 seconds; update the caption if
using 5 seconds.

### Small validation checks

The following MATLAB checks exercise preset plumbing and shared numerical
helpers without requiring external solvers or the real datasets:

```matlab
addpath(fullfile(pwd,'allatonce')); r4a_setup();
check_paper_presets;
r4a_check_block;
r4a_check_budget_endpoint;
r4a_check_protocol_analysis;
test_mnist_inductive_helpers;
```

The native checks `r4a_check_gn_hook` and `r4a_check_lbfgsb` require their
respective dependency to be installed and available on the MATLAB path.
