# Halpern acceleration for nonnegative CP factorization

This directory contains the MATLAB implementation for third-order nonnegative CP factorization. The comparison includes AHALS, HER, inexact Gauss–Newton (GN), L-BFGS-B and the Halpern variants. All three experiment launchers start in **plan mode**. Planning displays the workload without running solvers.

## First run

Run these commands from the `paper/` directory. If MATLAB starts at the repository root, use `cd paper` first.

~~~matlab
RunMeFirst
a = demo_ntcpf(false);   % HFB-E-BF, no safeguard
b = demo_ntcpf(true);    % Same small problem and start, with safeguard
run_experiments          % Preview the synthetic study
run_real_paper10         % Preview the Enron study
run_mnist_paper10        % Preview the MNIST study
~~~

The demo creates a small rank-three example in memory and restores the random number generator. It needs neither external solvers nor datasets. To check the safeguard rule separately, run `r4a_check_window(false)`. The full experiments use larger problems and longer budgets.

## Setup for the full comparison

Use MATLAB R2024a with the JVM enabled. The dense kernels use numeric arrays. The GN baseline requires a separate [Tensorlab](https://www.tensorlab.net/) installation with `nlsb_gndl`, `cpdgen`, `mtkrprod` and `mpcg`. Use `opts.tensorlab_root` for synthetic experiments and `settings.tensorlab_root` in the real-data launchers. Tensorlab is not redistributed.

The [L-BFGS-B-C sources](L-BFGS-B-C-master/) are included. Set up a MATLAB-compatible C compiler with `mex -setup C`. On Windows, set `opts.mingw_root`, `settings.mingw_root` or `MW_MINGW64_LOC` to the MinGW root containing `bin/gcc.exe`. The launcher calls [requirements.m](requirements.m) when solving. It builds the required MEX files locally. The generated adapters, compiler binaries and datasets are excluded from this directory.

## Synthetic experiments

Use [run_experiments.m](run_experiments.m) from this directory. The [presets](run_paper_experiments.m) keep the six-class screen separate from follow-up comparisons.

~~~matlab
RunMeFirst
check_paper_presets
opts = struct('results_root',fullfile(pwd,'allatonce','results'));
p = run_experiments('screen','plan',opts);
p.output_dirs
% Run only when you intend to start a fresh experiment
% run_experiments('screen','new',opts)
~~~

Use `'plan'` to inspect a preset. Use `'new'` for an unused destination, `'resume'` for an interrupted job with identical settings and sources, and `'analyze'` to regenerate summaries in the preset's output directory. Analysis reads saved runs and writes reports. Completed runs that missed the KKT tolerance are retained.

| Preset | Input or prerequisite | Scope |
| --- | --- | --- |
| `screen` | Fresh rank-five inputs | C01–C06, four baselines and 19 Halpern variants, KKT 1e-6 |
| `highcol` | C03/C04 from `screen` | Same inputs at KKT 1e-4 |
| `inner_c02` | C02 from `screen` | AHALS, HER, HFA-E-BF, HFB-E-BF and HFB-R-AF |
| `inner_c04` | C04 from `screen` and the `highcol` reference | HER, HFB-E-AF and HFB-E-BF at KKT 1e-4 |
| `safeguard_c02` | C02 from `screen` | Guarded HFA-E-BF, HFB-E-BF and HFB-R-AF on 5 tensors × 5 starts |
| `safeguard_c04` | C04 from `highcol` | Guarded HFB-E-AF and HFB-E-BF on 100 pairs |
| `rank25_c02` | Fresh rank-25 inputs | Four baselines and three low-collinearity variants at KKT 1e-6 |
| `rank25_c04` | Fresh rank-25 inputs | Four baselines and HFB-E-AF, five-method gap comparison at KKT 1e-4 |
| `rank25_c04_bf` | `rank25_c04` | Only HFB-E-BF on the same pairs, for cross-batch endpoint comparisons |
| `safeguard_c04_r25` | `rank25_c04` | Only guarded HFB-E-AF on the same pairs |

The synthetic tensors have size 200 × 200 × 200. Each full class uses ten tensors and ten shared starts per tensor. C01/C02 and C03/C04 have pairwise column cosines 0.2 and 0.95. C05/C06 use sparse factors. The second class in each pair adds noise. The seed is 1 and the per-run limits are 1,000 outer iterations and 600 seconds.

Both rank-25 studies use inner tolerance 0.1. The rank-five inner sweeps run 0.3, 0.01 and 1e-4 and reuse the matching 0.1 reference. GN and L-BFGS-B have no HALS inner tolerance. Use their matched reference times. The C04 inner sweep also keeps AHALS as a fixed reference.

The safeguard presets reuse existing unchecked results as controls and run only the checked variants. The original rank-25 C04 gap target depends on its five methods. Compare the separate BF run by paired endpoint objectives, leaving the original timing target unchanged. [paper_paired_summary.m](paper_paired_summary.m) compares methods within a batch using common starts and joint KKT hits for timing ratios.

The default output root is `allatonce/results/`. The screen lives under `studies/paper_revision_6classes_seed1_t600_noise3_3/01_screen/`. Follow-ups use `paper_supplements/`. Set `opts.screen_root` to the actual directory of rank-five classes, `opts.highcol_root` to the corresponding moderate-tolerance parent, or `opts.rank25_source` to one matching rank-25 class folder. A bank needs its manifest, instances and run records. A reference to an instance must still point to the original file. When reusing compatible local inputs, choose a separate output root for new runs.

## Safeguard and stopping

The screen, inner studies, unchecked rank-25 runs and real-data comparisons use the unguarded method. The explicit safeguard presets check every five sweeps with a decrease fraction of 0.1. For checkpoint Z, independently computed reference B and candidate H, the test uses the regularized objective.

$$F(Z)-F(H) \geq 0.1\,[F(Z)-F(B)].$$

A failed check selects the reference. The KKT criterion is evaluated at each actual outer iterate in both modes. The stationarity result concerns accumulation points of the safeguarded checkpoints. The inner tolerance is a separate parameter.

## Figures 5 to 8

[plot_paper_figures.m](plot_paper_figures.m) reads local experiment results. The repository does not include precomputed results. The demo and `plan` commands do not produce the files needed for these figures.

Run the relevant study first or use compatible results you already have. Figures 5 and 6 use the [synthetic screen](#synthetic-experiments). Figure 7 uses the [Enron study](#enron). Figure 8 requires both the [MNIST factorization and classification](#mnist-classification-and-figure-8).

From `paper/`, run only the commands for the studies you have completed. The plotting commands do not call a solver or train a classifier.

~~~matlab
RunMeFirst
resultsDir = fullfile(pwd,'allatonce','results');
plot_paper_figures('profiles',resultsDir)    % Fig. 5
plot_paper_figures('endpoints',resultsDir)   % Fig. 6
plot_paper_figures('enron',resultsDir)       % Fig. 7
plot_paper_figures('mnist',resultsDir)       % Fig. 8
~~~

If you used a custom output path, set `resultsDir` to the directory containing the corresponding study. If several studies match, narrow the path to one study. By default, plots are written to `results_figures/` in the current directory. Pass a third argument to choose a different output directory.

| Figure | Required saved input |
| --- | --- |
| [5](plot_kkt_profiles_1x4.m) | C01, C02, C05 and C06 case folders with `all_methods_kkt_profile.mat`. The four panels share a row. Each profile uses all 23 competitors to define the time ratio and all 100 pairs in the denominator. |
| [6](plot_paper_endpoint_quality.m) | Same case folders, each with `endpoint_distribution_by_run.csv` and `endpoint_distribution_summary.csv` for all budget-limited endpoints. |
| [7](plot_enron_best_fit_inset.m) | Enron `rank_05` with manifest and runs, or `enron_fit_curves.mat` containing all eight displayed methods. Select the best terminal run over ten starts before restricting the displayed interval to 10 seconds. The inset uses the same runs. PDF, EPS and FIG are saved. |
| [8](plot_mnist_paper.m) | MNIST `rank_20` with manifest, runs and classification records. Classification requires the Statistics and Machine Learning Toolbox. |

If you already have an eight-method Enron report, pass its file path directly to `plot_enron_best_fit_inset`, for example `plot_enron_best_fit_inset('D:/NTCPF/enron_fit_curves.mat')`.

## Enron

[run_real_paper10.m](run_real_paper10.m) sets rank five, ten starts, KKT tolerance 1e-6 and inner tolerance 0.1. Edit `settings.action` and rerun the script for each step. For exact replay, set `settings.prepared_file` to the original prepared MAT file with the double tensor `Y` and its provenance in `metadata`. The `'collinearity'` action reports input diagnostics.

To prepare the tensor from scratch, set `settings.csv_file` to the full path of your local `emails.csv` from the [Enron email dataset](https://www.kaggle.com/datasets/wcukierski/enron-email-dataset) and select `'prepare'`. The [Python 3 script](r4u_enron_rebuild.py) uses the standard library to construct a 200 × 200 × 196 tensor. A fresh reconstruction can differ from the original study tensor. Once a prepared tensor is available, run `'plan'` and then `'new'` to generate the records for Fig. 7.

## MNIST classification and Figure 8

[run_mnist_paper10.m](run_mnist_paper10.m) uses the four baselines and seven Halpern variants shown in Fig. 8. Ten shared initializations give 110 factorization runs. The rank is 20, the KKT tolerance is `1e-4` and the HALS inner tolerance is `0.3`. The periodic safeguard is off, so `q = 5` and `theta = 0.1` have no effect on this study.

Start in `paper/` and run `RunMeFirst`. The full comparison needs the solver dependencies above. Classification and box plots require MATLAB's Statistics and Machine Learning Toolbox. To check dictionary construction and NNLS on small synthetic inputs without downloading MNIST or fitting a CP model, run `test_mnist_inductive_helpers`.

Set `settings.action` in [run_mnist_paper10.m](run_mnist_paper10.m), save and run the script for each stage.

| Action | What it does |
| --- | --- |
| `'plan'` | Preview the workload. With a prepared split, also check the saved inputs. This is the default and starts no downloads or solves. |
| `'prepare'` | [Read the official training and test splits](r4u_prepare_mnist.m) and write separate MAT files. Missing IDX archives are fetched only in this stage when `settings.auto_download=true`. |
| `'new'` | Factor the training tensor from the shared starts. Use `'resume'` for an interrupted study with matching settings and source files. |
| `'classify'` | [Train and evaluate the classifiers](r4u_classify_mnist.m) using the saved training factors. This stage does not refit the tensor. |
| `'paper'` | [Redraw both panels](plot_mnist_paper.m) from the saved histories and classification results. No factorization or SVM training is repeated. |

For offline preparation, set `settings.auto_download=false` and place `train-images-idx3-ubyte`, `train-labels-idx1-ubyte`, `t10k-images-idx3-ubyte` and `t10k-labels-idx1-ubyte` in `paper/dataset/mnist/`. The reader accepts raw IDX files and the standard gzip archives. The repository contains the workflow, without raw MNIST images or precomputed results.

With seed 1, the preparation script samples 1,000 training images per digit without replacement and divides pixel values by 255. Only the 28 × 28 × 10,000 training tensor is factorized. For each valid last accepted iterate within the time budget, the [dictionary helper](r4u_mnist_frozen_dictionary.m) normalizes the spatial columns and absorbs their norms into the training codes. The standardized one-versus-one linear SVM uses a box constraint of 1. All 10,000 official test images are [encoded by nonnegative least squares](r4u_mnist_encode_nnls.m) with this dictionary fixed. Test labels are used for scoring and split validation.

Results are written under `allatonce/results/real_data/<study_name>/mnist/rank_20/`. Classification writes `mnist_classification_by_trial.csv`, `mnist_classification_summary.csv` and `mnist_classification.mat`. The trial CSV stores fractions, while the summary's accuracy columns and the plotted data use percentages. The `'paper'` action writes `paper_figures/mnist_median_fit_inset_100s_5s_wide.pdf` and `paper_figures/mnist_classification_wide.pdf`. The upper panel uses the pointwise median of accepted fits across starts, including runs that miss the KKT target. To replot an existing study, call `plot_mnist_paper(result_dir)` with the directory containing `manifest.mat`, `runs/` and the classification results.

## Source map and attribution

- [ncpd_algos](ncpd_algos/) contains the HALS sweeps, Halpern updates, reference sweep and HER.
- [utils](utils/) contains tensor products, regularized objectives and KKT evaluation.
- [revision](revision/) contains shared routines, problem generators and baseline adapters.
- [allatonce](allatonce/) contains the paired study engine, native solver interfaces and diagnostics.
- [AUTHOR_CREDITS.md](AUTHOR_CREDITS.md) records source attribution and links to the third-party license.
