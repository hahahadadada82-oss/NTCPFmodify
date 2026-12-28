# Halpern acceleration for nonnegative CP factorization

This directory contains the MATLAB implementation for third-order nonnegative CP factorization. The comparison includes AHALS, HER, inexact Gauss–Newton (GN), L-BFGS-B and the Halpern variants. All three experiment launchers start in **plan mode**. Planning displays the workload without running solvers.

## First run

Start MATLAB in this directory. In a checkout of NTCPFmodify, first run `cd paper`. Avoid adding both implementations to the MATLAB path with `genpath`.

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

Use MATLAB R2024a with the JVM enabled. The dense kernels use numeric arrays. The GN baseline requires a separate [Tensorlab](https://www.tensorlab.net/) installation with `nlsb_gndl`, `cpdgen`, `mtkrprod` and `mpcg`. Point `settings.tensorlab_root` to this installation in the launcher, or make it available on the MATLAB path. Tensorlab is not redistributed.

The [L-BFGS-B-C sources](L-BFGS-B-C-master/) are included. Set up a MATLAB-compatible C compiler with `mex -setup C`. On Windows, set `settings.mingw_root` or `MW_MINGW64_LOC` to the MinGW root containing `bin/gcc.exe`. The launcher calls [requirements.m](requirements.m) when solving. It builds the required MEX files locally. The generated adapters, compiler binaries and datasets are excluded from this directory.

## Synthetic experiments

Edit the three controls near the top of [run_experiments.m](run_experiments.m). Inspect `settings.action = 'plan'` before changing it to `'new'`. Use `'resume'` for an interrupted study with matching settings and source files, or `'analyze'` to summarize saved runs. Changing the protocol selects a separate output location.

| `protocol` | `screen` at rank 5 | KKT tolerance | Class for follow-up studies |
| --- | --- | --- | --- |
| `'standard'` | C01 through C06 | 1e-6 | C02, low collinearity with noise |
| `'high'` | C03 and C04 | 1e-4 | C04, high collinearity with noise |

The rank-five screen uses 200 × 200 × 200 tensors, ten instances per class and ten shared starts per instance. C01/C02 and C03/C04 use target pairwise column cosines of 0.2 and 0.95, respectively. C05/C06 use sparse factors. In each pair of classes the second adds noise. The seed is 1. The budgets are 1,000 outer iterations and 600 seconds per run. The full standard screen has 13,800 planned solves.

| `settings.study_stage` | Purpose and inputs |
| --- | --- |
| `'screen'` | Run the four baselines and 19 Halpern configurations with the periodic safeguard disabled. |
| `'inner'` | Use the matching screen inputs to vary the inner tolerance over 0.3, 0.01 and 1e-4. The 0.1 setting comes from the screen. GN and L-BFGS-B do not use the HALS inner tolerance. |
| `'rank25'` | Generate fresh shared rank-25 inputs for the selected noisy class. Compare the four baselines and the selected variants in one batch. |
| `'safeguard_ablation'` | Run fresh paired OFF and ON variants on saved screen inputs. The presets select 5 × 5 starts on C02 and 10 × 10 on C04. Use the separate helper below when the unchecked results are already available. |
| `'manual'` | Define a custom case, methods and output location. The manual safeguard flag applies to this stage. |

The rank-25 preset groups the selected methods for convenience. A relative gap defined over the methods in a batch depends on that set. To reproduce the original five-method C04 timing comparison, exclude `AHALS-HFB-E-BF` from the rank-25 C04 list and use a distinct selection name. Use paired endpoint objectives for cross-batch comparisons.

## Safeguard and stopping

The main comparisons, including both inner-tolerance and higher-rank presets, run **without** the periodic safeguard. The safeguard settings used when it is enabled are

~~~matlab
settings.check_interval = 5;
settings.study_q_values = 5;
settings.safeguard_decrease_fraction = 0.1;
~~~

For a checkpoint `Z`, reference `B` and candidate `H`, the acceptance test on the regularized objective is

$$ F(Z)-F(H) \geq \theta\,[F(Z)-F(B)], \qquad \theta=0.1. $$

The periodic check uses `q = 5`. A failed check selects the reference. The KKT criterion is evaluated at every actual outer iterate in either mode. The safeguard parameter is distinct from the HALS inner tolerance, which also defaults to 0.1. The separate experimental local line search is disabled. The stationarity result applies to accumulation points of safeguarded checkpoints.

To run **only the guarded variant** against existing unchecked results, point `sourceDir` to the completed class directory containing `manifest.mat`, the shared inputs and the four baselines. The following example previews the additional jobs for rank-five C04.

~~~matlab
RunMeFirst
sourceDir = fullfile(pwd,'allatonce','results','studies', ...
    'paper_high_kkt1e4','01_screen','C04_dense_high_noisy_R5');
targetDir = fullfile(pwd,'allatonce','results','paired','C04_R5_BF_q5_theta0p1');
opts = struct('action','plan','check_interval',5,'theta',0.1);
opts.methods = {'AHALS-HFB-E-BF'};
r4u_rerun_guarded_paired(sourceDir,targetDir,opts);
~~~

Inspect the plan before switching `opts.action` to `'new'`. For rank-25 C04, select the matching rank-25 directory, an unused target directory and `{'AHALS-HFB-E-AF'}`. This helper keeps the original baselines and unchecked records intact.

## Results and figures

The default output root is `allatonce/results/`. The `studies/` subdirectory contains the input banks and screen results. Follow-up studies are in `selected/` or `safeguard_ablation/`. Keep each study's manifest and input files together. Old workspaces may use different source signatures or stopping rules. Keep them separate and retain the original code for exact resumption.

After the corresponding studies finish, `plot_main_kkt_profiles` reads saved profiles. Use `plot_inner_with_baselines('plan')` to check the saved inner studies and `plot_inner_with_baselines('plot')` to reuse the matched screen times for GN and L-BFGS-B. These plotters run no solvers.

## Enron and optional data workflows

[run_real_paper10.m](run_real_paper10.m) defaults to Enron at rank five with ten shared starts. Change `settings.action` to `'prepare'` to build or validate the input, then use `'plan'` and `'new'`. Automatic downloads are disabled. When reconstructing from CSV, use a full `emails.csv` file in `paper/dataset/` or the repository root. A Git LFS pointer is insufficient. The reconstruction uses Python 3 and its standard library. Set `settings.python_executable` if needed.

The CSV workflow defines a documented 200 × 200 × 196 reconstruction. For exact comparisons with an existing tensor, set `settings.enron_rebuild_from_csv=false` and specify `settings.enron_prepared_file` and `settings.enron_variable`. Additional helpers support COIL-20 and neuronal images.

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
