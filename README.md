# Experiment workflow

This repository contains the nonnegative CP experiments for the Halpern acceleration study. The synthetic experiments have one editable launcher, `run_experiments.m`, and one environment setup script, `requirements.m`. Original real-data median plots and downstream classification scripts are retained separately.

This cleanup is published on `reviewer4-cleanup-20261207`. The original `reviewer4-revision-20261130` branch remains available for continuing existing batches with their recorded source versions. For new supplements in a separate checkout, point `study_root` to the original input bank as described in sections 3 and 10.

## 1. Set up MATLAB

Open MATLAB with the repository root as the current folder. Run scripts from the Command Window or MATLAB Editor, rather than inside a nested function workspace.

```matlab
cd('E:\path\to\NTCPFmodify');
requirements
```

`requirements` restores paths, finds the selected external solvers, and prepares missing or outdated native interfaces. It does not download packages or start experiments. Its default Windows compiler location is `D:\mingw81`, containing `bin\gcc.exe`. A working compiled interface is reused after a MATLAB restart.

The dependency paths can be set in `run_experiments.m`:

```matlab
settings.mingw_root = 'D:\mingw81';
settings.tensorlab_root = '';  % Existing MATLAB path or an installation in the repository
settings.lbfgsb_root = '';     % Existing MATLAB path or an installation in the repository
settings.auto_setup = true;
```

With `auto_setup=true`, running the launcher prepares only the engines required for the selected jobs. An AHALS/HER-only batch does not require Tensorlab, a MEX compiler, or L-BFGS-B. Calling `requirements` directly prepares all four baseline families unless `requirements_selected_bases` is supplied first.

| Dependency | Purpose | Source |
|---|---|---|
| L-BFGS-B-C | Original L-BFGS-B interface and the continuous-iteration hook | [Official repository](https://github.com/stephenbeckr/L-BFGS-B-C) |
| Tensorlab | Bound-constrained inexact Gauss-Newton implementation | [Official website](https://www.tensorlab.net/), [documentation](https://www.tensorlab.net/doc/), [license](https://www.tensorlab.net/license.txt) |
| Tensor Toolbox | Original tensor and auxiliary workflows | Included third-party files retain their notices |

Tensor Toolbox and Tensorlab are different packages. The native adapter expects Tensorlab's `nlsb_gndl`, `cpdgen`, `mtkrprod`, and `mpcg` APIs. L-BFGS-B-C source commit `164463486a20a5185dd087c2636b6b278a297e4b` is the recorded upstream reference; preserve its license with an installation. External solver packages are not downloaded by this project. Legacy dependency errors that mention `revision/baselines/README.md` refer to the setup instructions now consolidated here.

`settings.run_checks=true` runs the checks appropriate to the selected engines before solving. Passing structural checks is not evidence of algorithm performance on the formal instances. The cleanup was checked statically; it was not validated by executing MATLAB or compiling MEX files in the editing environment.

## 2. Edit the single configuration block

All options must be edited in the **USER CONFIGURATION** block of `run_experiments.m`. The script initializes `settings` itself, so setting fields in the Command Window and then running the file does not override that block.

```matlab
run_experiments
```

Start with `settings.action='plan'` to print the actual cases, methods, pairing counts, safeguard policies, and output directories. Planning creates no tensor bank, solver results, or native builds. Then save the desired action in the same file and run it again.

| Action | Behavior |
|---|---|
| `new` | Start the configured stage or a new manual batch. |
| `resume` | Continue the same configuration and source version, retaining compatible completed runs. |
| `analyze` | Regenerate summaries and figures from completed saved results; no solver runs. |
| `plan` | Validate and print the configuration only. |
| `median` | Optional manual plotting of saved trajectories, described below. |

The stage planner determines the cases and method lists for study stages. The manual-only fields at the end of the configuration block apply when `study_stage='manual'`; they do not replace a study stage's method grid or safeguard policy. `output_root` is also used by the dedicated safeguard ablation.

### Current common protocol

The configured main protocol uses tensors of size `200 x 200 x 200`, rank 5, 10 independent tensor instances, and 10 distinct starts per instance. Every method receives the same tensor and initial factors for a given `(instance,start)` pair. There are 100 paired problems per case, not 100 independently generated tensors.

The shared seed is 1, the iteration cap is 1000, the time cap is 600 seconds per solver run, and the regularized KKT threshold is `1e-6`. The inner scan cap is 500 and the parent AHALS inner tolerance is `0.1`. The ridge coefficient `xi=1e-30` belongs to the optimized objective; it is not observation noise.

KKT is checked at every actual iterate, whether the Halpern safeguard is enabled or disabled. `check_interval` controls acceleration acceptance checks only. Reported sums of time caps are upper-budget totals, not runtime predictions.

| Case | Factor structure | Pairwise column cosine | Observation noise |
|---|---|---:|---|
| C01 | Dense | 0.2 | None |
| C02 | Dense | 0.2 | Additive 3, multiplicative 3 |
| C03 | Dense | 0.95 | None |
| C04 | Dense | 0.95 | Additive 3, multiplicative 3 |
| C05 | Sparse | Not controlled | None |
| C06 | Sparse | Not controlled | Additive 3, multiplicative 3 |

The sparse zero probability is `0.8`. The noisy cases use `study_noisy_levels=[3,3]` and `study_noise_distribution='half-normal'`. The two values parameterize two consecutive noise stages; they do not mean the final tensor has exactly 3% total noise. Each stage uses the multiplier `sqrt(ell/(100-ell))`, and the realized relative noise is saved with the generated instance.

## 3. Screen the six cases and select variants

For a complete new screening experiment, use:

```matlab
settings.study_stage = 'screen';
settings.action = 'new';
settings.study_case_ids = [];
settings.study_include_hc = true;
```

The full screen contains AHALS, HER, GN, L-BFGS-B, 18 AHALS-Halpern configurations (`HA/HFA/HFB x N/E/R x BF/AF`), and one HC configuration: 23 methods in total. The Halpern screen is unchecked. The screen does not use `study_methods_by_case`; inspect its figures before choosing variants yourself.

For an interrupted screen, keep the original study identity and protocol, set `action='resume'`, and optionally restrict `study_case_ids`, for example `[5,6]` for the two sparse cases. Every requested input/run is still subject to the original resume checks.

Screen results are stored under:

```text
allatonce/results/studies/<study_name>/01_screen/<case_tag>/
```

`study_root` is the parent directory containing `<study_name>`. Leave it empty for the local `allatonce/results/studies` directory. When using an original input bank from another checkout, set it to that checkout's `allatonce/results/studies`, not to an individual case folder.

### Current supplementary selections

```matlab
settings.study_case_ids = [2,4];
settings.study_selection_name = 'noisy_dense_methods_v1';
settings.study_selected_methods = {};
settings.study_methods_by_case.C02 = { ...
    'AHALS-HFB-E-BF','AHALS-HFB-R-AF','AHALS-HFA-E-BF','AHALS'};
settings.study_methods_by_case.C04 = { ...
    'AHALS-HA-R-AF','AHALS-HFB-E-AF','HER'};
```

These are complete per-case lists. Supplementary stages do not insert other baseline controls into these lists. Cases with different method lists are analyzed separately rather than pooled into one cross-case performance profile.

The current paper workflow uses performance profiles and endpoint distributions. Synthetic median plots are optional. No median experiment is required before proceeding to the supplements.

## 4. Run the safeguards as a separate experiment

Two safeguard routes remain available. Both keep KKT checks at every iterate; a rejection refers to a completed safeguard decision, not to all intermediate accelerated steps.

### Selected guarded runs

```matlab
settings.study_stage = 'safeguard';
settings.action = 'new';
settings.study_q_values = 5;
settings.safeguard_decrease_fraction = 1;
```

This stage uses the selected methods on the saved screen inputs, with guarded acceptance for the Halpern variants. At the parent check interval, it requires reuse of the selected baseline records and therefore requires matching screen source signatures, configuration, and complete baseline records. It has no source-mismatch fallback. For a cleaned checkout using an older screen input bank, use the fresh paired `safeguard_ablation` route below. Results are under `allatonce/results/selected/<selection_name>/02_safeguard/q005/<case_tag>/`.

### Fresh paired OFF/ON ablation

Use this route when measuring safeguard overhead and behavior with newly timed OFF and ON runs:

```matlab
settings.study_stage = 'safeguard_ablation';
settings.action = 'new';
settings.study_ablation_name = 'theta1_q5_q10';
settings.study_ablation_datasets = 3;
settings.study_ablation_starts = 3;
settings.study_q_values = [5,10];
settings.safeguard_decrease_fraction = 1;
```

The ablation selects only the AHALS-Halpern methods from each case list. It imports the exact screen tensors and initial factors, then computes one fresh unchecked arm and a fresh guarded arm for each requested interval. It does not copy old solver timings. Only the requested intervals are scheduled. Increase the independent ablation counts to 10 and 10 for the complete paired bank, using a new ablation name when changing a frozen configuration.

The safeguard parameter `settings.safeguard_decrease_fraction` is a **prescribed fixed real scalar theta in (0,1]** for each run. The acceptance condition is `F(checkpoint)-F(candidate) >= theta * (F(checkpoint)-F(reference))`. The examples above use theta=1 only as a configurable default; smaller positive fractions are allowed. Rejection selects the reference point. The chosen theta is recorded in the job configuration, manifest, console plan, and `guard_ablation_summary.csv`. Use a distinct `study_ablation_name` for every changed fraction, for example `theta0p7_q10`. Do not reuse a former ablation directory under a different theta. The older theta=1 job identifiers are retained for historical analysis.

The numerical update kernels already support the parameter and are unchanged. A fixed positive theta preserves the reference-descent convergence argument, under its original assumptions; it does not guarantee recovery of all true components. The unchecked arm has no safeguard and no convergence guarantee from that argument.

Results are under `allatonce/results/safeguard_ablation/<selection_name>/<ablation_name>/`. Read `guard_ablation_summary.csv` and `guard_ablation_by_run.csv` for the paired OFF/ON comparison. Use the per-arm `safeguard_summary.csv` and `safeguard_by_run.csv` for actual completed checks and rejections. Evaluate rejection rates together with KKT success, paired time comparisons, and endpoint quality; a low rejection rate alone does not establish global acceleration or convergence of an unchecked variant.

### Optional historical `main` stage

`study_stage='main'` creates a selected unchecked main comparison. This route requires the corresponding selected guarded results and performs strict solver-result reuse checks. It is not needed to reuse already completed screen figures, and it is not a prerequisite for the unchecked inner or rank-25 supplements below.

## 5. Run the unchecked inner-tolerance supplement

Keep the parent protocol and case selections, then use:

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
settings.study_inner_cases = [2,4];
settings.study_inner_datasets = 10;
settings.study_inner_starts = 10;
settings.study_inner_tolerances = [0.3,1e-2,1e-4];
settings.study_inner_safeguard = false;
settings.inner_tolerance = 0.1;
```

The inner-specific counts control this stage independently. This schedules six jobs: two cases at three new tolerances. The existing screen results and figures supply the `0.1` reference; it is deliberately absent from the new sweep, so the launcher neither reruns nor copies that tolerance's solver results.

The other tolerances use the exact saved screen tensors and starts. The planner prints `guard=0`, and execution verifies that every job is unchecked. Outputs go to `allatonce/results/selected/<selection_name>/04_inner_off/delta_<value>/<case_tag>/`.

For interruption recovery with the same checkout and configuration, set `action='resume'`. A completed compatible `0.3` job is retained. An accidental partial `0.1` destination is excluded from the requested-tolerance summary when `0.1` is absent from the list. No deletion of original screen figures is needed.

The stage summary describes the three requested tolerances. To present all four tolerances in the paper, use the original screen `0.1` results alongside these supplemental results. An overlaid time-ratio profile must use the same comparison method set and paired problems at every tolerance; simply hiding extra curves from a 23-method profile does not recompute its normalization.

### Continue a partially completed C04 batch using fewer starts

If the unchecked C04 inner-tolerance study was initially scheduled with 10 starts per tensor, but only the first five starts are now needed, use `resume_inner_10x5.m`. Copy this file alone to the **original** checkout whose numerical sources and native binaries produced the partial results. Do not replace that checkout with the cleaned version. Stop the old MATLAB batch before starting the reduced study.

```matlab
resume_inner_10x5('plan');  % Inspect retained records and remaining solves
resume_inner_10x5;          % Start or resume the reduced study
```

Defaults are the original `noisy_dense_methods_v1` selection and the new `noisy_dense_methods_inner10x5_v1` selection. The helper reads the saved C04 job configuration; no launcher edits are required. Optional selection-name arguments are supported, for example `resume_inner_10x5('run',old_name,new_name)`. Do not run the original batch and the reduced continuation concurrently.

The continuation checks the existing manifests and imports only the requested completed records into a separate selection directory. The original 10-start results remain intact. All three new tolerances use the same first five starts for each of ten instances. The 0.1 screen records supply an analysis-only reference on the same 50 pairs; no solver runs at 0.1. The helper uses the existing block solvers and source-version checks, with safeguards disabled as recorded in the original inner study. The new stage lives in `allatonce/results/selected/noisy_dense_methods_inner10x5_v1/04_inner_off`. Its `summary` folder compares the three newly scheduled tolerances. The separate `screen_reference_0p1_analysis_only` folder contains the 0.1 reference figures. A four-tolerance combined timing summary is produced only if the historical screening source and MATLAB environment match; otherwise retain the reference plots separately. The new destination keeps import provenance and does not change the source manifest.

### Add GN and L-BFGS-B to completed inner-tolerance comparisons

Use `plot_inner_with_baselines.m` in the original experiment checkout. This is an optional postprocessing entry for the completed C02/C04 studies at inner tolerances `[0.3,0.01,0.0001]`. It preserves all old solver files and copies only the required compact records into separate analysis views. GN and L-BFGS-B are independent of the AHALS inner threshold, so their records are shared across all three tolerance settings.

```matlab
plot_inner_with_baselines('plan');   % Inventory the completed paired data and provenance
plot_inner_with_baselines('plot');   % Reuse matching original screen GN/L-BFGS-B results
```

To process just the low- or high-collinearity case, pass `2` or `4` as the second argument. The optional third argument supplies the corresponding selection name(s). By default, both C02 and C04 use the original complete `noisy_dense_methods_v1` selection and require 10 instances with 10 starts each. To use a differently sized saved selection, pass its name explicitly; the helper infers the exact counts from those saved inner manifests. The new profiles are recomputed using the enlarged method set, rather than overlaying already-normalized curves. The optional per-case sensitivity summary reuses the same baseline observations at every tolerance (these are not independent new replicates).

The strict `plot` mode requires saved original numerical source signatures, MATLAB/platform metadata, native engine identities, shared budgets and exact saved tensor/initial factors. If a different screen source was used, `plot_inner_with_baselines('plot_historical')` produces a separate explicitly labelled historical descriptive view with both original provenances retained. It is not a same-version timing comparison. For a strict new timing comparison instead, restore the original inner-study checkout and native dependencies and call `plot_inner_with_baselines('rerun')`. This solves the two controls only once per case, under the same inner-study numerical source/environment, and uses those records for all three plots. It does not rerun any completed Halpern/AHALS/HER trials. The normal source checks remain in force.

Outputs are under `allatonce/results/inner_with_baselines/<selection_name>/<case_tag>/<strict|historical|rerun>/delta_<value>/` for each tolerance and in the mode directory's `summary/`. The separate analysis-only manifests retain record hashes and both solver-source identities. Newly timed controls, if requested, are in `<case_tag>/rerun_controls/`. The original manifests/results remain unchanged.

## 6. Run the unchecked rank-25 supplement

After the inner supplement, change the stage and keep its unchecked switch:

```matlab
settings.study_stage = 'rank25';
settings.action = 'new';
settings.study_case_ids = [2,4];
settings.rank = 5;
settings.study_rank = 25;
settings.study_rank25_safeguard = false;
settings.study_rank25_inner_tolerance = [];  % Inherit the frozen parent tolerance
settings.datasets = 10;
settings.starts = 10;
```

`rank=5` remains the parent screening protocol. Only `study_rank` changes the supplemental tensor rank. This stage generates new rank-25 tensors and shared initial factors; it does not reinterpret rank-5 data as rank 25. There is one unchecked job per selected case and no guarded-arm prerequisite. Results go to `allatonce/results/selected/<selection_name>/05_rank25_off/<case_tag>/`. To use a different rank-25-only inner stopping tolerance, retain `settings.inner_tolerance` at the recorded R5 value (normally 0.1), and set, for example, `settings.study_rank25_inner_tolerance=0.3`. Use a new `study_selection_name`, such as `noisy_dense_rank25_tol0p3_v1`, so old rank-25 manifests/stage jobs cannot collide. The optional setting changes only R25 jobs and their identity, and leaves the parent screen protocol unchanged. Empty or omitted inherits the parent value. The allowed scalar norm ratio lies in [0,1]. With a different tolerance, the automatic rank-summary comparison to the original R5 screen is intentionally skipped by its matching-protocol check; the R25 plots and results are retained. For a controlled comparison of ranks, compare against the existing R5 inner study with the same tolerance and method set. A repeated fresh R25 study with the same numerical code and seed regenerates the same reproducible data, while resume reuses its saved R25 bank.

## 7. Read results or regenerate figures

The saved class directory contains `manifest.mat`, `instances/`, `initials/`, and `runs/`. Keep these together for exact pairing, further analysis, and compatible resume operations. Analysis refreshes its generated figures and tables; deleting existing PDFs first is unnecessary. It does not delete completed solver records.

| File | Main interpretation |
|---|---|
| `all_methods_kkt_profile.pdf` | Time-ratio performance profile for attaining the common regularized KKT threshold. |
| `all_methods_objective_distribution.pdf` | Distribution of the unregularized objective at the last eligible in-budget point. |
| `all_methods_factor_recovery_distribution.pdf` | Saved in-budget factor recovery diagnostics where true factors are available. |
| `time_to_kkt_target.csv` | Per-pair time to the common KKT target. |
| `endpoint_distribution_by_run.csv` | Individual endpoint observations underlying the distribution figures. |
| `endpoint_distribution_summary.csv` | Summaries of those endpoint observations. |
| `quality_by_run.csv`, `quality_summary.csv` | Timing, success, fitting and other available quality diagnostics. |
| `safeguard_summary.csv`, `safeguard_by_run.csv` | Completed safeguard checks, rejection counts and associated timing. |
| `analysis_coverage.mat` | Actual paired coverage of the saved batch. |

For a problem pair `p` and method `s`, the KKT profile uses the ratio of its time to target to the fastest successful selected method's time on that same pair. The vertical axis counts the fraction of paired problems with ratio at most `tau`; failed target attainments remain failures. This is not the fraction of runs completed before an absolute wall-clock time. Objective and factor distributions provide separate information about attained solution quality.

To analyze one saved class without launching solvers, edit:

```matlab
settings.study_stage = 'manual';
settings.action = 'analyze';
settings.existing_dir = 'E:\path\to\saved\C02_dense_low_noisy_R5';
```

The manifest supplies its configuration; newly edited numerical parameters are ignored. Analysis uses completed saved records, and the coverage information must be checked when a batch is incomplete. The launcher restores project analysis paths without building native interfaces in this mode. For an entire existing study stage, keep the original stage configuration and set `action='analyze'` instead.

## 8. Optional manual experiments and saved median plots

Use `study_stage='manual'` for experiments outside the six-case protocol. The optional manual section includes `factor_type`, `collinearity`, noise parameters, source/output folders, and method selection. Common dimensions, rank, sample counts, budgets, and solver settings remain in the earlier sections.

```matlab
settings.study_stage = 'manual';
settings.action = 'new';
settings.factor_type = 'dense';
settings.collinearity_mode = 'pairwise';
settings.collinearity = [0.2,0.95];
settings.noise_levels = [3,3];
settings.halpern_safeguard = false;
settings.method_mode = 'grid';
settings.base_methods = {'AHALS'};
settings.standalone_methods = {'HER','GN','L-BFGS-B'};
settings.steps = {'HA','HFA','HFB'};
settings.modifications = {'N','E','R'};
settings.projections = {'BF','AF'};
```

This grid contains 22 methods, without HC. To include HC manually, add it to `steps`; it is represented once for each base. For an explicit list, use `method_mode='custom'` and edit `custom_methods`; missing unaccelerated base controls are inserted automatically. Optional all-at-once acceleration can be selected by placing `GN` or `L-BFGS-B` in `base_methods`. The paper's default screen uses these two solvers as standalone baselines.

Leave `new_output_dir` and `source_class_dir` empty for a collinearity list. A nonempty `source_class_dir` must be a compatible saved class containing a manifest and paired inputs; it is not a folder containing only historical `Y.mat` and `initialset.mat` files. Manual `resume` uses `existing_dir` and its saved manifest.

For optional synthetic median plots from saved trajectories:

```matlab
settings.study_stage = 'manual';
settings.action = 'median';
settings.existing_dir = 'E:\path\to\saved\class_directory';
settings.median_methods = {'AHALS','AHALS-HFB-E-BF','HER'};
settings.median_dataset = 1;
settings.median_axis = 'time';
settings.median_output_dir = '';
```

Every selected method must exist in that manifest. This route plots saved data without rerunning solvers. It chooses an actual median-endpoint run from the starts of one fixed tensor and retains its recorded stopping range. It is separate from the original real-data median routines below.

## 9. Original real-data median and downstream workflows

The original scripts and their dependencies are preserved, including their existing comments, saved conventions, and any local data paths. Cleanup does not translate or revise those protected files. `ncpd_algos/test_realdata.m`, `test_forplot_realdata.m`, and `main.m` are archived workspace templates; some retain older function signatures and expect preloaded variables. They are not advertised as fresh end-to-end commands in this workflow.

For already prepared original result structs, the retained real-data plot entry is:

```matlab
% Load actual prepared structs r1, r2 and r3 from your saved results first.
% Required fields include f, mf_iter, f_t, mf_t and t.
median_plot_real(r1,r2,r3,14,{'Method 1','Method 2','Method 3'});
```

Run original setup scripts such as `RunMeFirst` before loading saved workspace variables, because the archived setup clears the workspace. The original plot's scaling, export naming and preprocessing conventions remain unchanged. `test_for_classification_task.m` retains its original COIL-20 path and classifier protocol. `plot_for_classification_task.m` contains archived numerical observations; it does not automatically recompute classification results from a new decomposition batch.

### Prepared observed tensors and COIL-20

The retained `revision/round2` workflow supports prepared observed tensors separately. A `.mat` input must contain numeric `Y` and a `metadata` struct with `dataset_name`, `preprocessing`, and `objective_space`. Optional labels must match the third tensor mode. Real neuronal/Enron preprocessing is not synthesized by the driver. The tracked `dataset/high_dim_image.mat` and `emails.csv` entries use Git LFS; obtain the corresponding LFS content before using those data files.

For the existing COIL-20 route, provide the actual 1440 processed PNG images, each `128 x 128`, with 20 object labels and 72 views per object:

```matlab
rr2_prepare_coil20(image_dir,prepared_file);
options = struct('methods',{{'HER','HFA-E-BF','HFB-E-BF'}}, ...
    'starts',20,'max_time',600,'max_iters',1000, ...
    'inner_tolerance',0.1,'stop_tolerance',1e-6, ...
    'halpern_safeguard',false);
real_dir = rr2_run_observed(prepared_file,20,'legacy-paper',observed_out,options);
rr2_plot_accuracy(real_dir);
classification = rr2_classify_coil20(real_dir);
```

Set `image_dir`, `prepared_file`, and `observed_out` to the actual local paths before calling these functions. The prepared filename must be new. This retained interface uses its original method IDs, such as `HFA-E-BF`, without the newer `AHALS-` prefix. Its classification requires MATLAB functions `cvpartition`, `templateSVM`, `fitcecoc`, and `boxplot`. It uses paired transductive CP features and fixed linear-SVM training fractions of 0.7 and 0.3, writing `coil20_classification_by_trial.csv`, `coil20_classification.mat`, and `coil20_classification.pdf`.

Historical standalone `Y.mat`, `X_true.mat`, and `initialset.mat` archives remain supported by `legacy_instance_median_example.m` and `rr2_run_legacy_median`. That route reruns the chosen methods on the imported data; it is not a plot-only substitute for already saved scalar trajectories.

## 10. Continue existing runs without mixing source versions

Keep the original checkout for batches already in progress. Resume those batches there with the source version and settings that produced their manifests. The cleaned checkout has a different recorded source identity; copying its files over an active batch can trigger the source-signature protection even when an edit appears cosmetic. Do not bypass that protection or replace saved signatures.

Existing completed figures remain usable. Read-only analysis can use the compatible saved result schema without recomputing solvers. New supplements can import the original tensors and initial factors by pointing `study_root` to the original study parent, while writing to the cleaned checkout's separate result directory. Solver-result reuse is stricter than input reuse and requires matching provenance. The existing `inner_tolerance=0.1` figures need neither a new solver run nor a copied result bank.

For fair elapsed-time comparisons, run timing batches under comparable machine load. Preserve the saved budgets, KKT threshold, tensor bank, starts, and method set when reporting paired comparisons.

## Code attribution

The following source files contain original attribution comments crediting **Andersen Man Shun Ang**:

- `ncpd_algos/BCD_blkUpdt.m`
- `ncpd_algos/dim_norm_mode.m`
- `ncpd_algos/ini_her.m`
- `utils/objfun.m`
- `utils/objfun_regu.m`
- `utils/tensorForm.m`
- `utils/unfold3mode.m`
- `utils_result/getChop.m`
- `utils_result/getMin.m`
- `utils_result/getResult.m`

The included third-party Tensor Toolbox retains its own copyright and license notices.
