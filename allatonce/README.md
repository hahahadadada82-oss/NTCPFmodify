# Unified AHALS, GN and L-BFGS-B experiments

Use the root **`run_experiments.m`** (plural). Edit its configuration section, then run it. The singular `run_experiment.m` is a compatibility alias and has no separate settings.

The launcher combines the existing AHALS/HER block algorithms with the continuous whole-variable GN/L-BFGS-B algorithms. It provides shared tensor instances and initializations, common stopping targets and budgets, time-based performance profiles, and endpoint-quality tables. Method selection for the separate median plots remains manual. See [the Chinese execution guide](../UNIFIED_EXPERIMENTS_zh.md).

## Start or restore a MATLAB session

```matlab
repo = 'E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130';
cd(repo);
run('run_experiments.m');
```

The defaults `settings.auto_setup=true` and `settings.mingw_root='D:\mingw81'` let the launcher call `requirements.m` for the selected engines. On Windows the compiler folder must contain `bin\gcc.exe`. Valid standard and continuous L-BFGS-B MEX files are reused; missing or outdated interfaces are prepared when necessary. Toolboxes are discovered from the configured paths or local installations; this setup does not download them.

| Selected engines | External dependencies |
| --- | --- |
| AHALS/HER only | No Tensorlab, L-BFGS-B MEX or MinGW requirement. |
| GN | Tensorlab functions, including `nlsb_gndl`, `cpdgen`, `mtkrprod` and `mpcg`. |
| L-BFGS-B | L-BFGS-B-C sources and the continuous MEX interface; MinGW on Windows. |

Tensor Toolbox and Tensorlab are different packages. Tensor Toolbox does not supply the Tensorlab GN solver.

You can still run `requirements` separately after restarting MATLAB. Unless `requirements_selected_bases` is explicitly supplied, that standalone script prepares all four engine families. The unified launcher supplies the selected families automatically.

For a configuration-only preview, set `settings.action='plan'`. It prints methods, paired-run counts, budgets and output paths without generating tensors, running solvers or compiling interfaces. The default `settings.run_checks=true` requests the selected block/native checks and, for guarded external variants, window and native-recovery checks before a new experiment. These checks must execute in the actual MATLAB/toolbox environment; static parsing alone does not establish runtime correctness.

## Choose the experiment

Current launcher defaults:

| Setting | Default |
| --- | --- |
| Dimensions / rank | `[200,200,200]` / `5` |
| Dense-factor collinearity | `pairwise`, every distinct column-pair cosine `0.95` |
| Observation noise | `[0,0]` |
| Ridge coefficient / data normalization | `xi=1e-30` / `false` |
| Instances / shared initializations per instance | `1` / `3` |
| Maximum outer transitions / seconds per run | `1000` / `60` |
| Common regularized KKT tolerance | `1e-6` |
| Safeguard / window length | `true` / `5` |
| AHALS inner norm-change ratio / scan cap | `0.1` / `500` |

Set `datasets=10` and `starts=10` for ten independent instances with ten paired initializations each. Every selected method receives the same tensor and initial factor tuple for a paired trial. Execution order is reproducibly randomized.

A collinearity vector such as `[0.2,0.95]` starts separate experiments with separate outputs. The `mean` mode remains available for the older generator; it is a different definition from `pairwise`. Sparse cases and rank-one cases do not impose column collinearity. See [the generator definition](../revision/COLLINEARITY_zh.md). Observation-noise parameters are independent of `xi`; `[3,3]` denotes two generator stages, not a total three-percent noise amplitude.

### Method counts and recipes

For each selected acceleration base, HA/HFA/HFB × N/E/R × BF/AF gives **18** variants, plus its unaccelerated control. Explicitly adding HC adds one representative per base, `ENGINE-HC-N-BF`; equivalent HC labels are deduplicated. N remains explicit in method names.

Set `settings.method_mode='grid'`, keep `modifications={'N','E','R'}` and `projections={'BF','AF'}`, and choose:

| Total | `base_methods` | `standalone_methods` | `steps` |
| --- | --- | --- | --- |
| **23**: paper-style comparison | `{'AHALS'}` | `{'HER','GN','L-BFGS-B'}` | `{'HC','HA','HFA','HFB'}` |
| **38**: external engines and their variants | `{'GN','L-BFGS-B'}` | `{}` | `{'HA','HFA','HFB'}` |
| **58**: current default | `{'AHALS','GN','L-BFGS-B'}` | `{'HER'}` | `{'HA','HFA','HFB'}` |
| **61**: default plus HC per base | `{'AHALS','GN','L-BFGS-B'}` | `{'HER'}` | `{'HC','HA','HFA','HFB'}` |

HER remains an independent comparator. To request a smaller explicit set:

```matlab
settings.method_mode = 'custom';
settings.custom_methods = { ...
    'AHALS', 'AHALS-HFB-N-BF', 'HER', ...
    'GN', 'GN-HFB-N-BF', ...
    'L-BFGS-B', 'L-BFGS-B-HFB-R-AF'};
```

Missing unaccelerated controls are added automatically. The launcher prints the actual deduplicated list. Bare legacy names such as `HFA-N-BF` identify AHALS variants; use engine-prefixed names in new unified configurations.

## Safeguards and the actual algorithms

```matlab
settings.halpern_safeguard = true;       % default
settings.check_interval = 5;
settings.window_reference = 'certified_pg';
```

The safeguard applies to Halpern variants. AHALS, GN and L-BFGS-B controls retain their base algorithms; HER retains its native restart mechanism and is itself an accelerated comparator.

| Family | Base update | Safeguard reference |
| --- | --- | --- |
| AHALS-H | Existing cyclic factor-block AHALS updates with blockwise Halpern steps | `exact_column_scan`: one exact nonnegative ridge column update per column, across all factors, starting at the preceding checkpoint. |
| GN-H / L-BFGS-B-H | One accepted native update of all factors jointly, followed by the whole-variable Halpern step | `certified_pg`: use a native reference if it meets a projected-gradient progress bound; otherwise construct a backtracked PG reference. |

For new guarded external runs, `certified_pg` is mandatory. `window_reference='native'` is retained only for historical analysis or an unused field in unchecked configurations; it cannot enable a new uncertified sliding-window run.

At a normal window end, keep candidate \(C\) if

\[
F_\xi(Z)-F_\xi(C)\ \ge\ \tfrac12\bigl[F_\xi(Z)-F_\xi(B)\bigr],
\]

where \(Z\) is the preceding checkpoint and \(B\) its reference; otherwise return \(B\). This is a periodic checkpoint safeguard, not a moving maximum of the last \(q\) objective values.

For the external engines, the certificate restarts \(\alpha=1\) each window and tests progress against \(\|[Z-\alpha\nabla F_\xi(Z)]_+-Z\|^2/(2\alpha)\). It first tries the already evaluated native reference. If necessary it evaluates a PG trial and backtracks by halving \(\alpha\). Selecting PG as a reference does not itself replace ordinary native candidate generation.

### Native-exit recovery

A recognized native non-KKT exit in a guarded external variant no longer leaves its window unfinished:

1. Complete a checkpoint using the valid saved reference, or certify a PG reference from the preceding checkpoint if none exists. This checkpoint occurs after at most \(q\) actual transitions from its source checkpoint.
2. Permanently continue with certified PG checkpoints of length one.
3. Stop only according to the common KKT rule, the remaining shared budgets, or an explicitly reported evaluation/certificate failure.

Normal native operation retains its state; recovery does not restart GN or L-BFGS-B. Recovery work is included in timing. `native_recovery` and `pg_recovery` events are distinguished from `native_step`; their transitions are not counted as native GN/L-BFGS-B steps. The original cause remains in `details.native_exit_reason`.

Time, iteration and L-BFGS-B internal-call limits do not trigger recovery. Failed finite-precision certificates, recovery evaluation failures and unexpected exceptions are not KKT success. User budgets do not force an additional checkpoint. Setting `halpern_safeguard=false` explicitly requests an unchecked ablation; it does not inherit the checkpoint theorem. Use a positive integer \(q\), not zero.

The [checkpoint theorem](manuscript/certified_checkpoint_theorem.tex) describes the certified external algorithm including its recovery branch. In the ideal untruncated process, with fixed positive \(\xi\), exact arithmetic and each native call finishing, checkpoint residuals vanish. Actual MATLAB experiments retain finite budgets. For \(q>1\), this is a checkpoint result; it does not claim convergence of every intermediate point, a unique limit, or local/global minimality. AHALS retains the separate exact-column reference argument.

### AHALS remains the ridge subproblem solver

The ridge coordinate formula in `BCD_blkUpdt` is unchanged. It implements the manuscript's \(\xi/2\) ridge term: the coordinate curvature is \(\smash{H_{rr}+\xi}\), and its increment numerator includes \(-\xi A_{:r}\). Its projection gives the exact nonnegative minimizer of that column. The finite factor solve uses the configurable norm-change ratio `settings.inner_tolerance`, default `0.1`, with the configured scan cap (default `500`).

Set `settings.inner_tolerance=0.01` to stop when the current sweep's Frobenius change is at most `0.01` times the first sweep's change in the same factor solve. The kernel compares squared changes against `inner_tolerance^2`, so this setting uses `1e-4`, not `0.01`, in that comparison. The optional sixth `BCD_blkUpdt` argument carries the ratio; five-argument calls remain valid and default to `0.1`. Real finite values in `[0,1]` are accepted: zero permits early termination only at exactly zero change, while one ends after the first sweep.

The actual ratio is passed to AHALS, HER and AHALS-H and recorded in run metadata. It does not change the GN CG tolerance, L-BFGS-B parameters, or common outer KKT threshold. A tighter ratio can increase inner work. Use a new result directory after source or ratio changes; the original default paper protocol remains `0.1`.

The checkpoint reference requests exactly one scan per factor. It does not claim that a finite AHALS solve exactly minimizes an entire factor NNLS problem. `r4a_check_block` includes the existing independent nonzero-ridge checks in `r4_check_regularized_ahals`.

## Stopping and quality metrics

Every method tests the regularized projected KKT residual at **every actual final outer point**, after acceptance or fallback:

\[
F_\xi(x)=\tfrac12\|\mathcal Y-\operatorname{CP}(x)\|_F^2+
\tfrac{\xi}{2}\|x\|^2,\qquad
\eta(x)=\frac{\|\min(x,\nabla F_\xi(x))\|}{\max(1,\|x\|)}.
\]

Increasing \(q\) does not reduce KKT monitoring to once per window. Cached products are reused where valid, but certificate trials and recovery can add objective/gradient work; a larger \(q\) is not a promised runtime improvement.

Endpoint quality uses the **unregularized** data fit. A lower data fit among KKT-qualified returns indicates a better observed fit; it does not certify a global minimum. The objective-gap target is based on the best observed fit across configured methods in a paired trial, not a known optimum. `gap_fraction` and `recovery_threshold` are analysis settings, not additional stopping criteria.

## Results, manual median selection and continuation

| Output | Meaning |
| --- | --- |
| `all_methods_kkt_profile.*` | Time-to-KKT performance profile across the full selected method set. |
| `all_methods_objective_gap_profile.*` | Time to the shared best-observed data-fit target across that set. |
| `AHALS_*`, `GN_*`, `L_BFGS_B_*` profile files | Comparisons within each acceleration family; HER is included with AHALS when selected. |
| `baseline_*profile.*` | Comparison among the selected AHALS, HER, GN and L-BFGS-B baselines. |
| `*_endpoint_distributions.pdf` | Individual in-budget endpoint fit/KKT values with median and interquartile range. |
| `quality_by_run.csv`, `quality_summary.csv` | Per-run values/statuses/work and aggregate success/quality statistics. |
| `paired_acceleration_summary.csv` | Each variant versus its base, including paired successes, failures and conditional speedups. |
| `objective_gap_reference.csv` | The best-observed fit and actual gap target for each paired trial. |

The profile horizontal axis is a **time ratio \(\tau\)**, not iteration count. A paired speedup above one favors acceleration among trials where both methods reach KKT; inspect success fractions and endpoint quality alongside it. Report recovery counts with acceleration claims, because a run that enters PG recovery includes that phase's contribution.

Recovery fields include `native_iterations`, `native_recovery_entries`, `recovery_checkpoints`, and `native_exit_reason`. Certificate fields distinguish PG references, PG trial evaluations, backtracking and completed certifications. Actual-point and checkpoint event types are retained in compact run records.

After inspecting the profiles, explicitly select methods for the separate median action:

```matlab
settings.action = 'median';
settings.existing_dir = 'E:\path\to\completed_batch';
settings.median_methods = {'AHALS','AHALS-HFB-N-BF','GN','GN-HFB-N-BF'};
settings.median_dataset = 1;
settings.median_axis = 'both';       % 'time', 'iteration', or 'both'
settings.median_output_dir = '';   % automatic selection-specific directory
```

It reads saved scalar actual-point traces without running solvers. For each selected method and dataset, the representative is a run at the median rank of **terminal in-budget unregularized fit**. With an even number of starts, choose the smaller start ID among the two central runs. Invalid endpoints rank as `Inf` and remain counted; if either central rank is invalid, the method has an explicitly reported missing curve. This selects a real run, not a pointwise median assembled from different trajectories.

Each PDF has three panels: unregularized half-squared data fit, relative reconstruction residual, and online regularized KKT. Curves end at their last recorded in-budget point; they are not extended after stopping. Outputs include `median_time.pdf` and/or `median_iteration.pdf`, `median_curves.mat`, `selected_runs.csv`, `all_starts_endpoints.csv`, and `endpoint_summary.csv`. Detailed factor-recovery trajectories require an additional selected-method diagnostic experiment; scalar screening records cannot reconstruct missing factor histories.

| `settings.action` | Behavior |
| --- | --- |
| `'new'` | Use edited settings, prepare selected dependencies, run paired solvers and analyze. |
| `'plan'` | Print the proposed configuration only. |
| `'resume'` | Use `existing_dir` and its saved configuration to continue missing runs. |
| `'analyze'` | Reanalyze saved results; no solver or MEX build. |
| `'median'` | Plot explicitly selected saved traces separately; no solver or MEX build. |

Source/configuration signatures prevent mixing implementations in one output directory. Changed solver code or settings require a new directory; do not edit a saved signature to bypass this check. Reanalysis keeps historical meanings. `source_class_dir` imports compatible saved tensor/initial-factor inputs into a new run, not old timings; it requires matching dimensions, rank, collinearity definition/value, noise and objective settings. Independent `Y.mat`/`initialset.mat` folders are not this interface.

Each tensor is stored once, and screening saves scalar histories plus initial/final factors and diagnostics. It does not save full factor trajectories. The original `rr2_stage1_tau`/`rr2_stage2_median` protocol remains a separate legacy workflow with its own manifests.
