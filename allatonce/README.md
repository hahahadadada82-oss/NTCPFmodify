# Whole-variable Halpern acceleration: Class 1 extension (200 cubed, pairwise cosine 0.95)

New experiments use **prescribed cosine for every distinct factor-column pair**.
The root `run_experiment.m` exposes `settings.collinearity_mode='pairwise'`.
See [the generation formula and migration instructions](../revision/COLLINEARITY_zh.md).
Archived configurations with no mode field retain their original **mean**-cosine meaning.

This isolated experiment treats **one accepted update of all CP factors jointly** as the base map `T`. It compares the continuous GN engine and the continuous L-BFGS-B engine with the corresponding full-variable Halpern variants. It does not replace the original AHALS block update.

There are **38 configurations**: for each engine, one unaccelerated control plus 18 distinct Halpern variants. HA, HFA and HFB each have N/E/R and BF/AF. **HC is excluded from this experiment.** The N letter is explicit in all display names.

The implementation uses a fixed initial anchor and the existing coefficient function on the stacked full variable. The default acceptance policy is `check=0`: every finite Halpern candidate is adopted. Optional periodic window checks are described below. **KKT termination is checked at every actual accepted full-variable point in both modes.** This is an exploratory algorithm extension; the blockwise checkpoint convergence theorem does not automatically cover these stateful whole-variable algorithms.

## Enable sliding-window acceptance in the unified launcher

After restoring the environment with `requirements`, edit the configuration
section of the root `run_experiment.m`:

```matlab
settings.action = 'new';
settings.halpern_safeguard = true;
settings.check_interval = 5;       % q: check at iterations 5, 10, 15, ...
```

Then run `run_experiment`. These options apply to the selected Halpern
variants; the unaccelerated GN/L-BFGS-B controls remain unchanged. Setting
`check_interval=1` checks each outer candidate. Setting
`halpern_safeguard=false` restores unchecked acceptance; do not use `q=0`.
The launcher adds `window_q5` (or `unchecked`) to the output directory name.
Use a new output directory when changing this policy or updating source.
`action='resume'` keeps the saved policy, rather than replacing it with the
new editable settings.

For direct configuration calls, use the same fields on `cfg`:

```matlab
cfg = r4a_class1_config('pilot');
cfg.halpern_safeguard = true;
cfg.check_interval = 5;
cfg.output_dir = '';              % let the runner create a new directory
outdir = r4a_run_class1(cfg);
```

Before the first checked experiment, the small native validation is:

```matlab
window_checks = r4a_check_window(true); % both GN and L-BFGS-B
assert(window_checks.passed);
```

`r4a_check_window()` runs only the decision/options checks, with no external
solver. Passing `{'GN'}` or `{'L-BFGS-B'}` selects one native engine. This
MATLAB-only update does not change the native C/GN hooks, so an existing
valid MEX build can be reused.
Alternatively, set `settings.run_checks=true` in the unified launcher; when
the safeguard is enabled, it also runs the native window checks for the
selected engines before starting the experiment.

### Precise window rule

This uses the paper implementation's **periodic checkpoint** rule, not a
maximum-over-the-last-q objective test. Let `Z` be the previous accepted
checkpoint, `B` the first feasible native base update from `Z`, and `C` the
Halpern candidate at the end of the q-step window. With the regularized
objective `F_xi`, require `F_xi(B) <= F_xi(Z)` and keep `C` exactly when

```text
F_xi(C) <= F_xi(Z) + 0.5 * (F_xi(B) - F_xi(Z)).
```

Otherwise use `B`. The selected point becomes the next checkpoint. `B` is
cached when the window starts, reusing the first native proposal already
computed; there is no additional q-step reference solve. Feasible native
reference objective values are reused. L-BFGS-B also caches its reference
gradient; GN restores the reference residual before computing its gradient
on rollback, avoiding a second full residual stored for the whole window.

KKT is evaluated **after selecting the actual point, every outer iteration**.
Stopping by KKT, time or the iteration limit inside a partial window does
not add a forced check or return an old checkpoint. The common KKT test
still requires gradients every iteration; this policy does not claim to
evaluate objectives or gradients only once per q steps. Quality plots
continue to use the unregularized data-fit objective.

The fixed initial Halpern anchor is unchanged. On rejection, the Halpern
previous-base history is reset to `B`; native L-BFGS-B memory and the GN
trust-region state are **not rewound**. This stateful choice must be treated
as an experimental extension rather than a direct application of the
blockwise convergence theorem. A numerically increasing reference is
reported as `reference_roundoff_limit` or `reference_increase`; a nonfinite
reference is reported as `reference_nonfinite`. These are not KKT success.

`quality_by_run.csv` records `halpern_safeguard`, `acceptance_mode`,
`check_interval`, `window_checks`, `window_rejections` and
`window_reference_reuses`. The saved `result.details.window_history` lists
the checkpoint/reference/candidate/actual objective values and threshold
for each completed check. It stores scalars, not factor or tensor histories.

For the original AHALS/blockwise tau experiment, its existing parameters are
`mainopts.halpern_safeguard=true` and `mainopts.check_interval=5` in
`revision/round2/rr2_stage1_tau.m`; its reference remains one original BCD
sweep. This whole-variable update does not change that inner solver.

## 1. Set paths and prepare the separate continuous engines

Use your existing L-BFGS-B-C and Tensorlab installations. The new hooks are built separately; the original external binaries and original Tensorlab source files are not overwritten.

```matlab
repo = 'E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130';
cd(repo);
addpath(fullfile(repo,'revision'));
addpath(fullfile(repo,'allatonce'));
r4a_setup();

% Set these to the same installed toolboxes you already used.
% lbfgsb_root = '...\L-BFGS-B-C-master';
% tensorlab_root = '...\tensorlab';
addpath(fullfile(lbfgsb_root,'Matlab'));
addpath(genpath(tensorlab_root));
r4a_prepare(lbfgsb_root,tensorlab_root);

checks = r4a_check();
assert(checks.passed);
```

`r4a_prepare()` without arguments can infer toolbox roots when the original `lbfgsb_wrapper` and `nlsb_gndl` are already on the MATLAB path. The L-BFGS-B build uses the compiler that successfully built your existing MEX. Unknown external source layouts fail explicitly instead of silently applying an uncertain patch.

Run the MATLAB checks before allocating the experimental budget. Static parsing in the development environment is not a substitute for these tests with your MATLAB/toolbox versions.

## 2. Run a pilot on the larger, more collinear Class 1 extension

```matlab
cfg = r4a_class1_config('pilot');
cfg.output_dir = fullfile(repo,'allatonce','results','class1_200_pairwise_c095_pilot_v1');
outdir = r4a_run_class1(cfg);
```

The default pilot is **1 instance × 3 shared initializations × 38 methods = 114 runs**, on a `200×200×200` noiseless tensor of rank 5 with **every distinct column-pair cosine equal to 0.95**, to floating-point accuracy, separately in all three true factors. This differs from the previous mean-cosine generator and the original paper Class 1 (`50×50×50`, mean cosine 0.8). Each method receives the same tensor and same initialization; execution order is reproducibly randomized. Generation metadata records the definition, realized mean/minimum/maximum, maximum individual-pair target error and column-normalized factor condition numbers.

The nonnegative construction is `U=Q*H`, with `Q>=0`, `Q'*Q=I`, and
`H=sqrt(1-c)*I + c/(sqrt(1+(rank-1)*c)+sqrt(1-c))*ones(rank)`.
It matches the prescribed Gram/cosine condition in Acar, Dunlavy and Kolda
(2011), Section 6.1, Equation (20); it is a structured nonnegative realization,
not a claim to reproduce that paper's entire random-factor distribution.

To check data generation alone, without any native solver or MEX build:

```matlab
generation_checks = r4_check_generation();
assert(generation_checks.passed);
```

The maximum is 1,000 accepted outer iterations and 60 seconds per run. The common stopping condition is the regularized projected KKT residual at most `1e-6`. The nominal sum of the pilot time caps is **1.9 hours**; successful runs may stop much earlier. This is a pilot, not evidence of stable improvement across the whole benchmark population.

To screen a few explicitly selected variants first:

```matlab
cfg.methods = {'GN','GN-HFA-N-BF','GN-HFB-N-BF', ...
               'L-BFGS-B','L-BFGS-B-HFA-N-BF','L-BFGS-B-HFB-N-BF'};
cfg.output_dir = fullfile(repo,'allatonce','results','class1_200_pairwise_c095_sixmethod_pilot_v1');
outdir = r4a_run_class1(cfg);
```

Each included engine must have its unaccelerated control. No variant is selected automatically.

## 3. Optional reuse of matching custom inputs

Leave `source_class_dir` empty when switching from the previous mean-cosine model to pairwise cosine. Equal numeric targets do not make these the same data model. Input reuse requires **the same dimensions, rank, collinearity mode and value, noise and objective configuration**. If a completed matching pairwise batch exists, set the following field **before starting a new output directory**:

```matlab
% Replace this placeholder with a MATCHING saved custom experiment.
cfg.source_class_dir = 'E:\path\to\matching_200_pairwise_c095_class_01';
cfg.output_dir = fullfile(repo,'allatonce','results','class1_200_pairwise_c095_imported_pilot_v1');
outdir = r4a_run_class1(cfg);
```

The runner reads the actual saved `Y`, `Utrue` and `U0`, checks the source manifest against the requested case/objective, and records source hashes. It reruns both controls and accelerated variants under the new timing/engine interface. It does not mix old timing results into the new comparison and never writes to the original source directory. Without this field, it regenerates the same deterministic input protocol using the existing generator.

## 4. Full custom Class 1 comparison

```matlab
cfg = r4a_class1_config('paper'); % 10 instances x 10 starts x 38 methods
cfg.source_class_dir = '';      % new 200^3 inputs, every pairwise cosine=0.95
cfg.output_dir = fullfile(repo,'allatonce','results','class1_200_pairwise_c095_10x10_v1');
cfg.max_time = 60;             % same cap for every included method
cfg.max_iters = 1000;
cfg.stop_tolerance = 1e-6;
cfg.kkt_target = cfg.stop_tolerance;
outdir = r4a_run_class1(cfg);
```

This is **3,800 runs**, with a nominal sum of **63.33 hours** of 60-second time caps. Choose the pilot first if the purpose is to discover whether the new mechanism is promising. A 600-second shared cap would make the nominal full sum 633.33 hours. `cfg.max_time` remains configurable and applies to every method equally.

The regularized solving objective remains

`F_xi = 0.5 * ||Y - CP(U)||_F^2 + 0.5 * xi * sum_n ||U{n}||_F^2`,

with `xi=1e-30` and no tensor normalization. Quality comparisons use the unregularized half-squared residual, while KKT uses `F_xi`. AHALS inner iteration parameters do not enter these all-at-once algorithms.

## 5. Read the results

The runner analyzes saved compact results automatically. Reanalyze without rerunning solvers:

```matlab
report = r4a_analyze(outdir);
disp(report.paired);
```

| File | Meaning |
| --- | --- |
| `GN_kkt_profile.pdf`, `L_BFGS_B_kkt_profile.pdf` | Time to the same regularized KKT target, separately within each engine family. |
| `GN_objective_gap_profile.pdf`, `L_BFGS_B_objective_gap_profile.pdf` | Time to a shared best-observed unregularized objective-gap target. |
| `GN_endpoint_distributions.pdf`, `L_BFGS_B_endpoint_distributions.pdf` | Individual final in-budget fit/KKT values, with median and interquartile range. |
| `paired_acceleration_summary.csv` | Base versus each Halpern variant: joint success, success only on one side, and paired time speedup. |
| `quality_by_run.csv` | Individual statuses, budget overruns, absolute fit, KKT, work counters and factor error. |
| `quality_summary.csv` | Success fractions and quality quartiles. |
| `time_to_kkt_target.csv` | Every paired start's timing; `Inf` means no accepted in-budget KKT hit. |
| `objective_gap_reference.csv` | The actual best-observed reference and target per paired start. |

`speedup_median > 1` means a faster accelerated method **among starts where both methods reached KKT**. Inspect `accelerated_only_success` and `base_only_success` as well; a favorable conditional median does not compensate for many accelerated failures. Endpoint fit must also be considered: reaching a stationary point faster does not guarantee a lower objective or a global optimum.

The objective-gap reference is the best fit observed across all configured methods for that paired start, not a certified optimum. The tau plots show ratios through 100; actual success fractions are separately recorded, including successful ratios beyond that range. Last-in-budget quality and offline terminal quality have distinct CSV columns, so a step that finishes after the time cap cannot be counted as an earlier success.

This stage does not run a median trajectory experiment and does not pick the best three variants. Select configurations after inspecting these results; a separate median study can then target your choices.

## Resume and storage

Rerun with the same `cfg` and `output_dir` to skip completed files and continue missing runs. Change the output directory when changing configuration or computational source. The editable demo script is excluded from the new source fingerprint because its actual configuration is saved separately.

This generator update changes shared computational sources, so old unfinished
batches require their matching old source version to resume. Analyze archived
results with `action='analyze'`; their missing mode field is displayed as mean.
New pairwise experiments need new instances and a new output directory. The
original `r4_config`/`rr2_config` legacy defaults still select mean; to opt a
legacy experiment into pairwise generation, explicitly set each case's
`collinearity_mode='pairwise'` before calling `run_reviewer4` in a new directory.

Only compact scalar histories, initial/final factors, metrics and engine diagnostics are saved per run. Each tensor is stored once in `instances`; each common initial point is also stored in `initials`. No full factor trajectory is saved by this screening runner. The original 23-method experiment fingerprint does not include this top-level `allatonce` directory, so adding the extension alone does not invalidate its existing manifests.
