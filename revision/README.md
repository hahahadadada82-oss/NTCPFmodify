# Reviewer 4 revision: KKT stopping, N/E/R and paired experiments

This revision implements the author's requested common first-order stopping rule, intermediate-product reuse, and revised N/E/R coefficient-reference mechanism. Archived benchmark values have not been regenerated and must not be relabelled.

## Run the two stages separately

The complete installation, paper-class runs, optional studies and interpretation are in [the Chinese workflow](round2/README_zh.md). From the repository root, open requirements.m first if you need to set lbfgsb_root or tensorlab_root, then run:

~~~matlab
run('requirements.m');
run('revision/round2/rr2_stage1_tau.m');
% Review the complete KKT tau plot.
% Edit selected_methods in rr2_stage2_median.m; then run it separately:
% run('revision/round2/rr2_stage2_median.m');
~~~

requirements.m collects project and external-package paths in one place, detects existing packages and the compiled MEX, and reuses an existing lbfgsb_wrapper. If paths are missing, follow its instructions and edit the two root settings; no manual addpath list is needed for the normal workflow. Manual path setup remains available in the Chinese workflow. Optional small numerical checks can be run with r4_preflight(true) before the formal batch.

The default output is revision/results/reviewer4_kkt_ner_23_10x10_explicitN_originalAHALS. Stage 2 reads the same root. This batch restores the original AHALS block kernel; results from the previously modified kernel remain in their original directories and must not be appended to or pooled with this batch. Do not edit an existing manifest or source_signature to force a resume. Stage 1 does not select methods or start Stage 2. Stage 2 has an empty default selection.

## Common objective and stopping rule

The common reported objective and KKT residual use

\[
F(U)=\tfrac12\|Y-\operatorname{CP}(U)\|_F^2
+\tfrac{\xi}{2}\sum_n\|U^{(n)}\|_F^2,\qquad U^{(n)}\ge0.
\]

The original five-input, one-output `BCD_blkUpdt` is preserved, including its update, stopping and safety logic. Its `xi` appears only in the update denominator. This restoration does not change the common objective or gradient definition above, and does not claim that the original block kernel exactly minimizes the regularized column subproblem. The external adapters optimize the displayed objective using their own algorithms.

Use x=pack(U) and the SAME residual

\[
\eta(x)=\frac{\|x-\max(0,x-\nabla F(x))\|_2}{\max(1,\|x\|_2)}
\le\texttt{stop\_tolerance}.
\]

The default tolerance is 1e-6 for every method and class. The implementation and metadata rule are utils/ntcpf_kkt_test.m and projected_kkt_relative_v1. This replaces the old paper_relative_changes_v1 experiment rule. Legacy gtol/ftol/xtol are not independent stopping conditions.

The initial point and every actual complete outer iterate are checked. A block-method outer iteration is one full factor sweep; an external-method outer iteration is an accepted point, not a line-search/trust-region trial. A protected Halpern iteration is checked after its actual candidate/reference choice. Between scheduled protection checkpoints, the current point is still checked. The point returned on KKT termination must be the point that was checked.

The periodic acceptance parameter q controls acceptance checks only. The convergence theorem's asymptotic checkpoint subsequence does not require checkpoint-only numerical stopping. A small KKT residual is first-order accuracy, not a local-minimum or global-optimality certificate.

Every main-study class now has a common ceiling of 1000 outer iterations. The existing additional time limit remains 60 seconds; this is inherited from the preceding protocol, not newly specified by the author in the 10-by-10 request. Budget stops and native numerical termination are separate from KKT convergence. A positive threshold triggers accuracy stopping; zero explicitly disables accuracy stopping for every configured method in a separately declared budget study.

## The N/E/R rule and 23 configuration IDs

r4_method_ids() returns 23 configurations: four baselines, one HC representative (HC-N-BF), and HA/HFA/HFB x N/E/R x BF/AF. Each of the three dynamic families contributes six configurations. Every Halpern configuration spells out N/E/R, including N in names such as HFA-N-BF. Omitted-N spellings remain legacy aliases for compatible input and historical records.

~~~matlab
% Examples:
'HFA-N-BF'     % N, BF
'HFA-E-BF'     % E, BF
'HFB-R-AF'     % R, AF
~~~

For each block, W_k is the current feasible AHALS output, X_(k-1) the previous actual factor, and W_(k-1) the corresponding previous AHALS output:

\[
h_{k-1}=X_{k-1}-W_{k-1},\quad s_k=W_k-X_{k-1},\quad
\gamma_k=\frac{\|h_{k-1}\|_F}{\|h_{k-1}\|_F+\|s_k\|_F}.
\]

A zero denominator gives zero. N/E/R use W_k, W_k+gamma*s_k and W_k-gamma*s_k as the reference for coefficient construction. The actual Halpern base remains W_k. The displacement is bounded by both ||h|| and ||s||; this is a bounded heuristic reference adjustment, not a proof of decrease.

BF uses the preceding operator output and the unprojected adjusted reference. AF uses the preceding actual iterate and the projected adjusted reference. When reference selection changes after a restart, history must correspond to the actually selected point.

HC's lambda=1/(k+2) is independent of all these references. Stage 1 runs only HC-N-BF as the single HC representative; it does not run the other five equivalent HC labels. Their legacy IDs remain accepted for loading or explicitly reproducing older runs, but they are excluded from the default list. New E/R results require new runs; old zero-gamma results cannot be relabelled.

Results and manifests store modification, gamma_rule=previous_correction_budget_v1 for Halpern, and method specifications. Baselines have gamma_rule=not_applicable.

## Main acceptance protocol

Stage 1 uses halpern_safeguard=false (check=0) for all 19 Halpern configurations: every finite projected acceleration becomes the next iterate. KKT monitoring and timed logging still run every outer iteration. This flag does not disable HER's restart or either external solver's native acceptance strategy.

A separate halpern_safeguard=true study applies periodic reference checks. It still tests KKT each outer iteration and logs actual intermediate iterates, not only checkpoints. The mechanism is recorded in acceptance_mode and must match across pooled studies. The numerical reference is one cyclic column-HALS sweep; its connection to the manuscript's theorem assumptions remains a mathematical issue separate from logging and stopping.

## Cached computations and truthful timing

Sequential blockwise acceleration leaves the final-block MTTKRP/Gram cache valid for any final value of the last factor. That cache supplies the scalar objective and the last-block gradient. Earlier block gradients must be evaluated at the FINAL factor tuple for a full KKT residual; stale intermediate gradients cannot be concatenated.

The implementation reuses valid final-point contractions at the next first block and shares same-point objective/gradient values across acceptance, stopping and logging. Cache reuse is conditional on exact factor-argument validity. Near cancellation the code uses a direct residual calculation and records its cost.

The L-BFGS-B and Tensorlab adapters build the common residual from gradients already needed by the optimizer. Positive native objective/step thresholds are zeroed; exact stagnation, native safeguards and failures remain possible and retain their own status.

Runtime includes initialization, online KKT, callbacks, logging and actual final processing. Independent final direct-residual validation is reported separately as validation_time; its measurements do not replace earlier trace entries or create a fictitious within-budget KKT hit. Source timestamps, work counters and actual termination reasons must be retained.

## Data protocol

r4_config is the computational template. rr2_config('legacy-paper',...) restores xi=1e-30 and unnormalized original data scale; non-smoke inner settings are (inner_tolerance,inner_iters)=(0.1,500). Here 0.1 records the original kernel's fixed ratio of squared update amounts: its accumulated `eps` is compared with `0.1*eps0`. It is not a relative Frobenius-norm threshold of 0.1. The outer compatibility field must remain 0.1; other values raise an error rather than change the kernel. `inner_iters=500` remains its iteration cap. Observation noise is controlled by noise_levels, independently of xi.

The formal batch is ten classes x ten tensor instances x ten starts per instance x twenty-three configurations = 23,000 solver runs. Each class contains 100 paired problems and 2,300 solver runs. For a given (class, instance, start), every method receives the same tensor and the exact same initial factor tuple. The ten starts differ within each instance; randomized method execution order does not alter these pairings. Every class uses max_iters=1000, inner_tolerance=0.1, inner_iters=500, and stop_tolerance=kkt_target=1e-6. Source signatures and configuration signatures prevent resume into a different implementation.

r4_config('accuracy') uses xi=0 explicitly; rr2_config('legacy-paper','noiseless',...) deliberately restores the common xi. These are different studies and must not be confused.

## Outputs: KKT primary profile and objective-gap secondary profile

r4_analyze writes:

- quality_by_run.csv and quality_summary.csv: final direct quality, KKT, stop status, budgets, modification/gamma and operation counts.
- kkt_profile.mat/.pdf and time_to_kkt_target.csv: first actual ONLINE accepted-point KKT hit within the common budget.
- objective_gap_profile.mat/.pdf and time_to_objective_gap_target.csv: the separately labelled best-observed objective-gap comparison.
- performance_profile.mat/.pdf and time_to_common_target.csv: the chosen primary target, KKT by default.
- analysis_coverage.mat and incomplete_pairs.csv: completion versus missing jobs.

The KKT target is cfg.kkt_target, default 1e-6. A missing hit is Inf. Initial stationarity is credited at its actual evaluation time, not zero. All-failed complete problems remain in the profile denominator. An independent final diagnostic does not establish an earlier hit.

The secondary objective target is b+gap_fraction*max(F0-b,1e-14), where b is the best within-budget observation over the full comparison. It is not a known global minimum. A problem without observable progress remains explicitly flagged.

rr2_pool_profiles requires matching stopping/gamma/acceptance/objective protocols and the same KKT tolerance. Its N/E/R panel PDFs only split the display: all ratios and denominators remain those of the full 23-configuration comparison. No artificial terminal rho=1 is added.

## Selected-method median study

rr2_run_median reruns fixed dataset 1 and all ten saved parent initializations for only the author's chosen subset. With all six default dense classes and m selected methods, this gives 60m solver runs. By default it inherits the parent's positive KKT tolerance and all acceptance/budget settings. Snapshots add timed storage overhead, so its runtime does not replace the main tau experiment.

Only an explicit fourth argument struct('fixed_budget',true) disables accuracy stopping for all selected methods together; that alternative is labelled and must use a separate output directory.

rr2_plot_accuracy and rr2_plot_history use actual snapshots and do not extend histories beyond termination. They report available sample counts so a changing population of unfinished runs is visible. Pointwise medians are statistical curves, not a selected final factorization.

## External dependencies and small checks

The synthetic runners use dense MATLAB arrays and do not require the old Tensor Toolbox. The external engines are:

1. Official L-BFGS-B-C pinned to 164463486a20a5185dd087c2636b6b278a297e4b, with compiled lbfgsb_wrapper.
2. Tensorlab providing nlsb_gndl, cpdgen, mtkrprod and mpcg from the same installation.

See [baselines/README.md](baselines/README.md) for install commands and interfaces. An already successful MEX build need not be repeated for these MATLAB changes. A requested but missing solver is an error, never silently removed.

r4_check_modifications tests gamma and reference/base semantics. r4_check_stopping checks shared KKT and actual solver integration. r4_check_profiles verifies that rejected trials, over-budget points and untimed final diagnostics do not produce target hits, and that all-failed problems remain in the denominator. r4_preflight(true) runs the supported checks as one preflight; false covers only the internal configurations. These checks are not performance measurements.

## Supplemental studies and manuscript material

The [Chinese workflow](round2/README_zh.md) gives separate calls for stricter outer KKT accuracy, noiseless accuracy, periodic protection and prepared real data. The earlier `inner_tolerance=1e-4` experiment is disabled because the original AHALS kernel and its fixed stopping parameter must remain unchanged. The detailed figure/data notes are in round2/matlab_workflow_zh.txt. Neither stage launcher automatically starts these studies.

The older files in manuscript/ are discussion drafts. Their old E/R-removal and change-based stopping passages are superseded by this revision and must be updated before use. This code change does not automatically replace the author's selected convergence proof.

No MATLAB/MEX/Tensorlab benchmark execution or new algorithm ranking is claimed by source preparation alone. Run the preflight checks on the experiment machine, then freeze code, dependencies, data and settings before the formal batch.
