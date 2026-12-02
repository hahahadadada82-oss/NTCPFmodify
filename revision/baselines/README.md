# All-at-once nonnegative CP baselines

For the current experiment, start from the repository-root [requirements.m](../../requirements.m). Open it first to set lbfgsb_root and tensorlab_root if automatic discovery cannot find the installations, then run:

```matlab
run('requirements.m');
run('revision/round2/rr2_stage1_tau.m');
```

The setup script configures project and external-package paths and reuses a compiled `lbfgsb_wrapper` only when its initialized-workspace build record matches the current sources and binary. A missing or stale build is compiled automatically. Missing package locations are reported with path instructions. The manual install and addpath commands below remain useful for first installation or troubleshooting. The two-stage experiment is documented in [the Chinese workflow](../round2/README_zh.md); Stage 2 starts only after the author selects methods.

All solvers, including the two external adapters, use the global ridge objective for optimization, acceptance/reference decisions and KKT stopping:

\[
F(U)=\tfrac12\|Y-\sum_{r=1}^{R}u_r^{(1)}\circ\cdots\circ u_r^{(N)}\|_F^2
 +\tfrac{\xi}{2}\sum_n\|U^{(n)}\|_F^2,\qquad U^{(n)}\ge0.
\]

They receive the same saved `U0`, rank, data and `xi`. The code does not normalize or rebalance factors during either solver. Such changes would change the regularization penalty. Noiseless data and stricter accuracy settings retain the selected ridge coefficient; they do not implicitly switch to `xi=0`.

The block methods use `BCD_blkUpdt`, which preserves five-input calls (default norm ratio `0.1`) and one output and accepts an optional sixth input for the norm-update ratio. The coordinate numerator includes `-xi*V`, producing the nonnegative ridge column minimizer with the other columns fixed. Forced revival of zero columns is removed, and a zero-curvature flat column with `xi=0` is retained. A finite inner loop still approximates the whole factor-block subproblem. The kernel version is `ridge_ahals_norm_update_v1`, with stopping rule `ahals_norm_update_ratio_v1` and the actual `inner_tolerance` recorded separately. Formula consistency and the inner stopping test do not by themselves establish the assumptions of an outer convergence theorem.

Unregularized `f_data = 0.5*||Y-CP(U)||_F^2` is used to evaluate endpoint fit quality, relative residuals and the objective-gap quality profile. `F_xi` is retained as the optimization-objective record. This quality convention does not change the gradient used by KKT stopping.

These are genuine external optimization engines with project adapters. They are not replacements named after the external algorithms. External dependencies are not bundled. The benchmark raises an error if a requested engine is missing; it never silently drops it from a comparison.

## 1. L-BFGS-B-C: official bound-constrained quasi-Newton engine

Upstream: [Stephen Becker's L-BFGS-B-C](https://github.com/stephenbeckr/L-BFGS-B-C), a C translation and MATLAB interface for the original L-BFGS-B algorithm. The adapter was checked against commit `164463486a20a5185dd087c2636b6b278a297e4b`. The upstream BSD license and attribution must stay with the downloaded dependency.

Obtain this source checkout in a separate dependency directory:

```sh
git clone https://github.com/stephenbeckr/L-BFGS-B-C.git
git -C L-BFGS-B-C checkout 164463486a20a5185dd087c2636b6b278a297e4b
```

In MATLAB, from the project root:

```matlab
addpath('revision');
r4_setup();
mex -setup C
r4_build_lbfgsb('/absolute/path/to/L-BFGS-B-C');
```

For a later MATLAB session, add the compiled directory again:

```matlab
addpath('/absolute/path/to/L-BFGS-B-C/Matlab');
r4_dependencies({'L-BFGS-B'},true);
```

`r4_build_lbfgsb` uses the same numerical source files and compiler flags as upstream `Matlab/compile_mex.m`, while omitting its large demonstration problems. It compiles a temporary copy of the upstream wrapper in which only the `wa` allocation changes from `mxMalloc` to `mxCalloc`, matching the continuous hook's zero-initialized storage. The downloaded wrapper and numerical source files remain untouched. This removes allocator-history dependence reproduced by the identity self-test; it retains upstream memory-refresh behavior and does not claim to repair all compact-matrix bookkeeping. Build provenance is saved in the external package's `Matlab/r4_lbfgsb_build.mat`. A MATLAB-compatible C compiler is required. See [the identity-check diagnosis](../../allatonce/IDENTITY_CHECK_FIX.md). Compilation and execution must be verified on the machine used for the reported experiments.

The documented high-level upstream call is `[x,f,info]=lbfgsb(fcn,l,u,opts)`. For accepted-iterate tracing, this project calls the native wrapper with the initialized-workspace allocation described above; its MATLAB signature is unchanged:

```matlab
[f,x,task,iterations,internal_calls] = lbfgsb_wrapper( ...
    m,x0,lower,upper,bound_type,callback,factr,pgtol, ...
    iprint,maxIts,maxTotalIts);
```

The callback receives `(x,completed_iterations)`. The upstream `.m` `errFcn` is called at every function/gradient evaluation, including trial points; treating it as an accepted-iteration callback would make time-to-target curves incorrect. This adapter groups evaluations by the completed-iteration counter and commits the final evaluation of a group only when the counter advances. It also processes an accepted final return. Timestamps are the times at which acceptance can be confirmed, so they conservatively include some solver overhead. A return interrupted during a line search preserves the last confirmed accepted point.

The baseline name is **nonnegative all-at-once L-BFGS-B**, rather than unmodified Tensor Toolbox CP-OPT. This distinction is necessary because our common objective includes `xi`, and CP-OPT options/objective normalization differ between Tensor Toolbox versions. The repository's old Tensor Toolbox 3.1 is not a source of the required compiled L-BFGS-B engine.

## 2. Tensorlab: bound-constrained inexact Gauss-Newton

Install Tensorlab from its [official site](https://www.tensorlab.net/) according to its [license](https://www.tensorlab.net/license.txt). The Tensorlab source is not redistributed here. The adapter directly uses the Tensorlab 3.0 `nlsb_gndl`, `cpdgen`, `mtkrprod`, and `mpcg` APIs; other versions must expose these same interfaces.

```matlab
addpath(genpath('/absolute/path/to/tensorlab'));
r4_dependencies({'GN'},true);
```

The official [complex optimization documentation](https://www.tensorlab.net/doc/complexoptimization.html) describes the bound-constrained solvers. The adapter calls the six-argument solver interface directly:

```matlab
[U,out] = nlsb_gndl(F,dF,lower,upper,U0,options);
```

The lower bound is zero and the upper bound is positive infinity for every real factor entry; both bounds have zero imaginary parts. The adapter supplies objective and derivative callbacks to the actual bound-constrained Tensorlab optimizer. It does not invoke `cpd_nls` or `cpd_core` and does not pass a custom `Algorithm` through their dispatch code.

The objective uses Tensorlab's `cpdgen` and caches the explicit residual; `dF.JHF(U)` uses `mtkrprod` on that residual. The project helper `r4_gn_product` supplies the analytic CP product `dF.JHJx(U,v)` from factor Gram matrices without assembling the full Jacobian or Hessian. Supplying `JHF` and `JHJx` selects the matrix-free solver interface. The adapter adds the regularizer consistently:

```text
F_xi(U)       = F_0(U) + xi/2 * ||pack(U)||^2
gradient_xi   = JHF_0(U) + xi * pack(U)
GN_product_xi = JHJx_0(U,v) + xi * v
```

This is equivalent to appending `sqrt(xi)*pack(U)` to the residual. Tensorlab's bound-constrained dogleg/trust-region method computes an inexact step using conjugate gradients. The defaults are 15 inner CG iterations and relative CG tolerance `1e-6`, both configurable through `cg_max_iters` and `cg_tol`.

The block-Jacobi preconditioner supplied through `dF.M` solves blocks `Hadamard_{m!=n}(U_m'*U_m)+xi*I` using Cholesky factors. When a block is numerically singular, a small positive shift is applied **only to the preconditioner**, and its largest value is saved in `details.preconditioner_shift_max`. This shift does not change the objective, gradient or GN matrix product.

In the inspected `nlsb_gndl` source, `JHF` is evaluated at the current accepted iterate; trial objective evaluations are not logged as accepted points. A final accepted iterate is appended if the native solver stops before the next gradient call. The adapter temporarily places the selected Tensorlab installation first on the MATLAB path so that names such as `kr` resolve to Tensorlab's own helpers, then restores the incoming path, including on errors. `nlsb_gndl`, `cpdgen`, `mtkrprod`, and `mpcg` must resolve to the same installation.

### Existing `cpd_core:unknownAlgorithm` error

The earlier adapter supplied a custom function handle to `cpd_nls`. Some Tensorlab releases format their unknown-algorithm warning with that handle directly, which raises `warning`'s unsupported-`function_handle` error before optimization starts. Disabling the warning does not fix its invalid argument. Update the project files from the revision branch, including `r4_run_tensorlab_gn.m`, `r4_gn_product.m`, `r4_check_gn_product.m`, and the dependency/check helpers, then run `r4_check_external({'GN'})`. The direct interface above avoids that dispatch path. There is no need to edit Tensorlab's source or rebuild the L-BFGS-B MEX for this fix.

## 3. Running the baseline checks

With the project and dependencies on the MATLAB path:

```matlab
r4_preflight(true);  % all core/cache/gamma/KKT/profile and both external checks
% For an isolated external-interface issue:
% r4_check_external({'GN'});
% r4_check_external({'L-BFGS-B'});
```

The GN external check also runs `r4_check_gn_product` before invoking Tensorlab. This checks the matrix-free product against an independently formed Jacobian on small problems, including zero columns and the regularization term. It is a derivative check, not a benchmark result.

Run `r4_preflight(true)` before starting the fresh Stage 1 batch. It checks the common formula's edge cases and exercises both a positive shared tolerance and budget-only mode with all 23 default solver configurations. It requires both installed external engines; this tiny correctness check is not a timing comparison.

An individual run uses the same interface for either engine:

```matlab
problem = r4_problem(Y,rank,xi);
opts = struct('max_iters',1000,'max_time',60, ...
              'stop_tolerance',1e-6,'trace',true);
a = r4_run_lbfgsb(problem,U0,opts);
b = r4_run_tensorlab_gn(problem,U0,opts);
```

`result` contains factors, accepted/current-iterate traces, final metrics, status, runtime, validation time, work counts and native solver details. `trace.F` is the regularized objective; `trace.fit` is the unregularized **half squared** residual. Both traces include the common initial point. Setting `trace=false` retains only initial and final entries; those runs are unsuitable for detailed time-to-target profiles.

For a separately timed median diagnostic, set `store_trace_factors=true`
(default false). `trace.x` then stores one `r4_pack` vector per accepted trace
record. `trace.iter` stores the official completed-iteration counter for
L-BFGS-B or the observed accepted-point-change count for GN; trial evaluations
are excluded. `trace.is_accepted` explicitly marks every exposed record.
The initial and repeated final snapshots are included. Snapshot allocation
and copying are part of this diagnostic run's runtime; independent final
validation remains in `validation_time`. This switch performs no truth
matching or extra KKT computations. It leaves the native solver updates and
the full timing batch's default storage unchanged.

The formal runner uses 23 default configuration IDs resolved by
`r4_method_spec`/`r4_method_specs`; these two external engines retain their
`L-BFGS-B` and `GN` IDs. Every result includes resolved method metadata. See
`../README.md` for the 19 Halpern configurations: one HC representative (HC-N-BF) and HA/HFA/HFB x N/E/R x BF/AF. Equivalent HC labels are not repeated in the default batch.
The main Halpern-only `halpern_safeguard=false` flag does not disable either
external optimizer's native acceptance strategy. Their result/details
metadata use `lbfgsb_native` and `gn_native_trust_region`, respectively.

## 4. Accuracy and timing conventions

All adapters report the common unit-step projected-gradient mapping

\[
G(U)=x-\max(0,x-\nabla F(x)),\qquad
\mathrm{kkt\_rel}=\|G(U)\|_2/\max(1,\|x\|_2),\quad x=\mathrm{pack}(U).
\]

All 23 default configurations use the same normalized KKT residual above through utils/ntcpf_kkt_test.m, at every actual accepted outer point and at initialization. The main batch uses ten instances per class and ten starts per instance; all methods receive the same tensor and exact initial factors for each (class, instance, start). Every class has max_iters=1000 and stop_tolerance=kkt_target=1e-6. Default block-method inner settings are inner_tolerance=0.1 and inner_iters=500. The 0.1 is the Frobenius-norm ratio to the first inner-sweep change; equality stops, and a zero first-sweep change exits immediately. The squared threshold is `inner_tolerance^2`: `0.1` gives `0.01`, and configured `0.01` gives `1e-4`. The ratio can be any real finite value in `[0,1]` and is recorded in results; use a separate output directory when changing it. The 500 cap remains the default fixed cap, rather than copying the paper's cost-based cap. See [the criterion and paper citation](../README.md#inner-ahals-stopping-rule). This inner ratio applies to AHALS, HER and AHALS-H; the GN conjugate-gradient settings above are separate parameters. The existing additional shared 60-second time budget is inherited from the preceding protocol, not newly specified in the ten-by-ten request. Periodic Halpern acceptance checks do not reduce KKT monitoring frequency.

The current ridge/norm-update batches use `revision/results/reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01/`, and Stage 2 reads that same root. Keep results generated with earlier kernel versions in their original directories; do not combine them with this version or change old manifests to force resume.

The adapters reuse the optimizer's gradient at the current accepted point; they do not calculate an extra full gradient just to construct KKT. Positive native objective/step tolerances are zeroed. Legacy gtol/ftol/xtol are compatibility fields, not distinct accuracy rules. Native numerical returns are retained separately unless the actual returned point meets the common KKT condition.

The default selected-method median study inherits the parent KKT tolerance. Only the explicit fixed_budget=true diagnostic option sets stop_tolerance=0 for all selected methods together. Histories end at actual termination and are not extended.

Online trace timestamps include initialization and monitoring time. Final independent metrics are stored separately and must not overwrite an earlier timed trace or turn an over-budget/untimed validation into a within-budget target hit.

`runtime` includes the initial common evaluation, optimization, callbacks, logging and accepted final-point processing. One final independent direct-residual/gradient diagnostic is measured separately as `validation_time`. Wall-clock limits are checked at callbacks; a single expensive contraction or native operation can overrun a time limit. Analysis must retain only trace entries within the selected budget and report any overrun.

Final reconstruction error is computed by explicitly forming `CP(U)-Y`. It is not obtained by subtracting three large Gram-identity terms near machine precision. `r4_objective` also switches to direct residual calculations in the cancellation-sensitive range. Even with noiseless observations, minimizing the ridge objective can yield a nonzero data residual. Report the unregularized `f_data` quality together with the `F_xi` KKT residual; stricter accuracy settings do not remove the ridge term or imply that the fit must be exactly zero.

Callback objective/gradient counts and GN matrix-vector/preconditioner calls are recorded. The direct GN adapter also counts each explicit `cpdgen` reconstruction and `mtkrprod` contraction, including any common initial/final evaluations in the timed run. These are call counts, not estimates of scalar operations or Tensorlab's lower-level kernel work; they are not inferred from iteration numbers. The separately timed final validation is excluded.

## 5. Source references and verification status

- L-BFGS-B-C: [official repository](https://github.com/stephenbeckr/L-BFGS-B-C), especially `Matlab/lbfgsb.m`, `Matlab/lbfgsb_wrapper.c`, `Matlab/compile_mex.m` and `src/lbfgsb.h` at the pinned commit.
- Tensorlab: [official documentation](https://www.tensorlab.net/doc/), especially the CP decomposition and complex optimization sections; function help and source for `nlsb_gndl`, `cpdgen`, `mtkrprod`, and `mpcg` in the user's licensed installation.
- Byrd, Lu, Nocedal and Zhu, *A Limited Memory Algorithm for Bound Constrained Optimization*, SIAM Journal on Scientific Computing, 1995; Zhu, Byrd, Lu and Nocedal, *Algorithm 778: L-BFGS-B*, ACM Transactions on Mathematical Software, 1997.
- Sorber, Van Barel and De Lathauwer, *Optimization-Based Algorithms for Tensor Decompositions*, SIAM Journal on Optimization, 2013. Cite the actual bounded Tensorlab algorithm and its parameters in addition to the package.

The adapters and derivative checks are provided as executable MATLAB source. No external MEX or Tensorlab execution has been performed in the preparation environment, which had neither MATLAB/Octave nor these installed dependencies. This is not a claim that the paper's benchmark results have been reproduced. Run the checks above on the experiment machine and save the exact MATLAB, compiler, package and CPU versions before reporting results.
