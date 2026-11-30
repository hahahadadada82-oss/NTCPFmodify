# All-at-once nonnegative CP baselines

The two adapters minimize exactly the same objective as the revised block methods:

\[
F(U)=\tfrac12\|Y-\sum_{r=1}^{R}u_r^{(1)}\circ\cdots\circ u_r^{(N)}\|_F^2
 +\tfrac{\xi}{2}\sum_n\|U^{(n)}\|_F^2,\qquad U^{(n)}\ge0.
\]

They receive the same saved `U0`, rank, data and `xi`. The code does not normalize or rebalance factors during either solver. Such changes would change the regularization penalty. A separate `xi=0` accuracy experiment is supported, but does not establish any positive-`xi` compactness result.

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

`r4_build_lbfgsb` uses the same source files and compiler flags as upstream `Matlab/compile_mex.m`, while omitting its large demonstration problems. It does not alter the official numerical source. A MATLAB-compatible C compiler is required. Compilation and execution must be verified on the machine used for the reported experiments.

The documented high-level upstream call is `[x,f,info]=lbfgsb(fcn,l,u,opts)`. For correct accepted-iterate tracing, this project calls its **unchanged official MEX** directly:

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
r4_check_gradients();                 % no external toolbox needed
r4_check_gn_product();                % explicit-Jacobian check; no external toolbox
r4_check_external({'L-BFGS-B'});       % compiled official MEX required
r4_check_external({'GN'});            % licensed Tensorlab required
r4_check_external();                  % both required; no silent skipping
r4_smoke_test(true);                  % also check the block-method integration
r4_check_stopping(true);              % common stopping/budget modes; all twelve engines required
```

The GN external check also runs `r4_check_gn_product` before invoking Tensorlab. This checks the matrix-free product against an independently formed Jacobian on small problems, including zero columns and the regularization term. It is a derivative check, not a benchmark result.

Run `r4_check_stopping(true)` before starting the fresh Stage 1 batch. It checks the common formula's edge cases and exercises both a positive shared tolerance and budget-only mode with all twelve actual solver configurations. It requires both installed external engines; this tiny correctness check is not a timing comparison.

An individual run uses the same interface for either engine:

```matlab
problem = r4_problem(Y,rank,xi);
opts = struct('max_iters',5000,'max_time',60, ...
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

The formal runner now resolves twelve explicit method IDs using
`r4_method_spec`/`r4_method_specs`; these two external engines retain their
`L-BFGS-B` and `GN` IDs. Every result includes resolved method metadata. See
`../README.md` for the eight actual BF/AF Halpern configurations.
The main Halpern-only `halpern_safeguard=false` flag does not disable either
external optimizer's native acceptance strategy. Their result/details
metadata use `lbfgsb_native` and `gn_native_trust_region`, respectively.

## 4. Accuracy and timing conventions

All adapters report the common unit-step projected-gradient mapping

\[
G(U)=x-\max(0,x-\nabla F(x)),\qquad
\mathrm{kkt\_rel}=\|G(U)\|_2/\max(1,\|x\|_2),\quad x=\mathrm{pack}(U).
\]

All twelve methods use the same paper Eq. (51) test through `ntcpf_stopping_test`: the maximum of `abs(fit_new-fit_old)/fit_new` and every factor's `norm(U_new-U_old,'fro')/norm(U_new,'fro')` must be at most `stop_tolerance`. The test uses consecutive actual accepted points; trial line-search/trust-region values do not count as iterates. Stage 1 uses `1e-6` for Classes 1/2 and `1e-8` for Classes 3–10, with their common 5000/1000 iteration ceilings and an additional shared 60-second budget. Fit is the unregularized half-squared residual; using the full square gives the same ratio.

The adapters set native objective/step tolerances to zero and apply the shared test themselves. Legacy `gtol`, `ftol`, and `xtol` fields are retained for compatibility, not as separate accuracy-based termination rules. Native machine-level stagnation, line-search failure, and other numerical returns remain reported with their actual reason; they are not relabelled as satisfying the common test. The projected-gradient mapping above remains a diagnostic, and satisfying Eq. (51) does not certify stationarity or optimality. Performance-profile targets and final quality are evaluated separately from the stop reason.

For the selected-method median diagnostic, `rr2_run_median` sets `stop_tolerance=0` for every selected method together and retains the parent time/iteration budgets. This disables the common accuracy test for that diagnostic only. It cannot force an external solver to continue through numerical failure; histories end where the run actually ends and must not be padded or extrapolated.

`runtime` includes the initial common evaluation, optimization, callbacks, logging and accepted final-point processing. One final independent direct-residual/gradient diagnostic is measured separately as `validation_time`. Wall-clock limits are checked at callbacks; a single expensive contraction or native operation can overrun a time limit. Analysis must retain only trace entries within the selected budget and report any overrun.

Final reconstruction error is computed by explicitly forming `CP(U)-Y`. It is not obtained by subtracting three large Gram-identity terms near machine precision. `r4_objective` also switches to direct residual calculations in the cancellation-sensitive range. A nonzero `xi` generally prevents a noiseless reconstruction from reaching zero residual at the penalized optimum, so the separate unregularized accuracy experiment is needed.

Callback objective/gradient counts and GN matrix-vector/preconditioner calls are recorded. The direct GN adapter also counts each explicit `cpdgen` reconstruction and `mtkrprod` contraction, including any common initial/final evaluations in the timed run. These are call counts, not estimates of scalar operations or Tensorlab's lower-level kernel work; they are not inferred from iteration numbers. The separately timed final validation is excluded.

## 5. Source references and verification status

- L-BFGS-B-C: [official repository](https://github.com/stephenbeckr/L-BFGS-B-C), especially `Matlab/lbfgsb.m`, `Matlab/lbfgsb_wrapper.c`, `Matlab/compile_mex.m` and `src/lbfgsb.h` at the pinned commit.
- Tensorlab: [official documentation](https://www.tensorlab.net/doc/), especially the CP decomposition and complex optimization sections; function help and source for `nlsb_gndl`, `cpdgen`, `mtkrprod`, and `mpcg` in the user's licensed installation.
- Byrd, Lu, Nocedal and Zhu, *A Limited Memory Algorithm for Bound Constrained Optimization*, SIAM Journal on Scientific Computing, 1995; Zhu, Byrd, Lu and Nocedal, *Algorithm 778: L-BFGS-B*, ACM Transactions on Mathematical Software, 1997.
- Sorber, Van Barel and De Lathauwer, *Optimization-Based Algorithms for Tensor Decompositions*, SIAM Journal on Optimization, 2013. Cite the actual bounded Tensorlab algorithm and its parameters in addition to the package.

The adapters and derivative checks are provided as executable MATLAB source. No external MEX or Tensorlab execution has been performed in the preparation environment, which had neither MATLAB/Octave nor these installed dependencies. This is not a claim that the paper's benchmark results have been reproduced. Run the checks above on the experiment machine and save the exact MATLAB, compiler, package and CPU versions before reporting results.
