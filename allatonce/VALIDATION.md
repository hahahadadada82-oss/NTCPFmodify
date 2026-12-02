# Validation of the whole-variable extension

Date: 2026-12-01.

## Executed in the development environment

- Parsed all 22 MATLAB source files in `allatonce` with MISS_HIT; no syntax errors.
- Compiled the official L-BFGS-B C kernel and the generated accepted-step patch with GCC. With the hook disabled, all 92 reverse-communication calls agreed on the variables, objective, gradient and entire numerical workspace; there were 22 accepted steps.
- Checked 35 externally transformed accepted steps against the actual stored curvature pairs. The stored displacement and gradient differences agreed with the actual consecutive accepted points; five memory pairs were retained.
- Forced a nonpositive curvature pair and verified that the update was skipped.
- Checked the new MEX gateway as C99 with `-Wall -Wextra -Werror -pedantic` using a small header declaring the MEX API. This checks C syntax; it is not a MATLAB MEX execution.
- Validated the narrow GN source transformation against Tensorlab 2.01 and 3.0 source layouts. Removing the inserted accepted-step hook and restoring the original function name recovered the normalized original source. Both generated source samples parsed successfully.
- Independently reviewed accepted-point handling, use of the regularized KKT gradient, retained engine state, timing of additional work, and budget-censored paired statistics.

## Required check on the experiment machine

MATLAB and Octave are unavailable in the development environment. The actual MATLAB MEX interface, Tensorlab callbacks, figure export and CP traces therefore still require the supplied small checks on the experiment machine:

```matlab
r4a_prepare(lbfgsb_root,tensorlab_root); % once after installing/updating this extension
checks=r4a_check();
assert(checks.passed);
```

The checks cover native versus identity-hook parity; GN continuation at changed points; L-BFGS-B history retention, stopping and callback errors; every configured CP adapter's online objective/KKT against independent validation at stored actual iterates; and a small analysis fixture excluding out-of-budget/offline values from success counts.

These are correctness checks. No Class 1 timing or acceleration benefit has been measured here. The requested experiment uses 200-by-200-by-200 tensors with rank 5 and target column cosine 0.95, with 38 default configurations and no HC runs. Its results must be obtained by running the experiment.

## Scope of the implementation

The new files are isolated in the top-level `allatonce` directory. Existing AHALS updates, the original external adapters, and the original 23-method experiment source files are not modified by this extension. The GN source copy and L-BFGS-B hook binary are generated locally from the user's existing toolboxes; neither original toolbox is overwritten.

## Retained-memory self-test correction

The original MATLAB retained-memory fixture was unsuitable: the boundary quadratic triggers the upstream native memory refresh even without the Halpern hook. With its fixed anchor, later actual points repeat, so their zero secants correctly produce skipped updates. The final native `col` and `iupdat` counters are therefore not evidence that history was discarded on every step.

The failure was reproduced with the same normalized upstream kernel SHA256 as the user's build (`aa08d294c0ff9fe64da4c327dfd033c0078a6b2be6d9e9d59885227c839c75a9`). In the original fixture, 15 transformed steps ended with zero retained pairs and 12 skipped updates. The same initial native memory refresh also appeared in the unmodified original kernel with no hook.

`r4a_check_lbfgsb.m` now checks retained history using a separate deterministic positive-definite quadratic with an interior minimizer. The compiled C reproduction completed 15 transformed steps with 14 stored updates and 5 retained pairs, no resets or skips, and positive actual secant curvature. All 14 stored displacement/gradient pairs agreed exactly with the actual successive transformed points. The original fixture remains as a regression for repeated points and skipped zero secants; its final state is still checked.

This correction changes the MATLAB self-test only. The MEX gateway, native kernel patch, solver updates and experiment settings are unchanged, so an already built hook does not need recompilation. MATLAB-side execution of the corrected test still needs to be performed on the user's machine.

## Projected native proposals and the transform precondition

The original transform checked all four point vectors for nonnegativity
before calling `halpernstep`, even though that function already projects
the native base and the outer transform projects the final candidate.
That precondition prevented the existing projection from handling finite
signed native proposals. Only the fixed anchor and previously committed
actual iterate must already be nonnegative.

The original upstream `lnsrlb` routine was exercised directly through the
compiled C library. Starting from the feasible scalar
`x=0.006224581815222323`, with descent direction
`d=-0.005484900296072389`, `z=x+d>0`, and linear objective `f(x)=x`,
the native line search used `step=1.1348577876027397` and formed
`x=step*d+old_x=-8.673617379884035e-19`. It returned `NEW_X` at this point.
This reproduces an accepted-point boundary-roundoff mechanism in unchanged
upstream code. It does not reproduce the user's entire tensor run, and the
old generic error did not record the magnitude of that user's violation.

The corrected adapters use the existing projected-base Halpern formula and
the final nonnegative projection. They retain finite/real/shape checks,
save the projected base as BF history, and return the actual final point.
The BASE controls also apply the final projection. A changed actual point
gets a matching objective and gradient; an unchanged point reuses its raw
native cache. No intermediate projected-base objective evaluation or new
acceptance/backtracking rule is introduced. `history.base_F` remains the
raw native proposal's objective, not the projected base's objective.
The actual-iterate traces and KKT tests use the actual final point.

L-BFGS-B records raw base minima and negative-coordinate counts. Its
existing gateway detects changes between the raw native proposal and the
actual returned point, so the existing native patch forms secants from
the actual points and gradients. The C gateway and kernel patch are
unchanged; an existing MEX does not need recompilation.

The five changed/new MATLAB source files parsed successfully with MISS_HIT.
The repository's core check now includes signed native proposals for all
38 configurations, equivalence to their projected bases, rejection of
NaN/Inf proposals, and rejection of an infeasible committed iterate.
Those MATLAB checks are supplied for execution on the experiment machine;
they were not executed in MATLAB in this development environment.

After updating, run `checks=r4a_check(); assert(checks.passed);`. Start a new
result directory because solver sources changed. The helper
`r4a_restart_class1_after_fix(old_dir)` preserves the old configuration and
reuses its saved tensors/initial factors while recomputing solver results
under one current source version. It does not bypass signature checks.

## Native identity and workspace initialization, 2026-12-02

The earlier standalone parity tests initialized both native workspaces to
zero. They did not cover the ordinary MATLAB wrapper's `mxMalloc` storage.
A new C regression reproduces the reported kind of identity failure by
changing only one initially unwritten native workspace value. It verifies
exact identity through 15 accepted steps when both workspaces are zeroed,
and independently checks the constrained quadratic's optimum and KKT
conditions. Source, compiler details and measured differences are retained
in [the focused diagnosis and evidence](IDENTITY_CHECK_FIX.md).

The standard builder now compiles a temporary wrapper copy that allocates
`wa` using `mxCalloc`, matching the continuous hook. Setup verifies a build
record and rebuilds old ordinary binaries automatically. The native kernel
and its existing memory-refresh behavior remain unchanged. The strict
identity threshold is retained, with more diagnostic information on failure.
This addresses initialization-dependent parity, not all upstream compact
matrix cache bookkeeping. MATLAB MEX execution remains a local validation
requirement; no tensor experiment was run in this development environment.
