# L-BFGS-B identity-check workspace correction

Date: 2026-12-02.

## What failed

`r4a_check_lbfgsb` compares the original native wrapper against the continuous
gateway with an identity accepted-point callback. The quadratic, initial
point, bounds, memory length, iteration budget and native stopping parameters
are the same. No tensor experiment or AHALS inner solve is involved.

The original wrapper allocates native work storage `wa` with `mxMalloc`,
whereas the continuous gateway uses `mxCalloc`. On the supplied boundary
quadratic, the native implementation can read a compact-matrix entry before
that entry has been written. Previous heap contents can therefore alter
the ordinary wrapper's trajectory.

## Reproduced evidence

The independent C-kernel reproduction uses the same 12-dimensional quadratic,
memory length five, and fifteen accepted steps as the MATLAB check.

- Zero-initialized original and patched kernels agree exactly on the task,
  point and objective at every one of 32 native calls.
- Setting only `wa[350]` (C zero-based index) to `1.8807072691783908` changes
  the first trajectory at native call six, after two accepted steps.
- The final normalized point difference is about `7.55e-9`, exceeding the
  unchanged `1e-13` self-test threshold. The final objective difference is
  only about `2.2e-16`; comparing objectives alone would miss the discrepancy.
- The affected entry is `snd(6,6)`. An earlier iteration has no free
  coordinates and skips `formk`; a later call updates an old compact-matrix
  entry whose preceding value was never constructed.

The [regression source](../revision/validation/lbfgsb_workspace_regression.py)
and [measured evidence](../revision/validation/lbfgsb_workspace_evidence.json)
also check a separately solved active-set optimum and its KKT conditions.
The evidence records the compiler and numerical source hashes. These tests
execute standalone C shared libraries, not MATLAB or Windows MEX files.
The user's old assertion did not print numerical differences, so the exact
state of that particular Windows process cannot be reconstructed from its
message alone.

## Implemented correction

`revision/baselines/r4_build_lbfgsb.m` now compiles a temporary copy of the
original wrapper. The helper `r4_patch_lbfgsb_wrapper.m` changes only its
`wa` allocation to `mxCalloc`. The downloaded source files and original
numerical kernel are not edited. Both gateways then start with identical
zero work storage. The ordinary binary keeps its `lbfgsb_wrapper` name.

`requirements.m` checks the new `Matlab/r4_lbfgsb_build.mat` record, including
the wrapper, initialization patch, all numerical C sources, header, platform
and binary hashes. Existing binaries without this record are rebuilt once;
subsequent calls reuse matching binaries. Existing Windows compiler setup
through `D:\mingw81` is preserved.

The identity test retains the same fixture and `1e-13` tolerance. Its error
now prints point/objective discrepancies, both native exit codes, iteration
counts, internal-call counts and resolved binary paths. It additionally
requires equal internal-call counts when the identity check passes.

Zero initialization makes the existing native behavior deterministic and
matches the continuous gateway. In the affected boundary case the original
kernel can still refresh its limited-memory matrices. This change does not
reconstruct missing compact Gram entries or claim to fix every upstream
bookkeeping issue; no change to that numerical kernel is included here.

## Run after updating

Keep the existing configuration in `run_experiments.m`. With
`settings.auto_setup=true` and `settings.run_checks=true`, run that file
again. Setup detects the old ordinary MEX, configures the existing compiler
and rebuilds it before the small checks. The current dedicated hook already
initializes its workspace and needs no change for this correction.

To run only setup and the affected check first:

```matlab
requirements
report = r4a_check_lbfgsb();
assert(report.passed);
```

The reported failure occurs before the formal experiment loop. Keep existing
result folders and use a new output directory when starting with changed
source files. This correction does not require changing the AHALS inner
tolerance, regularization coefficient, KKT target or window period.

## Validation limits

The standalone C regression and MATLAB static parsing were run in the
development environment. MATLAB/Octave is unavailable there; compilation
and execution of the corrected MEX self-test must still complete on the
experiment machine. No tensor speedup or convergence result is inferred
from this self-test.
