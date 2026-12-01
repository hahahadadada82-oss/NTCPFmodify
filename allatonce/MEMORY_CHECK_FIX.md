# Fix for the L-BFGS-B retained-memory self-test

This update corrects `r4a_check_lbfgsb.m`. It does not change the numerical solver, C gateway, native kernel patch, Halpern formulas, KKT stopping rule or 38-method Class 1 settings.

The previous test incorrectly required its boundary-dominated quadratic to finish with at least two retained curvature pairs. The native solver can reset its memory, and that fixture's fixed anchor subsequently produces repeated actual points and skipped zero secants. The new test uses a separate nondegenerate quadratic for the same strict retained-memory assertion and keeps the original fixture to check repeated-point behavior.

## Install

Replace this file in the existing checkout:

```text
allatonce/r4a_check_lbfgsb.m
```

The accompanying `VALIDATION.md` records the independent C reproduction. There is no need to rebuild the already successful `r4a_lbfgsb_mex` for this correction.

## Run

In the existing MATLAB session:

```matlab
repo='E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130';
cd(repo);
addpath(fullfile(repo,'revision'),'-begin');
addpath(fullfile(repo,'allatonce'),'-begin');
r4a_setup();
clear r4a_check_lbfgsb r4a_check

checks=r4a_check();
assert(checks.passed);
```

The L-BFGS-B report separately shows the retained-memory fixture's `modified_memory_pairs` / `modified_native_updates` and the original fixture's zero-step / skipped-update diagnostics. An original-fixture terminal pair count of zero is allowed; the separate retained-memory test must still pass.

After the complete check passes, start the requested pilot:

```matlab
cfg=r4a_class1_config('pilot');
cfg.output_dir=fullfile(repo,'allatonce','results','class1_200_c095_pilot_v1');
outdir=r4a_run_class1(cfg);
```

This uses 200-by-200-by-200 tensors, target column cosine 0.95, rank 5, no observation noise, and 38 default configurations. Checks do not establish an acceleration benefit; the paired experiment measures it.
