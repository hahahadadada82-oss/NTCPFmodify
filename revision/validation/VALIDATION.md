# Validation record

> **Current scope, 2026-12-01: original AHALS restored.** The current
> `BCD_blkUpdt` is restored from the original implementation at commit
> `ed568f2`, including its update, fixed squared-update stopping rule and
> safety procedure. The exact-ridge column optimum and positive-xi reference
> descent analyses recorded below concern the earlier modified-kernel version.
> They do not establish a convergence proof or runtime validation for the
> restored original kernel. The current `r4_check_original_ahals` checks the
> original file fingerprint and hand-computed examples; it must be run in the
> actual MATLAB environment. This scope note does not rewrite the author's
> convergence proof or claim that the restored-kernel numerical checks have
> been executed here.

Date: 2026-11-30.

## Completed in this workspace

1. Read the submitted 13-page PDF and project source at GitHub commit
   `ed568f291596b0dc3e8f85c2cd19fa4bf3fb1a25`.
2. Independently reviewed the proposed fixed column-HALS reference theorem,
   cache dependencies, data definitions, and experiment aggregation.
3. Parsed and statically checked all 35 new/revised MATLAB files with MISS_HIT
   in MATLAB 2021a mode: no issues reported.
4. Executed `math_audit.py`: passed the independent mathematical objective/
   gradient, ridge-coordinate optimum, reference-descent and MTTKRP-cache
   checks. Numerical values are preserved in `math_audit_results.json`.
5. Checked patch formatting with `git diff --check`.

The independent Python calculation does not execute or emulate the complete
MATLAB solvers. It verifies mathematical identities; it is not a benchmark.

## Not executed here

- MATLAB or Octave integration tests (neither runtime was available).
- Compilation or execution of the official L-BFGS-B MEX.
- Execution of Tensorlab's bound-constrained Gauss–Newton solver.
- Formal synthetic, real-data, sensitivity, accuracy, or ablation experiments.
- Compilation of the original manuscript LaTeX or generation of new numerical
  result figures.

The external adapters use verified upstream interfaces, but remain pending
runtime validation in the author's installed MATLAB/dependency versions.
No speedup, success rate, or new method ranking is asserted.

## Required next checks in MATLAB

```matlab
addpath('revision'); r4_setup;
r4_smoke_test(false);
% Install/compile the dependencies described in revision/baselines/README.md.
r4_smoke_test(true);
cfg = r4_config('smoke');
outdir = run_reviewer4(cfg);
r4_analyze(outdir);
```

Resolve actual integration errors before starting the long formal batch.
The source checksum in each manifest prevents resuming a result directory
after implementation changes; use a new output directory after a fix.
