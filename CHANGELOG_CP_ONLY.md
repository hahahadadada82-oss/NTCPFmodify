# CP-only transformation — 2026-10-17

## Scope

Project application-level solvers now use only dense order-3 CP input. Removed internal `isTucker` branches, G/core-tensor arguments and associated helper files. No changes were made to the acceleration formula, the safeguard decision rule, the HER extrapolation rule, or experiment configurations.

## Modified project files (7)

- `ncpd_algos/dim_norm_mode.m`: now returns `[normY2, Y_mode]` for a dense CP input. Its original Andersen Man Shun Ang credit is retained.
- `ncpd_algos/HalpernBCD.m`: uses the CP-only preprocessing, mode-RHS, reference sweep, and objective calls.
- `ncpd_algos/herBCD.m`: removes the compressed-input branches and retains the original CP update and objective formulas.
- `ncpd_algos/ntcpf_mode_rhs.m`: accepts `(mode,Y_mode,U,V,W)` and computes the three CP MTTKRP terms.
- `ncpd_algos/BCD_reference_sweep.m`: accepts `(Y_mode,U,V,W,xi,inneritermax)`.
- `utils/ntcpf_regobjective.m`: accepts `(normY2,Y_mode,U,V,W,xi)` and uses the existing CP objective function.
- `ncpd_algos/test_forplot_realdata.m`: removes commented-out alternate-compression setup without altering the live CP script.

## Removed project files (10)

- `ncpd_algos/Tucker_compression_bigdata.m`
- `ncpd_algos/compute_tucker_matrix.m`
- `ncpd_algos/ini_Tucker.m`
- `ncpd_algos/objfun_Tucker.m`
- `ncpd_algos/objfun_Tucker_her.m`
- `ncpd_algos/tensor_mult_mode_1_2.m`
- `ncpd_algos/tensor_mult_mode_1_3.m`
- `ncpd_algos/tensor_mult_mode_2_3.m`
- `ncpd_algos/test_forplot_realdata.asv`
- `utils/objfunTucker.m`

All of these are project-specific compressed-tensor utilities or an obsolete editor backup.

## Author attribution

The existing inline comments naming **Andersen Man Shun Ang** have been retained. See `AUTHOR_CREDITS.md` for a file-by-file index of explicit source annotations. Third-party Tensor Toolbox is unchanged and keeps its license.

## Verification and publishing

The code-only archive is prepared for a source-focused GitHub replacement. The target repository must be available to the connected GitHub App before publishing. Nothing in this package claims the repository was already updated. There is no MATLAB/Octave runtime in the preparation environment.
