# NTCPF — CP-only MATLAB implementation

This package contains the nonnegative third-order **CP tensor factorization** implementations (Halpern acceleration and HER baseline). The application-level solvers accept a dense MATLAB `double` tensor directly. There is **no `isTucker` setting or compressed-core input option** in these solvers.

## Run

In MATLAB, start from the project root and run `RunMeFirst.m` or add the project paths manually:

```matlab
addpath('ncpd_algos');
addpath('utils');
addpath('utils_result');

R = 5;
Y = rand(20, 20, 20);
opt.U = rand(20, R);
opt.V = rand(20, R);
opt.W = rand(20, R);
opt.itermax = 100;
opt.inneritermax = 100;
opt.stepmethod = 'HFB';
opt.modify = 'E';
opt.projchoose = 'BF';
opt.xi = 1e-30;
opt.check_interval = 5;

[check_record, U, V, W, out] = HalpernBCD(Y, R, 1, opt);
[U_her, V_her, W_her, out_her] = herBCD(Y, R, opt);
```

- For HalpernBCD, `check=1` enables the periodic reference-BCD safeguard, and `check=0` disables it.
- Tensor Toolbox (in `tensor_toolbox-master/`) is a separate, third-party MATLAB dependency used by some experimental scripts. It has **not been edited**. Its license and author attributions are preserved.
- The source-only ZIP excludes the large sample datasets, `.mat` results, graphics and experiment archives, and includes the MATLAB code plus original Tensor Toolbox source and documentation. The full-project ZIP also includes the original data and graphics.
- `CHANGELOG_CP_ONLY.md` records precisely which project-specific files changed or were removed.

**Scope and verification:** These changes remove the alternate compressed-tensor input branches and make all related interfaces CP-only. The remaining algorithm logic and experimental scripts were not otherwise revised. MATLAB/Octave execution was not available during preparation, so verification is static (signature consistency, symbol references, author-comment preservation and unchanged-code comparison), not a full reproduction of experiments.
