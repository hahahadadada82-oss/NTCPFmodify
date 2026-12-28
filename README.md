<!-- NTCPF-paper-entry -->
# NTCPF · Paper implementation

The [paper directory](paper/) contains the current MATLAB solvers and experiment launchers for Halpern-accelerated nonnegative CP factorization. See the [setup and experiment guide](paper/README.md) for the paired comparisons with AHALS, HER, inexact GN and L-BFGS-B.

~~~matlab
cd paper
RunMeFirst
out = demo_ntcpf(false);
run_experiments   % Preview the synthetic study
run_mnist_paper10 % Preview the MNIST study
~~~

The [MNIST workflow for Figure 8](paper/README.md#mnist-classification-and-figure-8) includes training, held-out classification and plotting. The paper experiments use a per-iterate KKT test. The main comparisons disable the safeguard. When enabled, the periodic safeguard uses `q = 5` and `theta = 0.1`.

---

## Earlier implementation

The remaining instructions describe the original root-level code. Use a fresh MATLAB session when switching versions.

# NTCPF

MATLAB code for nonnegative CP tensor factorization using Halpern acceleration, with HER as a comparison method.

## Setup

From the project root, run `RunMeFirst.m` in MATLAB, or add the following directories to the MATLAB path:

```matlab
addpath('ncpd_algos');
addpath('utils');
addpath('utils_result');
```

Some example scripts also use the included Tensor Toolbox. If needed, add `tensor_toolbox-master` to the MATLAB path.

## Example

```matlab
Y = rand(20,20,20);
R = 5;
opt.U = rand(20,R);
opt.V = rand(20,R);
opt.W = rand(20,R);
opt.itermax = 100;
opt.inneritermax = 100;
opt.stepmethod = 'HFB';
opt.modify = 'E';
opt.projchoose = 'BF';
opt.xi = 1e-30;
opt.check_interval = 5;

[check_record,U,V,W,out] = HalpernBCD(Y,R,1,opt);
[U_her,V_her,W_her,out_her] = herBCD(Y,R,opt);
```

`HalpernBCD` accepts a dense third-order tensor `Y`. Set `check=1` to enable the periodic safeguard or `check=0` to disable it. The HER implementation is provided in `herBCD.m`.

The included Tensor Toolbox is distributed with its own license and attribution files in `tensor_toolbox-master/`.
