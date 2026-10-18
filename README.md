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
