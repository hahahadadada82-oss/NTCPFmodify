# NTCPF

MATLAB code for nonnegative CP tensor factorization using Halpern acceleration, with HER as a comparison method.

## 当前修订实验：两个独立阶段

本轮全部实验代码已放在同一个仓库中。使用 `reviewer4-revision-20261130`
分支，并阅读 [完整中文运行说明](revision/round2/README_zh.md)。

- [第一阶段：28 个配置的统一 KKT tau-plot](revision/round2/rr2_stage1_tau.m)
- [第二阶段：手工选择方法后的 median 实验](revision/round2/rr2_stage2_median.m)
- [全部辅助脚本及详细说明](revision/round2/)

在 MATLAB 中切换到仓库根目录，按说明安装 L-BFGS-B MEX 和 Tensorlab 后：

```matlab
run('revision/round2/rr2_stage1_tau.m');
```

第一阶段生成总图后结束。看完图后，编辑第二阶段脚本中的
`selected_methods`，再单独运行：

```matlab
run('revision/round2/rr2_stage2_median.m');
```

入口自动识别仓库路径，默认结果目录为
`revision/results/reviewer4_kkt_ner_rerun/`。第一阶段的 24 个 Halpern 配置
全部使用 `halpern_safeguard=false`（`check=0`）；目标值日志只用于统计，
不控制加速点的接受。第二阶段名单默认留空，完全由作者填写。
全部方法每个实际外层迭代使用同一个 KKT 残差阈值 1e-6 停机，median 默认继承同一规则。
N/E/R 使用新的历史修正幅度；HC 的六个配置同轨迹，28 是配置数。
MATLAB 数值实验仍需在作者的实验环境运行。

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

# Reviewer 4 revision

The new revision entry point is [`revision/README.md`](revision/README.md).
It documents the corrected regularized HALS/reference sweep, the restored N/E/R mechanism with a new gamma definition, common per-iterate
KKT stopping, cached objectives and gradients, two all-at-once baselines,
reproducible paired experiments, and manuscript replacement material.

The existing `test_*.m` and plotting scripts below are archived experiments.
Their old gamma definitions and stopping protocols must not be relabelled as current results.
Use `r4_config`, `run_reviewer4`, and `r4_analyze` for the new experiment suite.
MATLAB/MEX integration and new benchmark results still require execution in
the author's MATLAB environment; the revision includes explicit smoke checks.

