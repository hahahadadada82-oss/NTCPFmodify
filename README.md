# NTCPF

MATLAB code for nonnegative CP tensor factorization using Halpern acceleration, with HER as a comparison method.

## 当前统一入口：只编辑 run_experiments.m

当前配置为 **inner 灵敏性实验，10×10 配对，关闭 safeguard**；下一阶段 `rank25` 同样关闭。
入口、规划和执行会核验实际任务的保护开关，防止旧规划器忽略 false 后继续计算。
两个阶段分别输出到 `04_inner_off`、`05_rank25_off`。具体修复与调用见
[补充实验关闭保护说明](SUPPLEMENT_UNCHECKED_FIX_zh.md)。

专用保护机制对照仍可显式选择 `safeguard_ablation`，其完整参考下降判据与 on/off
配对用法见 [safeguard调用说明](SAFEGUARD_REFERENCE1_zh.md)。

新的六类论文流程见 [完整实验顺序与调用](EXPERIMENT_SEQUENCE_zh.md)：
`screen` → 手动选变体 → `safeguard` → `main` → `inner` → `rank25`；
本轮不安排 median 曲线。无噪声输出原目标值分布；有噪声另外输出因子恢复分布。
保护阶段自动输出真实检查/拒绝率和耗时统计，派生阶段复用实际输入和兼容结果。

在仓库根目录打开 [run_experiments.m](run_experiments.m)，修改顶部配置后直接运行。
它自动调用 [requirements.m](requirements.m) 恢复所选方法的环境，Windows 编译器默认路径
为 `D:\mingw81`；已验证可用的 MEX 会复用。依赖路径也在同一配置区填写。

```matlab
run('run_experiments.m');
```

统一入口支持原 AHALS/HER、全变量 GN/L-BFGS-B，以及三个基础算法各自的
HA/HFA/HFB × N/E/R × BF/AF。manual 默认只加速 AHALS，共22个配置；
论文 screen 加入一个HC代表，共23个。仍可手动选择三个基础算法均加速（58个）或
仅 GN/L-BFGS-B 加速（38个）；不为HC重复计算等价配置。
AHALS 的 ridge 列更新保持不变；内层范数比例由 `settings.inner_tolerance` 配置，默认 `0.1`。
例如设置 `settings.inner_tolerance=0.01`，内核就按范数比例 `0.01` 判断，平方量阈值为 `1e-4`。

带保护实验使用 `halpern_safeguard=true`，接受系数 `safeguard_decrease_fraction` 默认为1；
专用 `safeguard_ablation` 入口自动创建 off/on，实际 on 周期取 `study_q_values`。
inner/rank25 默认不执行外层保护检查。AHALS 带保护版本保留原精确列扫描参考；
GN/L-BFGS-B 使用带下降证书的参考点，并在原生算法非 KKT 退出后继续认证投影梯度检查点。
所有方法每个实际迭代点均检查同一正则化 KKT 指标，终点拟合质量报告未正则化目标值。
关闭 safeguard 可做无检查消融，但不对应检查点收敛定理。

`new/resume/analyze/plan` 分别用于新实验、续跑、重新分析和查看配置。
本轮由 KKT 时间 tau 图、终点质量分布、保护统计和灵敏性结果支撑实验结论；
筛选后仍由作者手动选择变体。详见 [统一入口中文说明](UNIFIED_EXPERIMENTS_zh.md)
及 [实现与验证说明](allatonce/README.md)。

源码更新后使用新结果目录，保留旧结果。相同源码和配置的中断批次才使用 `resume`。
当前发布经过静态检查；MATLAB/native 检查由作者环境中的 `run_checks=true` 执行。

## 历史兼容入口：原 23 配置两阶段实验（本轮不采用 median 阶段）

以下保留旧版调用供既有结果使用。本轮论文按上面的五阶段流程执行，主比较后直接进入内层灵敏性与较高秩实验。

本轮全部实验代码已放在同一个仓库中。使用 `reviewer4-revision-20261130`
分支，并阅读 [完整中文运行说明](revision/round2/README_zh.md)。

- [环境与依赖路径入口](requirements.m)
- [第一阶段：23 个配置的统一 KKT tau-plot](revision/round2/rr2_stage1_tau.m)
- [第二阶段：手工选择方法后的 median 实验](revision/round2/rr2_stage2_median.m)
- [复用旧 Y / X_true / initialset 的 median 调用说明](legacy_instance_median_zh.md)
- [全部辅助脚本及详细说明](revision/round2/)

在 MATLAB 中切换到仓库根目录。先打开 `requirements.m`，必要时填写
`lbfgsb_root` 和 `tensorlab_root`，然后运行：

```matlab
run('requirements.m');
run('revision/round2/rr2_stage1_tau.m');
```

`requirements.m` 自动检测已有工具包和编译的 MEX、配置项目与依赖路径。
已有 `lbfgsb_wrapper` 会复用；缺少 MEX 时才按脚本流程编译。
外部包未找到时，根据提示填写安装路径。

第一阶段生成总图后结束。看完图后，编辑第二阶段脚本中的
`selected_methods`，再单独运行：

```matlab
run('revision/round2/rr2_stage2_median.m');
```

入口自动识别仓库路径，默认结果目录为
`revision/results/reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01/`。第一阶段的 19 个 Halpern 配置
全部使用 `halpern_safeguard=false`（`check=0`）；目标值日志只用于统计，
不控制加速点的接受。第二阶段名单默认留空，完全由作者填写。
全部方法每个实际外层迭代使用同一个 KKT 残差阈值 1e-6 停机，median 默认继承同一规则。
N/E/R 使用新的历史修正幅度；HC 只运行 `HC-N-BF` 一个代表，
HA/HFA/HFB 各保留 N/E/R × BF/AF 六个配置，加四个基线，共 23 个。
每类 10 个 instances、每实例 10 个不同初值；同一个 `(class,dataset,start)`
的所有方法共享完全相同的张量与初始因子。所有主实验类别 `max_iters=1000`、
`inner_tolerance=0.1`、`inner_iters=500`、KKT 容差 `1e-6`。
十类合计 23000 次求解。共同 `max_time=60` 秒沿用上一版设置。
MATLAB 数值实验仍需在作者的实验环境运行。

当前内层 `BCD_blkUpdt` 保留五参数调用的兼容性，新增可选第六参数传入内层阈值，仍为单输出。ridge 坐标公式的分子包含
`-xi*V`，允许真实零边界解，`xi=0` 的零曲率平坦列保留。内层停止采用
Gillis–Glineur A-HALS 论文 §3.2、Algorithm 3 的相邻更新**Frobenius 范数比**：
本轮更新量不超过首轮的 `inner_tolerance` 倍时停止（包含等号）；首轮更新量为零时立即结束。
默认比例为 `0.1`，比较平方量时使用 `0.1^2=0.01`。阈值允许在 `[0,1]` 内配置，
并记录实际使用值；`0.01` 对应平方量阈值 `1e-4`。该参数作用于 AHALS、HER 及 AHALS-H 的
候选子问题求解，不改变 GN 的共轭梯度容差或共同外层 KKT 阈值。源码或阈值改变后使用新的结果目录。
`inner_iters=500` 仍为固定上限，没有照搬论文按计算成本设置的上限。
详细定义与文献见 [当前内层规则](revision/README.md#inner-ahals-stopping-rule)。内核版本为
`ridge_ahals_norm_update_v1`，内层停止规则为 `ahals_norm_update_ratio_v1`。
求解、接受/回退判据及 KKT 停机针对含正则项的 `F_xi`；终点拟合质量、相对残差及
objective-gap 质量副图使用未正则化 `f_data`。公式一致不自动构成框架收敛性认证。

本版本使用上述 `_ridgeAHALS_norm01` 新目录，第二阶段指向同一目录。
之前内核版本的结果保留在原目录，不能与本版本运行混写或合并。
不要修改已有 `manifest` 或 `source_signature` 来强行续写；这次不迁移旧结果。

## 直接复用旧 instance 运行 median

如果已有 `Y.mat`、`X_true.mat` 和 `initialset.mat`，可以使用原来的观测张量、
真实因子和初始点，按当前 KKT / N/E/R 算法重新运行手动选定的方法。
打开根目录 [legacy_instance_median_example.m](legacy_instance_median_example.m)，
填写 `instance_dir`、`selected_methods` 和新的 `outdir`，然后运行：

```matlab
run('requirements.m');
run('legacy_instance_median_example.m');
```

该入口独立生成 median 结果，无需先建立新版 stage-one 结果目录。
它保留旧数据，自动从实际数组读取尺寸和秩，并使用指定的旧初始点。
默认 `start_indices=[]` 使用文件中的全部初始点；如要使用原顺序中的前 10 个，
设置 `start_indices=1:10`。若旧初值含负元素，默认统一取非负投影并记录改动，
然后将同一个可行初值交给所有方法。完整参数、输出图和终点质量判读见
[旧 instance median 说明](legacy_instance_median_zh.md)。

## Archived example setup (optional)

The current revision workflow uses [requirements.m](requirements.m). For the older standalone examples below, run `RunMeFirst.m` in MATLAB, or add the following directories to the MATLAB path:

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
It documents the ridge-consistent AHALS block update with the paper's norm-update stopping rule, the N/E/R mechanism with a new gamma definition, common per-iterate
KKT stopping, cached objectives and gradients, two all-at-once baselines,
reproducible paired experiments, and manuscript replacement material.

The existing `test_*.m` and plotting scripts below are archived experiments.
Their old gamma definitions and stopping protocols must not be relabelled as current results.
Use `r4_config`, `run_reviewer4`, and `r4_analyze` for the new experiment suite.
MATLAB/MEX integration and new benchmark results still require execution in
the author's MATLAB environment; the revision includes explicit smoke checks.

