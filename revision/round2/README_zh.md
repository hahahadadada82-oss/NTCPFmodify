# Reviewer 4 实验：先运行总 tau-plot，再手工选择 median 方法

本目录包含全部 19 个 `rr2_*.m` 文件。核心求解器、数据生成、统计、绘图和两个实验入口都在同一仓库中，不再依赖聊天附件里的辅助脚本目录。

使用分支 `reviewer4-revision-20261130`。本轮 MATLAB 数值实验尚未在准备环境执行；下面的调用需要在安装好依赖的 MATLAB 环境运行。

## 1. 准备

将 MATLAB 当前目录切换到仓库根目录，然后设置路径：

```matlab
addpath('revision');
r4_setup();
```

`r4_setup` 会自动加入本目录。另需安装官方 L-BFGS-B-C 并编译 MATLAB MEX，以及安装 Tensorlab。安装步骤见 [外部基线说明](../baselines/README.md)。这些第三方软件按各自许可安装，不在本仓库重新分发。

在正式运行前按详细说明完成依赖和小例子检查：

```matlab
r4_dependencies(r4_method_ids(),true);
r4_smoke_test(true);
r4_check_external();
```

如果之前把聊天附件中的旧 `response_round2/matlab` 加入了 MATLAB path，先移除该旧目录，使用当前仓库中的脚本。

## 2. 第一阶段：完整 12 种配置的总 tau-plot

```matlab
run('revision/round2/rr2_stage1_tau.m');
```

入口会自动找到仓库和辅助脚本路径。默认结果目录是：

```text
revision/results/reviewer4_formal_rerun/
```

如需将结果放到其他磁盘，只修改 `rr2_stage1_tau.m` 顶部的 `outroot`。正式结果使用新的输出目录。

比较方法固定为：

```matlab
{'AHALS','HER','HC-BF','HC-AF','HA-BF','HA-AF', ...
 'HFA-BF','HFA-AF','HFB-BF','HFB-AF','L-BFGS-B','GN'}
```

八个 Halpern 配置全部使用 `halpern_safeguard=false`，即 `check=0`。每步采用加速点，不执行 interval 接受检查、reference sweep 或目标值回退。`trace_objective=true` 仅记录用于 tau 统计的目标值，记录开销计入运行时间。兼容字段 `check_interval=5` 在此模式下不触发接受检查。

主实验保持原数据尺度、`xi=1e-30`、内层 `(inner_tolerance,inner_iters)=(0.1,500)`，十类各 20 个张量和 20 个共同初值，共 48,000 次方法调用。

完成后查看结果目录中的：

```text
total_tau_twelve_methods/pooled_performance_profile.pdf
```

同目录保存原始统计，结果根目录保存 `main_index.mat`。第一阶段到此结束，不选择方法，也不启动 median 实验。

## 3. 第二阶段：看图后自行填写方法名单

打开 [rr2_stage2_median.m](rr2_stage2_median.m)，填写：

```matlab
selected_methods = {};  % 自己填写上面 12 个 ID 中的任意非空子集
selection_reason = '填写选择理由';
selection_name = 'manual_selection_01';
```

名单默认留空；未填写时脚本停止。方法数不限为三，不自动增加任何基线。Halpern 方法须带 `-BF` 或 `-AF` 后缀。

`main_index_file` 默认对应第一阶段的默认结果目录。如果第一阶段修改过 `outroot`，将这里的 `main_index_file` 改成对应的完整路径。随后单独运行：

```matlab
run('revision/round2/rr2_stage2_median.m');
```

该阶段继承父实验的无检查设置，使用前六类各自固定的第一个张量和原来的 20 个共同初值。选择 `m` 种方法时，共进行 `120*m` 次诊断运行。结果保存在：

```text
<outroot>/median_selected/<selection_name>/
```

保留原 `f/e` gap 的时间和迭代 median/IQR 图，并增加直接拟合误差、相对残差、KKT 残差和共享排列因子恢复误差。新曲线来自实际保存的因子历史；诊断记录时间不会替代第一阶段的 tau 计时。更换方法名单时使用新的 `selection_name`。

## 4. 源码和数据一致性

`r4_source_signature` 对核心和所有辅助函数计算源码指纹，只排除两个供作者编辑配置的入口文件 `rr2_stage1_tau.m` 和 `rr2_stage2_median.m`。这样，第一阶段后填写第二阶段的方法名单不会被误判为算法实现变更。实际运行参数、来源和选择仍保存在 manifest、`main_index.mat` 和选择记录中并校验。

旧外置辅助包与当前集成版覆盖的源码范围不同，正式实验请使用新的结果目录；不要改写旧 manifest 来跳过校验。第一阶段索引还保存结果的绝对路径，运行完成后不要随意移动结果目录。

## 5. 文件说明

| 文件 | 作用 |
|---|---|
| `rr2_stage1_tau.m` | 第一阶段独立入口 |
| `rr2_stage2_median.m` | 第二阶段独立入口 |
| `rr2_config.m`、`rr2_run_synthetic.m`、`rr2_pool_profiles.m` | 配置、主实验、总 tau 统计 |
| `rr2_record_selection.m`、`rr2_run_median.m` | 记录作者选择、重跑固定张量诊断 |
| `rr2_trace_metrics.m`、`rr2_plot_accuracy.m`、`rr2_plot_history.m` | 真实历史指标与绘图 |
| `rr2_export_absolute.m`、`rr2_resolve_methods.m`、`rr2_result_method.m`、`rr2_method_styles.m`、`rr2_file_sha256.m` | 质量表、方法与协议检查、绘图样式、文件指纹 |
| `rr2_run_observed.m`、`rr2_prepare_coil20.m`、`rr2_classify_coil20.m` | 后续真实数据和分类实验 |
| `rr2_paired_summary.m` | 单独声明的有检查机制实验；当前无检查主记录不适用 |

完整步骤见 [rerun_execution_zh.txt](rerun_execution_zh.txt)；其余原图表与补充实验的对应调用见 [matlab_workflow_zh.txt](matlab_workflow_zh.txt)。两份阶段入口不会自动启动额外补充实验。
