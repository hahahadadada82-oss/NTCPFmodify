# 仅用 C02 / C04 做三项补充实验

适用分支：`reviewer4-revision-20261130`。这次只扩展实验入口的类别选择；保留已有求解器、计算源码签名以及所有复用和续跑校验。

## 一次性安装

将 `r4u_study_plan.m` 和 `install_noisy_dense_study.m` 放到仓库根目录，与现有 `run_experiments.m`、`requirements.m` 同级。保留本机已经改好的 `run_experiments.m`，不要用仓库默认配置覆盖它。

在 MATLAB 仓库根目录执行：

```matlab
install_noisy_dense_study
```

安装器先做不调用求解器的规划检查，再备份现有入口，并仅替换一处规划器调用。重复运行安装器也可以。检查包括 C02/C04、R25 on/off 配对、原 R5 study 协议、C04 与旧规划的逐字段一致性以及安装前后计算源码签名不变。不会生成张量、编译 MEX 或执行论文实验。

GitHub 版 `run_experiments.m` 已使用新入口。手动安装也可将：
```matlab
study_plan = r4a_study_plan(settings,experiment_root);
```
替换为：
```matlab
study_plan = r4u_study_plan(settings,experiment_root);
```

## 共用配置

所有设置都改在 `run_experiments.m` 的用户配置区内，不能先在命令行赋值后再运行脚本。三个阶段按 safeguard → inner → rank25 顺序运行。

```matlab
settings.study_case_ids = [2, 4];
settings.study_inner_cases = [2, 4];

settings.rank = 5;          % 原主协议保持R5
settings.study_rank = 25;   % 仅rank25阶段使用

settings.datasets = 10;
settings.starts = 10;
settings.max_iters = 1000;
settings.max_time = 600;
settings.kkt_tolerance = 1e-6;
settings.inner_iters = 500;
settings.inner_tolerance = 0.1;
settings.check_interval = 5;
settings.study_q_values = 5;
settings.study_noisy_levels = [3, 3];
```

保留已经运行 screen 的 `study_name`、`study_root`、seed、噪声分布、xi、归一化和其他求解器设置。默认示例里的60秒、seed35512、单阶段噪声不是用户已有600秒、seed1、[3,3]协议；不要覆盖自己的保存配置。

`study_selected_methods` 填写此前正式选择的完整 AHALS-Halpern 方法名，三个阶段保持一致；不能留空，基线由程序加入。本补充实验不重新筛选23种方法。

类别含义：
- C02：dense，pairwise collinearity=0.2，有噪声；
- C04：dense，pairwise collinearity=0.95，有噪声。

不需要再设置 manual 模式的 `collinearity=[0.2,0.95]`；study 的类别编号已决定这两类。

## 1. safeguard

```matlab
settings.study_stage = 'safeguard';
settings.action = 'new';
settings.study_case_ids = [2, 4];
settings.study_q_values = 5;
```

保存并运行：
```matlab
run_experiments
```

从同study的原始 `01_screen/C02_dense_low_noisy_R5`、`C04_dense_high_noisy_R5` 复用真实Y/U0和四个基线结果，新增所选Halpern带保护求解。每类10×10配对、q=5，KKT仍每步计算。

需有这两类完整的10×10 screen源结果；临时子集画图目录不能作为输入库。

输出：
```text
02_safeguard/q005/C02_dense_low_noisy_R5/
02_safeguard/q005/C04_dense_high_noisy_R5/
comparisons/guard_q005_vs_screen/C02_dense_low_noisy_R5/
comparisons/guard_q005_vs_screen/C04_dense_high_noisy_R5/
```

## 2. inner tolerance

完成上面的 safeguard 后，修改：

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
settings.study_case_ids = [2, 4];
settings.study_inner_cases = [2, 4];
settings.study_inner_tolerances = [1, 0.3, 0.1, 1e-2, 1e-4];
settings.study_inner_datasets = 5;
settings.study_inner_starts = 5;
```

保存并再次运行 `run_experiments`。

固定R5，只使用每类原screen的前5个instances、每个前5个初值。方法为AHALS、HER、所选Halpern；开启q=5保护。0.1档复用前一步guarded结果，其余档新算。全局 `inner_tolerance=0.1` 继续保留，扫描由专用网格字段控制。

输出在 `04_inner/delta_*/C02_dense_low_noisy_R5/`、`C04_dense_high_noisy_R5/`，汇总为 `04_inner/summary/` 的C02/C04灵敏性图和CSV。

## 3. R25

```matlab
settings.study_stage = 'rank25';
settings.action = 'new';
settings.study_case_ids = [2, 4];
settings.study_rank = 25;
settings.rank = 5;          % 不改原study的主rank
settings.inner_tolerance = 0.1;
```

保存并再次运行 `run_experiments`。

每类10×10配对，重新生成R25张量及200×25初始因子；同类各方法共享输入。每类先运行guard-on，再运行guard-off；off复用on的Y/U0及四个基线，只重新运行所选Halpern。

输出：
```text
05_rank25/on_q005/C02_dense_low_noisy_R25/
05_rank25/on_q005/C04_dense_high_noisy_R25/
05_rank25/off/C02_dense_low_noisy_R25/
05_rank25/off/C04_dense_high_noisy_R25/
comparisons/rank25_guard_on_off/C02_dense_low_noisy_R25/
comparisons/rank25_guard_on_off/C04_dense_high_noisy_R25/
```

两个类别都有噪声，均保留KKT时间tau、终点原目标分布和因子恢复分布。

## 规模与续跑

若选3个Halpern变体：
- safeguard：2个jobs，1400条记录；基线复用后新增600次求解；
- inner：10个jobs，1250条记录；0.1档复用后新增1000次求解；
- rank25：4个jobs，2800条记录；off基线复用后新增2000次求解。

这些是首次完成这些补充阶段时的计划数，已有兼容记录会继续复用。

同一阶段中断后保留配置，改 `settings.action='resume'`。只重新画已有结果时改 `'analyze'`。若只想预览计划，改 `'plan'`，不会启动求解器。

`study_case_ids=[2,4]`限定本次执行的类别。若同阶段过去已运行其他类，阶段总汇总仍会保留旧类别；两类各自的结果目录不受影响。

## 代码变更

- 根目录 `run_experiments.m`：只替换一行规划器调用，默认配置不变；
- 根目录 `r4u_study_plan.m`：支持rank25显式选择C01/C02，其他阶段和旧默认直接委托原规划器；
- 根目录 `install_noisy_dense_study.m`：保留用户本地配置的一次性安装及规划检查；
- 本说明文档。

原 `allatonce/r4a_study_plan.m`、求解器、数据生成器、source_signature函数、旧manifest和结果都不修改。新增规划器的文件摘要记录在扩展计划中；实际数值源码、原生求解器和输入的一致性仍由原校验执行。

开发环境未提供MATLAB/Octave。交付前做源码审查及MATLAB语法解析；规划等价断言由安装器在用户MATLAB中实际执行，不声称已在开发环境跑过论文求解器。

