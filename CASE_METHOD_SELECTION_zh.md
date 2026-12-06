# 两类有噪声 dense 问题：固定各自完整方法名单

## 已确定的比较方法

| 类别 | 完整方法名单 |
|---|---|
| C02：低共线性0.2，有噪声 | AHALS-HFB-E-BF、AHALS-HFB-R-AF、AHALS-HFA-E-BF、AHALS |
| C04：高共线性0.95，有噪声 | AHALS-HA-R-AF、AHALS-HFB-E-AF、HER |

这份名单用于 safeguard、inner tolerance、rank25 三个补充阶段。C02严格4种，C04严格3种；不额外加入其他基线。两个类别分别绘制tau、终点目标值和因子恢复图。

## 一次性更新

把更新包中的根目录文件放到项目根目录，与现有 `run_experiments.m`、`requirements.m` 同级：

- `r4u_study_plan.m`
- `r4u_run_study.m`
- `r4u_run_class1.m`
- `install_noisy_dense_study.m`

保留你本机已配置的 `run_experiments.m`，在 MATLAB 仓库根目录运行：

```matlab
install_noisy_dense_study
```

安装器先做不运行求解器的规划检查，备份当前入口，只替换规划/执行调用。它可重复运行，保留原用户配置。不要把这些文件放到allatonce或revision中。

本次新增和修改都位于根目录。原AHALS/HER/其他求解器、生成器、停机准则、保护检查、原source_signature和旧manifest不变。根目录执行适配保留原数据/源码/原生引擎/预算/输入身份校验，取消“比较名单必须另含裸AHALS”的实验设计限制；新运行另记录执行适配文件的摘要。

## 用户配置区：一次填好方法名单

以下内容都写在现有 `run_experiments.m` 用户配置区，不是在命令行设置后再运行脚本：

```matlab
settings.study_case_ids = [2, 4];
settings.study_inner_cases = [2, 4];

settings.study_methods_by_case = struct();
settings.study_methods_by_case.C02 = { ...
    'AHALS-HFB-E-BF', ...
    'AHALS-HFB-R-AF', ...
    'AHALS-HFA-E-BF', ...
    'AHALS'};

settings.study_methods_by_case.C04 = { ...
    'AHALS-HA-R-AF', ...
    'AHALS-HFB-E-AF', ...
    'HER'};

settings.study_selection_name = 'noisy_dense_methods_v1';
settings.study_selected_methods = {}; % 逐类名单生效时，不再使用旧的全局H名单
```

使用同一套已经含C02/C04 screen输入的 `study_name`、`study_root`，保留其seed与噪声分布。新的方法选择另存为：

```text
仓库/allatonce/results/selected/noisy_dense_methods_v1/
```

新选择目录记录父study与逐类名单，继续精确引用父study的原screen Y/U0；不会把旧7方法批次的manifest改成4/3方法。若后续要更换名单，用新的 `study_selection_name`。原始23方法screen及旧补充实验结果继续保留。

## 共用参数

按当前原主协议保留：

```matlab
settings.dims = [200, 200, 200];
settings.rank = 5;                 % 原study主协议
settings.study_rank = 25;          % rank25专用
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

保留原seed、study_noise_distribution、xi与数据归一化设置。三个阶段自动按照各自政策设置guard；KKT始终每步计算。

## 1. safeguard

```matlab
settings.study_stage = 'safeguard';
settings.action = 'new';
```

保存文件后运行：

```matlab
run_experiments
```

每类10×10配对：

- C02：复用原screen的AHALS；重新运行3种H方法的q=5保护版本；
- C04：复用原screen的HER；重新运行2种H方法的q=5保护版本。

700条记录，新增500次求解。原screen的无保护H结果继续作为配对对照。

结果在新选择目录下：
```text
02_safeguard/q005/C02_dense_low_noisy_R5/
02_safeguard/q005/C04_dense_high_noisy_R5/
comparisons/guard_q005_vs_screen/C02_dense_low_noisy_R5/
comparisons/guard_q005_vs_screen/C04_dense_high_noisy_R5/
```

## 2. inner tolerance

完成safeguard后，在同一配置区改：

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
settings.study_inner_tolerances = [1, 0.3, 0.1, 1e-2, 1e-4];
settings.study_inner_datasets = 5;
settings.study_inner_starts = 5;
```

运行同一个 `run_experiments`。每类仍使用自己的4种/3种名单，前5个instances、每个前5个初值，R5、q=5保护。0.1档复用新选择目录下的safeguard结果。

共875条记录，新增700次求解。若将两个专用规模字段改为10，则是3500条记录、2800次新增求解。全局 `inner_tolerance=0.1` 不改，扫描用 `study_inner_tolerances`。

## 3. rank25

```matlab
settings.study_stage = 'rank25';
settings.action = 'new';
settings.study_rank = 25;
settings.rank = 5;
settings.inner_tolerance = 0.1;
```

运行同一个 `run_experiments`。每类10×10，重新生成R25数据；各方法仍精确按类使用4种/3种。每类先guard-on，再guard-off：

- C02：on跑4种，off复用AHALS、重新跑3种H；
- C04：on跑3种，off复用HER、重新跑2种H。

共1400条记录，新增1200次求解。C04的off真实读取on保存的U0，不需要补跑AHALS或伪造AHALS结果。

输出在：
```text
05_rank25/on_q005/C02_dense_low_noisy_R25/
05_rank25/on_q005/C04_dense_high_noisy_R25/
05_rank25/off/C02_dense_low_noisy_R25/
05_rank25/off/C04_dense_high_noisy_R25/
```

## 汇总和图的解释

每个类别内的tau分母只用该类实际选定的方法：

- C02以4种方法中最快者归一化；
- C04以3种方法中最快者归一化。

不同名单不会合并成一张跨类tau图，也不会把未选择的方法当失败。阶段汇总按类放到 `阶段/by_case/C02/summary/` 和C04对应目录，带类别标签的CSV在阶段 `summary/` 汇总。inner的C02/C04灵敏性PDF也复制到阶段 `summary/`。

C04的 `paired_acceleration_summary.csv` 原来定义的是H相对于裸AHALS的速度比；此次未选择AHALS，该项可为NaN/无配对，不能把它当作与HER的速度比。C04的三方法tau和终点分布可正常比较H与HER。

## 续跑与验证

中断后保持同一阶段、名单、选择名称及全部参数，改 `settings.action='resume'` 再运行。只重新分析改 `'analyze'`；只预览任务改 `'plan'`。

交付前进行了MATLAB静态语法检查和执行代码审查。当前开发环境没有MATLAB/Octave，未运行论文求解器。安装器在用户MATLAB中检查精确方法列表、C04不补AHALS、三阶段规模、源输入路径、基线复用、R5/R25协议，以及安装前后原计算源码签名保持不变。

