# 论文实验的完整执行顺序

本流程的所有可编辑参数都在仓库根目录 `run_experiments.m`。每一步修改该文件顶部配置后，运行同一个文件。不要先在命令行修改 `settings` 再运行脚本：脚本会重新建立自己的配置。

## 本次采用的评价结果

- 所有问题：达到共同正则化 KKT 容差的时间性能图。
- 无噪声问题：最终**未正则化原目标值**分布。
- 有噪声问题：最终未正则化原目标值分布，另外给出真实因子恢复误差分布。
- 保护实验：实际完成检查数、拒绝/回退数、零回退运行比例、拒绝率分布、检查耗时，以及保护开/关的配对比较。

原目标值是 `f_data = 0.5*norm(Y-X(U),'fro')^2`，不含 ridge 项，也不减去本批最小值。因子恢复使用跨模态共享的分量匹配，分别报告归一化列方向误差和分量权重相对误差。求解、保护检查和 KKT 仍使用带 ridge 的目标。KKT 时间性能图描述达到规定一阶精度的效率；目标值与恢复分布用于比较结果质量。

有噪声恢复误差与原目标值使用**同一个预算内最后有效点**。新运行只多保留一份该点的因子，不保存所有因子历史，也不增加在线目标函数或梯度计算。无效或缺失恢复误差记为不可用，不用零替代。

## 0. 更新代码，恢复环境

完整更新本分支后，在 MATLAB R2024a 中执行：

```matlab
repo = 'E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130';
cd(repo);
requirements;
```

`requirements` 恢复项目和外部工具包路径，Windows 的 MinGW 默认位置是 `D:\mingw81`。有效的标准和连续接口 MEX 直接复用，只有缺失或构建记录不匹配时才编译。`run_experiments` 的 `auto_setup=true` 也会自动完成这些工作。

本次修改了结果记录源码。正式的新六类实验使用新的 `study_name`，不要在旧实验目录中混入新版本结果。既有结果不会被删除。以后只改阶段、手动选择的方法、画图参数或在内层灵敏性网格中增加取值，不需要编辑求解器源码。

## 1. 固定主协议并运行完整筛选

在配置区设置：

```matlab
settings.study_stage = 'screen';
settings.action = 'plan';             % 先查看任务数量；不生成数据、不运行算法
settings.study_name = 'paper_revision_6classes_v1';
settings.study_root = '';             % 默认的结果父目录即可
settings.study_case_ids = [];         % 六类全部；可用 [1 2] 分批执行

settings.dims = [200 200 200];
settings.rank = 5;
settings.datasets = 10;
settings.starts = 10;
settings.seed = 35512;
settings.zero_fraction = 0.8;
settings.xi = 1e-30;
settings.normalize_data = false;      % 若选择 true，必须从第一阶段起全程一致

settings.max_iters = 1000;
settings.max_time = 60;                % 每次求解的秒数上限，可在正式开始前统一修改
settings.kkt_tolerance = 1e-6;
settings.inner_tolerance = 0.1;
settings.inner_iters = 500;
settings.check_interval = 5;

settings.study_include_hc = true;
settings.study_selected_methods = {}; % 这一阶段不选获胜方法

settings.study_noisy_levels = [100*0.1^2/(1+0.1^2), 0];
settings.study_noise_distribution = 'gaussian';
settings.auto_setup = true;
settings.run_checks = true;
```

然后运行：

```matlab
run('run_experiments.m');
```

计划确认后，在同一文件中把 `settings.action` 改为 `'new'`，再次运行。实际计算只执行当前阶段，不会自动启动后续阶段。

默认六类为：

| 类别 | 因子结构 | 每对列余弦 | 噪声 |
|---|---|---:|---|
| C01 | dense | 0.2 | 无 |
| C02 | dense | 0.2 | 有 |
| C03 | dense | 0.95 | 无 |
| C04 | dense | 0.95 | 有 |
| C05 | sparse factors | 不控制 | 无 |
| C06 | sparse factors | 不控制 | 有 |

噪声参数明确使用现有生成器：第一个参数控制加性阶段，幅度为 `sqrt(ell/(100-ell))`；以上默认只有加性阶段，相对范数为 0.1。Gaussian 使用 `randn`，**不截断负观测**。若选择原来的非负半正态噪声，改为 `'half-normal'`，并在论文中准确写出分布；六类的有噪声配置统一采用这项选择。主协议开始后不要在同一个 `study_name` 下更换噪声模型。

Sparse 的 0.8 是因子元素置零概率，不是观测张量的固定零比例。无噪声/有噪声对应类别共享生成真实因子的随机流；各方法和后续阶段共享实际保存的同一个观测张量和初始化。每类100个配对问题，共600个；默认筛选23种配置：四个基线 AHALS/HER/GN/L-BFGS-B，18个 HA/HFA/HFB × N/E/R × BF/AF，另一个 HC 代表。GN 和 L-BFGS-B 仅作为独立基线。

完整筛选有13,800次求解，60秒上限的名义总和为230小时，不是实际耗时预测。可先用新的 `_pilot` study_name 做2×2小批检查，再建立正式10×10 study；不能在同一个 study_name 中从2×2改成10×10混合协议。

默认目录：

```text
allatonce/results/studies/paper_revision_6classes_v1/
    01_screen/
        C01_dense_low_clean_R5/
        C02_dense_low_noisy_R5/
        C03_dense_high_clean_R5/
        C04_dense_high_noisy_R5/
        C05_sparse_clean_R5/
        C06_sparse_noisy_R5/
```

每个类别重点看：

- `all_methods_kkt_profile.pdf`：KKT 达标时间的 tau 图。
- `all_methods_objective_distribution.pdf`：原目标值分布。
- `all_methods_factor_recovery_distribution.pdf`：只在有噪声类别生成。
- `endpoint_distribution_by_run.csv`：每次运行的原目标和需要的恢复指标。
- `endpoint_distribution_summary.csv`：有限值数量、不可用数量、中位数、四分位数等。
- `quality_summary.csv`：实际KKT达标率与时间等统计。

完整阶段的 `summary/` 目录还输出 `pooled_kkt_profile.pdf`、`pooled_kkt_profile.mat` 和 `pooled_kkt_profile_success.csv`，用于在同一个方法集合下汇总六类KKT表现。若一个阶段含多个q、内层阈值或保护模式，文件名会附对应配置后缀。tau图显示上限不能替代实际成功率；实际成功次数以表格为准。

## 2. 手动选择变体，然后运行保护实验

看完第一阶段的 tau 图后，由你在同一个配置文件中填写所选方法。例如：

```matlab
settings.study_selected_methods = { ...
    'AHALS-HFA-N-BF', ...
    'AHALS-HFB-E-BF', ...
    'AHALS-HA-R-AF'};
```

上面是完整名称的示例，不代表程序已经替你选定。后续阶段锁定这组选择，四个基线会自动加入。

运行实际带保护检查的六类实验：

```matlab
settings.study_stage = 'safeguard';
settings.action = 'new';
settings.study_case_ids = [];
settings.check_interval = 5;
settings.study_q_values = 5;
```

然后运行 `run('run_experiments.m')`。这一阶段自动启用保护，复用第一阶段的实际 Y/U0。默认q=5下，四个基线的完全相同运行结果也会复用，只新增所选 Halpern 变体的带保护求解。

如选3个变体，新增6×100×3=1,800次求解。结果放在 `02_safeguard/q005/<类别>/`。

### 怎样得到“回退很少”的证据

每类会自动输出：

- `safeguard_by_run.csv`：每次实际带保护运行的完成检查数、拒绝次数、检查耗时等。
- `safeguard_summary.csv`：按方法汇总。
- `safeguard_rejection_distribution.pdf`：每次运行的拒绝比例分布。

表中重点列：

| 列 | 含义 |
|---|---|
| `checked_runs` | 至少完成一次保护检查的运行数 |
| `no_completed_check_runs` | 没完成检查就终止的运行数，单独报告 |
| `zero_rejection_checked_fraction` | 已完成检查的运行中，零回退运行占比 |
| `completed_checks` | 实际完成的检查总数 |
| `rejected_checks` | 实际拒绝总数 |
| `pooled_rejection_fraction` | 总拒绝数 / 总完成检查数 |
| `run_rejection_median`、`run_rejection_p95`、`run_rejection_max` | 单次运行拒绝比例的分布和尾部 |
| `pooled_safeguard_time_fraction` | 总保护耗时 / 对应运行总耗时 |
| `known_reference_failures` | 参考步骤失败，单独统计 |

比例字段均为0到1的数；写百分数时乘100。不能用“没有执行检查”当成“检查全部通过”。也不能只看零回退运行比例而忽略少数运行反复回退。程序报告观测数据，不预设“很少”的结论。

所有类别的汇总表在 `02_safeguard/summary/all_cases_safeguard_summary.csv`，保留类别、方法和q标签。论文表格可以从这张表中选取：类别、方法、完成检查数、拒绝数、总拒绝率、零回退运行比例、单次拒绝率的95%分位数/最大值、保护耗时占比。

保护耗时已经包含构造参考点的耗时，不能再把 `reference_time` 加上一次。回退计数和数值系数 fallback 分开。即使回退次数为零，执行检查仍有成本。

如果只想重新导出已有保护统计，不需要重跑算法：

```matlab
settings.study_stage = 'safeguard';
settings.action = 'analyze';
run('run_experiments.m');
```

可选的检查间隔消融：将 `study_q_values` 改为 `[1 5 10 20]`，仍使用 `study_stage='safeguard'`。已有q=5兼容结果保留，缺少的任务另存到对应q目录。主协议的 `check_interval=5` 保持不变，确保其他阶段仍以q=5为主比较。

## 3. 生成选定方法的无检查主比较与保护开/关对照

```matlab
settings.study_stage = 'main';
settings.action = 'new';
settings.study_case_ids = [];
```

再次运行 `run('run_experiments.m')`。程序要求相应保护实验已完成，再将筛选阶段中所选方法和基线的**原始无检查运行结果**复用到 `03_main/<类别>/`，不重新执行这些相同的求解。

主比较图的方法集合变少，tau图的逐问题最快时间分母会按这个集合重新计算，因此其横坐标可能与23方法筛选图不同。这不是运行时间被修改。

保护开/关比较保存在：

```text
comparisons/guard_on_off/<类别>/
```

其中包括 `guard_comparison_by_run.csv`、`guard_comparison_summary.csv` 和时间比图。比较前核对实际 Y、真实因子和 U0 相同。时间比 `t_on/t_off` 只统计双方KKT达标的配对，其他成功/失败组合另外计数。

六类主比较继续采用前述原目标值/有噪声因子恢复图，不新增必须的clean tensor恢复图。保护版本和无检查版本有各自结果目录，不将无检查时间归到带保护的算法名下。

## 4. 按你的选择单独画 median 曲线

这一阶段只读取结果，不调用求解器，不再生成instance。

```matlab
settings.study_stage = 'median';
settings.action = 'analyze';
settings.study_median_source = 'main'; % 也支持 screen/safeguard/rank25_on/rank25_off
settings.study_median_case = 3;        % 选一个类别
settings.median_dataset = 1;           % 该类别的一个固定instance
settings.median_axis = 'time';
settings.study_median_methods = {};    % 默认四个基线+手动选定的变体
```

运行同一个入口。如需子集，在 `study_median_methods` 中填写完整名称。图形保留已有median定义：每种方法按预算内终点目标排序，选一个实际中位运行，并保留真实停止位置。它不代替主实验的全部终点分布。

## 5. 内层阈值灵敏性

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
settings.study_case_ids = [];
settings.study_inner_cases = [1 3 4 6];
settings.study_inner_datasets = 5;
settings.study_inner_starts = 5;
settings.study_inner_tolerances = [1 0.3 0.1 1e-2 1e-4];
```

运行同一入口。主协议中的 `inner_tolerance=0.1` 和 `inner_iters=500` 保持不变；程序为灵敏性网格中的每个阈值建立独立配置和目录，不修改主协议。

这个阶段比较AHALS、HER和所选Halpern变体，不重复执行不使用AHALS内层阈值的GN/L-BFGS-B。所有这些块算法在同一个灵敏性任务中使用同一阈值，保护固定为q=5，其他参数不变。数据和初始因子使用第一阶段保存的前5×5对子；默认0.1的相同结果从保护阶段复用。

目录：`04_inner/delta_<数值>/<类别>/`。阶段汇总在 `04_inner/summary/`，包含 `inner_sensitivity_summary.csv` 和每个所选类别的 `Cxx_inner_sensitivity.pdf`。图中比较阈值与KKT成功率、共同成功配对的时间、原目标中位数；每个任务仍保留原目标/有噪声恢复分布。只在成功子集上的时间表现不能单独代表可靠性，必须连同成功次数阅读。

该阈值是相对更新量阈值，不是子问题KKT精度：

`norm(U_new-U_old,'fro') <= delta*norm(U_first-U_initial,'fro')`。

代码内部比较平方量时使用 `delta^2`。本次没有改变AHALS内层更新公式。

## 6. 较高秩R=25补充实验

```matlab
settings.study_stage = 'rank25';
settings.action = 'new';
settings.study_case_ids = [];          % 自动取C3/C4/C5/C6
settings.rank = 5;                     % 主协议的rank保持5，不改这一项
settings.study_rank = 25;              % 补充实验通过这一项改为25
```

此阶段对高共线性dense、sparse factors的有/无噪声四组分别运行保护开/关，仍为每组10×10。真实因子、张量和初始化重新按25列生成，不读取rank5数据冒充高秩问题。同一rank25配置的off运行复用on保存的实际Y/U0和四个相同基线，只重新执行Halpern无检查运行。

目录：

```text
05_rank25/on_q005/<类别_R25>/
05_rank25/off/<类别_R25>/
comparisons/rank25_guard_on_off/<类别_R25>/
```

选3个变体时有4×100×(4+3+3)=4,000次新的求解。因子零概率保持0.8时，张量实际零比例会随rank改变；论文称为保持“因子稀疏度”的秩比较。

`05_rank25/summary/rank_comparison_summary.csv` 汇总对应的R25结果，以及已经完成的R5主比较和保护结果。原目标的绝对尺度可能随rank改变，所以主要在同一个rank和类别内比较各方法；跨rank的效率同时阅读共同KKT达标率和时间。

## 7. 续跑、重画和存储

- 中断后：保持同一 `study_name` 和协议，设置原来的 `study_stage`，将 `action='resume'`，运行同一文件。完整结果跳过，未完成部分继续。
- 分批类别：用 `study_case_ids=[1 2]` 等过滤；后续恢复 `[]` 时会补齐尚缺类别。
- 只重画：相同阶段设置 `action='analyze'`。
- 新噪声、尺寸、秩主协议、主预算、主内层阈值或源代码：使用新的 `study_name`。不要绕过源码签名检查来混合实现。
- `study_root` 是结果父目录，程序还会在其下追加 `study_name`。

筛选阶段为每个instance保存一次完整Y。保护、主比较和灵敏性等派生阶段保存经校验的轻量引用，避免为每个参数复制64MB张量。R25建立自己的数据存储。移动结果时请移动整个study目录；不要只复制一个派生目录后删除其引用的数据目录。保存的每次运行只含关键标量轨迹、初始/终端/预算内因子、保护诊断及复现参数，不含全部大张量历史。

## 8. 本次验证范围

开发环境没有MATLAB或Windows MEX运行时。提交前进行MATLAB语法解析和代码审查；新增的小型MATLAB检查已接入正式批次前的预检：

```matlab
r4a_check_study();
r4a_check_budget_endpoint();
r4a_check_protocol_analysis();
```

其中覆盖阶段配对/复用规则、预算端点一致性、无检查运行不计作零回退、计数分母、目标值/因子图、输入不匹配拒绝等。只有本机预检通过后才启动正式求解。没有将未执行的MATLAB检查或尚未运行的张量实验写成已通过或已有加速结论。
