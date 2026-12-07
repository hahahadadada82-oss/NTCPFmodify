# 完整参考下降判据与下一步配对实验

本轮统一使用 `safeguard_decrease_fraction = 1`。新的实验入口仍然是仓库根目录的 `run_experiments.m`，环境恢复仍由它自动调用 `requirements.m` 完成。

## 1. 本次改变的判据

记上一个检查点为 `Z`，从该检查点构造的参考点为 `B`，经过一个窗口后的加速候选为 `C`。`F` 是含 ridge 正则项的目标函数。接受条件现在是：

```text
F(Z) - F(C) >= F(Z) - F(B)
```

数值实现直接比较 `F(C) <= F(B)`，避免先减再加带来的消去误差。候选不满足条件时采用参考点；已有的参考有效性检查保留。AHALS 的参考仍是从上一个检查点出发的一次精确列扫描，不是 q 次基础算法迭代。

这个条件比历史的半参考下降条件更严格。在参考下降等原有假设成立时，它蕴含原来的充分下降条件，不需要因此删改原有证明结构。但它只比较目标值下降，不能单独证明加速在时间上更快，也不能证明 q 个加速步优于 q 个基础步。拒绝率可能上升，实际效率要由下面的配对实验判断。

AHALS 内层 ridge 更新、内层停机、N/E/R、BF/AF、参考扫描方式没有改变。所有实际迭代点仍计算同一正则化 KKT 指标。终点质量继续使用未正则化的原目标值，有噪声时另外报告因子恢复误差。

底层接口允许显式给出 `(0,1]` 内的历史系数，但本次 `safeguard_ablation` 阶段强制系数为 1。结果文件记录实际使用的系数，分析拒绝把没有该元数据的旧结果标为新判据结果。

## 2. 保留旧数据，使用独立的新代码目录

旧 screen 的张量、真实因子和初始因子继续使用。本次不重新生成它们，也不把旧源码计算的 solver 结果复制进新配对实验。

推荐保留旧代码目录供旧批次续跑，把新代码解压到一个独立目录。在新目录的 `run_experiments.m` 中，将 `settings.study_root` 指向旧仓库的 `allatonce/results/studies` 父目录，例如：

```matlab
settings.study_root = ...
    'E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130\allatonce\results\studies';
settings.study_name = 'paper_revision_6classes_seed1_t600_noise3_3';
```

`study_root` 后面由程序再拼接 `study_name/01_screen/C02...` 或 `C04...`，不要把 `study_name` 重复写进 `study_root`。如果新代码就在包含旧数据的同一仓库，`study_root=''` 仍可使用默认位置。

导入时校验数据类别、维度、秩、共线性定义、噪声、seed、正则项、实际初值及来源。缺少某个原始输入时程序报出具体路径，不会改 seed 或生成替代数据。两个分支使用相同的实际 Y、真实因子和 U0。

本阶段只调用 AHALS 的 Halpern 变体，因此不需要 Tensorlab、L-BFGS-B MEX 或 MinGW。轻量源码包可以独立运行本阶段；若要从该轻量包执行 GN/L-BFGS-B，仍须提供对应外部工具包。

## 3. 先运行 3×3 配对试验

当前 `run_experiments.m` 已配置好：

```matlab
settings.study_stage = 'safeguard_ablation';
settings.action = 'new';
settings.study_ablation_name = 'ref1_pilot';
settings.study_ablation_datasets = 3;
settings.study_ablation_starts = 3;
settings.study_case_ids = [2, 4];
settings.study_q_values = 10;
settings.safeguard_decrease_fraction = 1;
```

父实验的 `settings.datasets=10`、`settings.starts=10`、`settings.seed=1` 保持原值。试验规模由 `study_ablation_datasets/starts` 单独控制，取原输入库的前 3 个 instance 和每个 instance 的前 3 个初值。

程序从原逐类方法名单中明确选取以下五个 Halpern 配置；完整原名单不被修改：

| 类别 | 本阶段配置 |
|---|---|
| C02：低共线性、有噪声 | AHALS-HFB-E-BF、AHALS-HFB-R-AF、AHALS-HFA-E-BF |
| C04：高共线性、有噪声 | AHALS-HA-R-AF、AHALS-HFB-E-AF |

每种配置分别运行 `off` 和 `on(q=10, fraction=1)`，共 `3×3×5×2=90` 次求解。AHALS/HER 等独立基线继续在既有主实验中比较，本阶段不再重复求解它们。

共同设置：`dims=[200,200,200]`，`rank=5`，两阶段噪声参数 `[3,3]`，`xi=1e-30`，每次最多 `1000` 外层迭代、`600` 秒，KKT 阈值 `1e-6`，内层最多 `500` 扫描、阈值 `0.1`。

在 MATLAB 中把当前目录切换到新代码根目录，保存配置后运行：

```matlab
run_experiments
```

如只想先核对计划，把文件中的 `settings.action` 改为 `'plan'` 后运行；计划模式不会生成张量、运行求解器或编译。确认后改回 `'new'`。不要在命令行临时设置 `settings` 后再执行脚本，脚本会重新创建配置。

`settings.check_interval=5` 是保留的父协议值；这个新阶段的实际 on 周期只取 `settings.study_q_values`，因此默认只运行 q=10，不会偷偷补跑 q=5。

## 4. 再运行 10×10 正式实验

试验确认数据来源、接受条件和输出正确后，只改：

```matlab
settings.action = 'new';
settings.study_ablation_name = 'ref1_formal';
settings.study_ablation_datasets = 10;
settings.study_ablation_starts = 10;
```

其他设定保持一致，再运行 `run_experiments`。正式实验共 `10×10×5×2=1000` 次求解，输出到新目录。pilot 与 formal 分别保存，不拼接两次不同计时批次。先前的六类、23 个配置的完整 screen 不需要为了这一机制分析重跑。

如果研究问题确实需要比较 q=5 与 q=10，在开始这个批次前显式设置：

```matlab
settings.study_q_values = [5,10];
```

这样每种配置只计算一次 off，再计算两个 on，3×3 时共 135 次、10×10 时共 1500 次。不要把历史 `fraction=0.5` 的 q=5 与新的 `fraction=1` 的 q=10 直接解释为仅有周期不同的实验。给已启动的批次增加 q 或改变规模时使用新的 `study_ablation_name`。

计时批次使用同一台机器和相同 MATLAB 配置，避免同时运行另一个计算密集型实验。试验阶段用于验证流程；正式实验保留预先确定的数据和方法，不通过更换 seed 筛选有利结果。

## 5. 续跑与重新画图

同一代码、同一配置的中断批次，只改：

```matlab
settings.action = 'resume';
```

运行 `run_experiments`，程序跳过已有的兼容 solver 结果，补齐剩余结果，并刷新分析文件。重新分析而不运行算法则用：

```matlab
settings.action = 'analyze';
```

不需要手动删除 PDF/CSV；重新分析会覆盖相应派生文件，solver 原始结果保留。已有的旧判据批次不能使用新源码续跑；保留旧代码续跑旧批次，或新建独立的新判据批次。不得通过删除 manifest 或关闭源码签名检查绕过这个限制。

## 6. 输出位置与论文用表

默认根目录：

```text
allatonce/results/safeguard_ablation/
    noisy_dense_methods_v1/ref1_pilot/
```

正式实验最后一级为 `ref1_formal`。每类含 `off/`、`on_q010/` 以及 `comparisons/q010/`。根目录的 **`guard_ablation_summary.csv`** 是首先应该看的汇总，**`guard_ablation_by_run.csv`** 保留逐配对结果。

| 汇总字段 | 含义 |
|---|---|
| `check_interval`, `safeguard_decrease_fraction` | 本行实际周期与接受系数；本次系数必须为 1 |
| `pairs`, `planned_pairs`, `complete_pair_coverage` | 实际完整配对数、计划数及是否完整 |
| `on_success`, `off_success` | 在共同预算内达到同一 KKT 阈值的次数 |
| `both_success` | on/off 都达到 KKT 的配对数 |
| `time_ratio_median` | 共同达标配对中 `time_on/time_off` 的中位数；大于 1 表示 off 较快 |
| `on_f_data_median`, `off_f_data_median` | 全部有效配对终点的未正则化目标值中位数 |
| `on_factor_direction_error_median`, `off_factor_direction_error_median` | 因子方向恢复误差中位数 |
| `on_factor_weight_error_median`, `off_factor_weight_error_median` | 分量权重恢复误差中位数 |
| `on_completed_checks`, `on_rejected_checks`, `on_rejection_fraction` | 实际完成的保护检查、拒绝数及比例 |

共同达标配对为空时，时间比是 `NaN`，论文填“—”。不能把失败运行的时间一律替换为 600 秒再称为精确速度比。比较解质量时包括未达 KKT 但有合法预算内终点的运行，并结合已有终点分布查看尾部，不能只看共同成功的小子集。

正文建议只放一张五行的 on/off 表：类别/方法、on/off KKT 达标数、共同达标数、时间比、on/off 原目标值、on/off 因子恢复误差。拒绝率可加一列或放补充材料，完整分布仍在每个分支的原有分析中。

这张表回答的是“在这些测试问题上，关闭保护是否带来更好的效率，同时保持可比解质量”。收敛定理仍仅对应满足其假设的带保护算法；不能仅凭有限实验推广为 unchecked 的一般收敛保证，也不需要把低拒绝率当作实用效率的前提。

## 7. 检查范围

本次更新包含默认系数 1 / 显式 0.5 的判据测试、真实小型 AHALS 路径测试，以及关闭保护时系数不影响轨迹的测试；新阶段还有配对计划检查。`run_checks=true` 会在 MATLAB 启动正式求解前执行相应小检查。

发布环境完成了 MATLAB 源码静态解析和独立数值公式核验，没有 MATLAB/Octave，因此没有声称已在发布环境执行 MATLAB 求解器或正式实验。原生 MATLAB 检查应由上述统一入口在作者环境中执行。
