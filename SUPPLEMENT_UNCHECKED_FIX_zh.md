# inner 与 R=25 补充实验：关闭 safeguard 的执行流程修复

## 1. 固定本轮实验设置

本轮 inner tolerance 灵敏性实验与 R=25 实验都关闭外层 safeguard：

```matlab
settings.study_inner_safeguard = false;
settings.study_rank25_safeguard = false;
```

`check_interval=5` 保留原协议，但在这两个阶段不触发窗口接受检查。正则化 KKT 停机仍在每个实际迭代点计算；AHALS/HER 内层更新、内层停止规则、N/E/R、BF/AF、目标函数与数据生成方式均不改变。

旧版规划器可能不知道 `study_inner_safeguard` 这个字段，因而即使入口配置写了 false，仍按旧模板构造开启检查的 inner 任务。先前的 19 文件 safeguard 补丁假定根目录的逐类规划/执行扩展已经更新，没有包含这两个根文件。因此本次把入口、规划器、执行器与配套检查作为完整的一组发布，避免保留不认识开关的旧文件。

是否发生了这一旧版本路径问题，不能仅凭用户配置或 PDF 确定；PDF 还可能来自此前保存的开启检查目录。但明确的 false 设置应被实际执行计划遵守，不能把配置错误归因于用户。

## 2. 本补丁修改的文件

全部改动都在仓库根目录：

| 文件 | 修改内容 |
|---|---|
| `run_experiments.m` | 默认运行 inner，两个补充阶段显式 false；参数仅赋值一次；规划后逐任务核验实际开关，旧规划器忽略 false 时在求解前报错 |
| `r4u_study_plan.m` | inner/rank25 缺省也为 false；构造 OFF 任务与独立输出目录；保留显式请求的历史 ON API |
| `r4u_run_study.m` | 执行前检查 settings 与实际计划是否一致，直接传入旧 ON 计划也不能绕过 OFF 要求 |
| `r4u_check_supplement_guards.m` | 检查默认/显式 OFF、10×10 规模、R25 单组任务，以及故意传入错误 ON 计划时提前拒绝 |
| `README.md` | 更新当前默认阶段与说明链接 |
| `SUPPLEMENT_UNCHECKED_FIX_zh.md` | 本说明 |

没有修改 `ncpd_algos/`、`revision/`、`allatonce/`、`requirements.m` 或 `r4u_run_class1.m`。因此仅应用本补丁不改变数值源码签名，也不需要重编译 MEX。它不安装或更改上一份数值补丁中的参考下降系数规则；这里只修复补充实验开关的传递与执行。

## 3. 安装

如果当前还在运行确认为 ON 的 inner 批次，先正常中断或等待当前批次完成，再更新根目录流程文件，不在执行中的同一脚本里热替换。

将补丁 `files/` 内的六个文件放到原仓库根目录，与 `requirements.m` 同级，覆盖对应旧文件。保留自己的旧入口配置备份。不要把文件放进 `allatonce/`，也不要覆盖上一份 safeguard 数值补丁来解决本次开关问题。

本补丁适用于已有六类 study、逐类方法选择和统一求解器的工程。当前入口会优先加入自身根目录；实际规划后还会核验每个任务。如果仍加载了忽略 false 的规划器，将在启动求解器前明确报告，而不继续计算 ON 任务。

## 4. 直接运行 inner

提供的 `run_experiments.m` 已按本轮完整配置整理：

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
settings.study_case_ids = [2, 4];
settings.study_inner_cases = [2, 4];
settings.study_inner_datasets = 10;
settings.study_inner_starts = 10;
settings.study_inner_tolerances = [0.3, 0.1, 1e-2, 1e-4];
settings.study_inner_safeguard = false;
settings.study_rank25_safeguard = false;
```

其余设置保持：维度200×200×200，R5主协议，seed=1，噪声阶段参数[3,3]、half-normal，xi=1e-30，外层最多1000步/600秒，共同KKT阈值1e-6，内层最多500次扫描，主协议inner_tolerance=0.1。

C02仍为 HFB-E-BF、HFB-R-AF、HFA-E-BF 和 AHALS；C04仍为 HA-R-AF、HFB-E-AF 和 HER。完整方法名在入口第3节保留。

原输入库仍为 `paper_revision_6classes_seed1_t600_noise3_3`。同一仓库中 `study_root=''` 即可；输入位于另一个目录时，只修改该路径，保持实际数据来源和 seed 等协议一致。

在仓库根目录执行：

```matlab
run_experiments
```

启动前应显示：

```text
[supplement policy] inner: safeguard=OFF, acceptance=always; 8 jobs, 0 guarded jobs.
```

后面的各任务均为 `10x10 pairs`、`guard=0`。每类100个配对，C02四方法、C04三方法、四阈值，共2800条结果记录。0.1档只在通过原有源码、协议和输入一致性检查后复用 unchecked screen 的700条结果；此时其余阈值共2100次新求解。2026-12-07的复用修复增加了一条处理路径：若旧screen与当前数值源码签名不同，0.1档也读取原screen的实际张量和初值重新求解，最多需要2800次新求解。不会复制不兼容的旧目标值、时间或迭代轨迹。数据不完整、来源不一致以及目标目录混有不兼容结果时仍会报错。具体见 `INNER_REUSE_SOURCE_FIX_zh.md`。

inner结果目录：

```text
allatonce/results/selected/noisy_dense_methods_v1/04_inner_off/
```

原 `04_inner/` 中的 ON 结果保留，不能把它们改标题或改manifest后当作 OFF 数据。新图标题应为 `H unchecked`。若实际已存在正确的 OFF 结果，只需分析相应目录，不因为打开了旧 ON 图就重跑。

## 5. 再运行 R=25

完成 inner 后，只把阶段改为：

```matlab
settings.study_stage = 'rank25';
```

保持 `study_rank25_safeguard=false` 和 `study_rank=25`。主协议的 `settings.rank=5` 保留，避免改变原 screen 协议。R25会创建新的张量，每类10×10配对，C02四方法、C04三方法，共700次求解；只有 OFF 任务，不再先运行一组 ON。

启动前应显示：

```text
[supplement policy] rank25: safeguard=OFF, acceptance=always; 2 jobs, 0 guarded jobs.
```

R25结果目录：

```text
allatonce/results/selected/noisy_dense_methods_v1/05_rank25_off/
```

## 6. 计划、续跑与核验

`settings.action='plan'` 只打印计划，不运行求解器；同一OFF配置的中断任务用 `'resume'`；重新分析用 `'analyze'`。在入口文件内修改这些字段，不能只在命令行修改settings后再运行会重新初始化settings的脚本。

本次保留已有的数值源码、驱动、数据来源与配置一致性检查。root-only补丁不会使已经因其他数值源码改动而不兼容的旧结果重新兼容，也不会把旧 ON 任务切换成 OFF 后原地续算。

代码已进行静态解析；发布环境没有MATLAB/Octave，未声称已执行MATLAB求解器。`run_checks=true` 会在作者的MATLAB中执行对应小型检查。
