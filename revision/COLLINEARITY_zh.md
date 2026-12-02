# 合成张量：逐对余弦与原平均余弦的定义

## 1. 新实验的设置

在仓库根目录 `run_experiment.m` 的配置区设置：

```matlab
settings.action = 'new';
settings.factor_type = 'dense';
settings.dims = [200,200,200];
settings.rank = 5;
settings.collinearity_mode = 'pairwise';
settings.collinearity = 0.95;
settings.source_class_dir = '';
settings.new_output_dir = '';
```

然后运行整个文件。默认自动创建新目录。可以把 `collinearity` 写成
`[0.2,0.8,0.95,0.99]`，分别生成和运行不同目标值的批次；这些批次分别保存。
方法种类、instance 数、共享初值数、时间预算、KKT 阈值仍由同一配置区控制。
默认 1 个 instance、3 个初值、38 种方法；正式规模可将 datasets、starts 都设为 10。

也可以直接构造配置：

```matlab
cfg = r4a_class1_config('pilot');
cfg.cases.collinearity_mode = 'pairwise';
cfg.cases.collinearity = 0.95;
cfg.source_class_dir = '';
cfg.output_dir = fullfile(pwd,'allatonce','results','class1_pairwise_c095_new');
outdir = r4a_run_class1(cfg);
```

## 2. 精确定义与文献依据

对于每个真实因子矩阵的任意不同两列，要求

\[
\frac{(u_r^{(n)})^\top u_s^{(n)}}
{\|u_r^{(n)}\|_2\|u_s^{(n)}\|_2}=c,
\quad r\ne s,\quad n=1,2,3.
\]

这个条件对应 Acar、Dunlavy 和 Kolda，
*A Scalable Optimization Approach for Fitting Canonical Tensor Decompositions*，
Journal of Chemometrics 25 (2011), 67–86，§6.1、式 (20)：
[正式论文 PDF](https://www.sandia.gov/app/uploads/sites/143/2021/10/daniel-dunlavy-2011-AcDuKo11.pdf)。
这是一种有明确文献依据的逐对余弦条件，并非声称所有张量论文采用同一构造。

它不是 Pearson 中心化相关，不是所有列对的平均值，也不是 HER 实验中的 0.99 混合权重。
控制对象为加噪声之前的真实因子；对整个数据和因子的公共正缩放不改变余弦。

## 3. 如何同时保证非负与逐对余弦

先生成 \(Q\in\mathbb R_+^{I_n\times R}\)，使 \(Q^\top Q=I\)：
把行随机分配到 R 个非空组，每行只在对应组的一列填入正随机数，再归一化列。
随后令

\[
a=\sqrt{1-c},\quad d=\sqrt{1+(R-1)c},\quad
b=\frac{c}{d+a},\quad H=aI+b\mathbf1\mathbf1^\top,
\qquad U=QH.
\]

因为 \(2ab+Rb^2=c\)，有

\[
U^\top U=H^2=(1-c)I+c\mathbf1\mathbf1^\top.
\]

所以列范数为 1，每个非对角 Gram 元素都为 c；Q、H 均非负，U 也非负。
代码对每一对列实际计算余弦并检查最大误差。

这是对指定 Gram 矩阵的一种结构化非负实现。组内的行具有相同方向、不同幅度，
并非一般实数 CP 文献中随机因子的相同分布。论文应描述实际公式，而非宣称复现了
参考论文的整个随机采样方法。不能先用一般有正负号的 QR 构造，再取绝对值或投影；
这些操作通常会改变指定的列间余弦。

适用范围：每个维度不小于 R，R>1 时 `0<=c<1`。
c=0 对应非负正交列，因而会出现零元素；c>0 时该构造的因子为严格正。
c=1 会让所有列重合并使构造的 CP 张量退化，故逐对模式拒绝这一设置。
R=1 时没有列对，共线性记为不适用。

由上述 Gram 矩阵可直接算出列归一化因子的条件数：

\[
\kappa_2(U)=\sqrt{\frac{1+(R-1)c}{1-c}}.
\]

R=5、c=0.95 时约为 9.798；Gram 矩阵条件数为 96。
这不是完整 CP 优化问题 Hessian 的条件数，也不保证某种加速方法一定更快。

## 4. 数据生成检查与实际统计值

不需要重新编译 MEX，也不需要调用 GN/L-BFGS-B：

```matlab
addpath('revision');
r4_setup();
report = r4_check_generation();
assert(report.passed);
```

检查覆盖非负性、逐对误差、独立外积重构、数据归一化、随机种子复现、
现有噪声比例、旧模式兼容性，以及 c=0、接近 1、I_n=R 和秩 1 等边界。

读取已生成第一个实例的小型统计信息：

```matlab
S = load(fullfile(outdir,'instances','c01_d001.mat'),'generation');
disp(S.generation.collinearity_mode);
disp(array2table(S.generation.collinearity, ...
    'VariableNames',{'MeanCosine','MinCosine','MaxCosine'}, ...
    'RowNames',{'Mode1','Mode2','Mode3'}));
disp(S.generation.collinearity_max_abs_error);
disp(S.generation.factor_condition);
```

`collinearity` 保留原来的 3x3 布局；三个模式分别占一行。
逐对模式下均值、最小值、最大值都应接近指定 c。
新增标量诊断不保存额外完整张量；各模式的条件数针对列归一化后的因子计算。
稀疏因子不控制余弦；秩 1 和稀疏情形的目标误差保存为 NaN。

## 5. 原实验、输入复用与续跑

- `collinearity_mode='mean'` 显式选择之前的平均余弦生成器。
- 旧配置没有该字段时仍按 mean 解释，避免改写旧数据的含义。
- 新 `run_experiment.m` 和 `r4a_class1_config` 默认选择 pairwise。
- `run_allatonce_c020()` 无参数时继承新默认；传入旧配置或旧结果目录时保留其原来的模式。
- 原论文 `r4_config`/`rr2_config` 的 legacy 默认保留 mean。若要让原 23 方法流程也使用
  pairwise，在生成 cfg 后对每个 `cfg.cases(k).collinearity_mode='pairwise'`，并使用新目录。
- 平均余弦 0.95 的旧实例不能当作逐对余弦 0.95 的实例导入。模式也纳入输入兼容检查。
- 新定义需要生成新实例并重新运行相应实验；在同一批次中，各方法仍共享同一个 Y 和 U0。
- 更新共享生成器会改变已有的源码签名。旧批次用对应旧版本续跑；使用新代码时新建输出目录。
  已完成的旧结果可用 `action='analyze'` 分析，其图标题显示 mean。

此次修改针对数据生成与定义的传递，不更改求解器的更新、AHALS 内迭代、
Halpern 参数、目标函数、观测噪声公式或 KKT 停机规则。

## 6. 验证范围

开发环境没有 MATLAB/Octave。已用 MATLAB 语法解析器检查代码，并独立数值检查构造公式。
`r4_check_generation()` 提供 MATLAB 上的完整生成流程检查；正式批次前请运行一次。
