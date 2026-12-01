# 复用旧 instance 运行当前 median 实验

这个入口复用已有的 `Y.mat`、`X_true.mat` 和 `initialset.mat`，使用当前算法、
统一 KKT 停机准则重新计算所选方法，并生成原来的比较曲线和新增的精度曲线。
它独立于新版 τ 实验目录；选择哪些方法仍由作者决定。

## 1. 这三个文件分别是什么

以目录 `ncpd_algos/result_instances/highdim_c0.1_R5_noise` 为例：

| 文件 | 默认变量名 | 要求的内容 |
|---|---|---|
| `Y.mat` | `Y` | 一个有限实数观测张量；支持数值数组以及可转换为数值数组的 Tensor Toolbox 张量 |
| `X_true.mat` | `X_true` | 三个非负真实因子矩阵组成的 cell，行数与张量各模尺寸对应，列数相同 |
| `initialset.mat` | `initialset` | 多个初始点组成的 cell，每个 `initialset{i}` 为三个初始因子矩阵；也支持单个三因子 cell |

这里保存的是**一个张量配合多个初始点**。median 曲线汇总的是同一个张量在这些
初始点下得到的轨迹。尺寸、秩和可用初值数量从文件内容读取；目录名称只作为标签。

可以先在 MATLAB 中查看文件中的变量：

```matlab
repo = pwd; % 当前目录设为更新后的仓库根目录
instance_dir = fullfile(repo,'ncpd_algos','result_instances', ...
    'highdim_c0.1_R5_noise');

whos('-file',fullfile(instance_dir,'Y.mat'))
whos('-file',fullfile(instance_dir,'X_true.mat'))
whos('-file',fullfile(instance_dir,'initialset.mat'))
```

若旧数据位于另一个仓库副本，直接将 `instance_dir` 写成该目录的绝对路径。
无需把数据复制到新的实验目录。

## 2. 推荐调用：编辑示例脚本

在仓库根目录运行一次环境配置：

```matlab
run('requirements.m');
```

打开 [legacy_instance_median_example.m](legacy_instance_median_example.m)，填写：

- `instance_dir`：旧三个 MAT 文件所在的目录。
- `selected_methods`：自己看完 τ 图后决定使用的方法名单，名称保留 N/E/R。
- `outdir`：这次重新计算使用的新结果目录。
- `opts.start_indices`：使用哪些旧初始点。

方法名单默认留空，不会自动选择“前三名”，也不会自动增加基线。
例如 `HFA-N-BF`、`HFB-R-AF`、`HER` 都是可填写的名称；这只是语法示例，
不代表建议选择这三个方法。可用的完整默认名单由 `r4_method_ids()` 给出。

保存后执行：

```matlab
run('legacy_instance_median_example.m');
```

该脚本直接运行旧 instance 的 median 实验，不运行 τ 实验。

## 3. 直接调用函数

也可以在命令窗口使用以下流程。先把 `selected_methods` 填成自己的选择：

```matlab
repo = pwd;
run('requirements.m');

instance_dir = fullfile(repo,'ncpd_algos','result_instances', ...
    'highdim_c0.1_R5_noise');
selected_methods = {}; % 必须填写，例如 {'HFA-N-BF','HFB-R-AF','HER'}
outdir = fullfile(repo,'revision','results','legacy_instance_median', ...
    'highdim_c0.1_R5_noise','manual_selection_ridgeAHALS_norm01_01');

opts = struct();
opts.start_indices = [];       % 全部旧初值；1:10 表示前 10 个
opts.project_initials = true;  % 负初值统一取 max(U0,0)，并保存改动记录
opts.max_iters = 1000;
opts.max_time = 60;            % 每个方法、每个初始点的共同时间上限，单位秒
opts.inner_iters = 500;
opts.inner_tolerance = 0.1;    % 文献A-HALS范数比；平方实现使用0.01
opts.stop_tolerance = 1e-6;    % 每个实际外层点统一检查 KKT
opts.xi = 1e-30;               % 正则化系数；与实例中的观测噪声分开
opts.halpern_safeguard = false; % check=0，接受每步 Halpern 加速
opts.check_interval = 5;       % check=0 时不启用周期接受检查
opts.seed = 35512;             % 仅控制方法运行顺序，不重新生成初值
opts.case_id = 201;            % 此独立实验的记录编号，不推断论文中的类别
opts.resume = true;

[outdir,plots] = rr2_run_legacy_median( ...
    instance_dir,selected_methods,outdir,opts);
disp(plots.directory);
```

`start_indices=[]` 会使用文件中实际保存的全部初始点。如果有 20 个，就运行 20 次；
如希望与当前 τ 配置一样使用 10 个初始点，可设置 `1:10`。数量不足会报错，
不会补造初值或重复已有初值。索引顺序会保留，结果中记录其原始索引。

对于每个选中的初始点，所有方法使用同一个 `Y` 和同一组可行初始因子。
随机方法运行顺序不改变这种配对关系。

当前内层 `BCD_blkUpdt` 保留五参数、单输出结构和 ridge 坐标公式，允许真实零
边界解；`xi=0` 时零曲率平坦列保留。本次按作者要求采用文献 A-HALS 范数比：

\[
\|A^m-A^{m-1}\|_F\le0.1\|A^1-A^0\|_F.
\]

等号也停止，首轮零更新时第一轮后退出；平方实现比较阈值 `0.01`。来源为
Gillis–Glineur §3.2、Algorithm 3，见 [内层规则与文献](revision/README.md#inner-ahals-stopping-rule)。
版本为 `ridge_ahals_norm_update_v1`，停止规则为 `ahals_norm_update_ratio_v1`。
`inner_tolerance=0.1` 固定，其他值报错；`inner_iters=500` 保持固定上限，没有
照搬论文按计算成本设置的上限，不称为完整复现原论文算法。外层逐步 KKT、
当前 N/E/R 规则、ridge 公式和 `check=0` 保持。

求解、接受/回退及 KKT 针对 `F_xi=f_data+xi/2*sum||U||²`；评价解的拟合质量用
未正则化 `f_data`，另行记录 `F_xi`。公式匹配不自动构成外层收敛性认证。
更严格精度应另设外层 KKT 实验，不能用 `inner_tolerance=1e-4` 改内层停止规则。

### 变量名与默认名称不一致

导入器按显式变量名读取文件，不根据文件中的第一个变量猜测。例如 `Y.mat` 中
实际保存的变量名是 `Y_old`，可以补充：

```matlab
opts.variable_names = struct( ...
    'Y','Y_old', ...
    'X_true','X_true', ...
    'initialset','initialset');
```

这只改变读取哪个变量，三个文件名仍为 `Y.mat`、`X_true.mat`、`initialset.mat`。

## 4. 旧初始点和噪声怎么处理

旧示例使用过 `randn` 生成初始因子，因此旧 `initialset` 可能含负元素。
当前比较默认在方法循环之前统一计算：

\[
U_{0,\mathrm{used}}^{(n)}=\max\{U_{0,\mathrm{saved}}^{(n)},0\}.
\]

已有非负初始点的数值保持原样。发生投影时，保存所选原始因子、实际使用的因子、
原始索引及改动统计；所有方法收到同一个投影后的点。
若要求负初值也不能被改动，设置 `opts.project_initials=false`；遇到不可行初值
会明确报错。

观测 `Y` 保留原来的符号和尺度，不截断负值、不重新加噪声、不重新归一化。
非负约束施加在 CP 因子上。

三个文件本身不能确定旧生成器的噪声参数、分布或共线性参数。默认将这些元数据
标为未知，包括 `noise_levels=[NaN,NaN]` 和 `noise_distribution='unknown_legacy'`。
不要仅根据 `_noise` 后缀填入 `[3,3]`。已知原始设置时可通过相应选项显式提供；
只有明确声明为无噪声的实例才适用无噪声拟合成功统计。
`xi=1e-30` 是本次求解的正则化设置，不是观测噪声大小。

## 5. 结果与图在哪里

`outdir` 保存独立的实验 manifest、输入来源记录、所选初值与运行结果。
原始三个 MAT 文件不会被覆盖。运行结束后，`plots.directory` 给出图表的准确目录，
通常为：

```text
<outdir>/accuracy_plots/dataset_001/methods_<显式方法名单>/
```

现有绘图流程生成以下内容：

| 图或表 | 用途 |
|---|---|
| `*_comparison_gaps.pdf` | 原来的目标值差和因子误差差曲线，参考值为所选方法在该固定张量上的最好观测值 |
| `*_relative_fit_change.pdf` | 目标值相对变化曲线，用作原有诊断指标 |
| `*_recorded_kkt.pdf` | 实际在线 KKT 残差曲线 |
| `*_recorded_kkt_direct_validation.pdf` | 在真实保存点上离线复核的 KKT 曲线 |
| `*_recorded_factor_errors.pdf` | 使用共享排列匹配的因子方向误差和分量权重误差 |
| `*_absolute_trajectories.pdf` | 绝对拟合误差和相对重构残差随时间的中位数及四分位区间 |
| `*_final_data_fit.pdf` | 上方面板：全部完整配对终点的 `f_data` 分布；下方面板：仅有限、可行且达到共同正则 KKT 容差终点的条件分布 |
| `*_final_direct_kkt.pdf` | 终点相对重构残差和 KKT 残差的分布 |
| `*_final_factor_errors.pdf` | 终点因子恢复误差分布 |
| `absolute_quality_by_run.csv`，位于 `outdir` | 每次运行的未正则终点质量 `f_data`、`F_xi` 求解目标记录、KKT 残差、状态和时间等 |

记录型历史图同时包含迭代轴和时间轴。median 使用同一张量多个初始点的逐坐标
中位数和四分位区间；真实终止之后的轨迹不会延长，CSV 中记录每个坐标实际
参与统计的数量。启用因子历史保存会增加运行开销，因此这次诊断实验的时间
不会替换原 τ 实验的速度结果。

只想重画已完成的这批结果时，运行：

```matlab
plots = rr2_plot_accuracy(outdir,1,selected_methods);
disp(plots.directory);
```

这一步读取已有运行结果，不重新求解。

## 6. KKT τ 图是否能比较收敛点的目标值

主 KKT τ 图回答“谁更快达到共同的一阶稳定性精度”，不能单独判断哪个方法
达到的点目标函数值更低。在非凸问题中，多个不同点都可能满足相同的 KKT 容差。

objective-gap 质量副图使用同一个张量、同一个初始点下，本次参与比较的所有方法
在预算内实际到达过的最小未正则拟合值 \(f_{\mathrm{best}}\)，并设置目标：

\[
f_{\mathrm{target}}
=f_{\mathrm{best}}
+\texttt{gap\_fraction}\,(f_0-f_{\mathrm{best}}),
\qquad \texttt{gap\_fraction}=10^{-4}.
\]

实现中对极小的初始差距有数值保护；没有可辨别进展的问题不会被强行计为成功。
例如 \(f_0=100\)、\(f_{\mathrm{best}}=2\)，目标就是 \(2.0098\)。
这里使用 `f_data`，不是包含正则项的 `F_xi`。副图比较首次达到该目标所需的时间。
这个最好观测值不是已知全局最优值，
首次达到目标的点也不要求同时满足 KKT 容差。

要判断“收敛到的点谁的拟合质量更好”，需要同时看未正则终点 `f_data` 和针对
`F_xi` 的终点 KKT 残差：

```matlab
Q = readtable(fullfile(outdir,'absolute_quality_by_run.csv'));
Q.kkt_met = Q.finite & Q.feasible & isfinite(Q.kkt_relative) ...
    & Q.kkt_relative <= opts.stop_tolerance;
disp(Q(:,{'method','start','f_data','F_xi','kkt_relative', ...
    'kkt_met','budget_overrun','status'}));
```

`F_xi` 是包含正则化项的求解目标，`f_data` 是用于质量评价的半平方数据拟合残差。
对相同张量与相同初始点，先标明哪些运行达到 KKT 容差，再比较对应 `f_data`，同时报告成功数量和
预算耗尽的运行。若只统计部分达标运行的中位数，应说明各方法样本数量；不能把
不同达标子集当成相同配对样本。存在观测噪声时，拟合残差也不以必须达到零为目标。
`*_final_data_fit.pdf` 同时给出两种口径：上方面板分母为该方法全部完整配对运行数
N，包括预算或数值终止；下方面板分母为有限、可行且达到共同正则 KKT 容差的终点数
M。图例记录 KKT 达标 M/N，M=0 时不绘制条件曲线。下方面板对应你关心的“KKT
达标点的拟合质量”，但各方法的 M 可能不同，必须结合上方面板与 M/N 一起报告。
预算或数值终止点只有实际满足该 KKT 条件时才进入下方面板。

图目录中的 `final_direct_quality_by_run.csv` 另存 `F_xi`、`kkt_target` 和
`final_kkt_target_satisfied`，并保留终点有限性、可行性及状态。
`final_direct_quality_summary.csv` 的 `f_data` 表示全部终点，`f_data_kkt` 表示
KKT 达标子集；`distribution_scope`、`distribution_denominator` 和
`n_kkt_target_satisfied` 记录各自统计口径与分母。

## 7. 继续运行与来源记录

相同 `outdir` 下只允许在数据、选择、配置和实现均一致时继续未完成的运行。
更换方法名单、旧初值索引或数值参数时使用新的 `outdir`，例如 `manual_selection_ridgeAHALS_norm01_02`。
新增入口记录自己的文件哈希、三个输入文件的哈希和当前求解器源签名。
原 stage-one / stage-two 的签名检查保持原样。

当前旧 instance 示例使用 `manual_selection_ridgeAHALS_norm01_01` 新目录，记录 ridge 列更新
与文献范数比停止条件的组合版本。之前内核版本的运行保留在其原目录，不能与本次运行混写
或合并，也不能改旧 manifest 强行续写。旧 instance 的数据仍可复用；新增指标
来自本次真实保存的迭代点，旧算法曲线不会被改名作为当前结果。
