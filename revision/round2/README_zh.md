# Reviewer 4：统一 KKT 停机、N/E/R 与两个独立实验阶段

使用 reviewer4-revision-20261130 分支。本轮重新定义了 gamma，并把所有方法的精度停机统一为逐外迭代 KKT 检查。旧的 paper_relative_changes_v1、旧 gamma 和新协议不能混用；新结果默认放在 revision/results/reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01/。

以下 MATLAB/MEX/Tensorlab 数值运行需要在作者的实验机器执行。准备环境中的源代码检查不等于已复现论文结果。

当前 `BCD_blkUpdt` 保留五参数调用兼容性和单输出，新增可选第六参数指定内层阈值，ridge 坐标公式保持。
内层采用文献 A-HALS 的相邻更新 Frobenius 范数比，默认 0.1，也可配置为 0.01 等有效值。
默认协议使用 `_ridgeAHALS_norm01` 目录，第二阶段也指向该目录；修改源码或阈值后另建新结果目录。
之前内核版本的结果保留在原目录，不能与当前版本混写或合并；不要修改旧 `manifest` 或
`source_signature` 强行续写。

## 1. 路径、外部依赖与检查

先把 MATLAB 当前目录切到这份仓库根目录。环境和 addpath 已汇总到根目录的 `requirements.m`。先打开该文件；若自动检测不到外部工具包，在文件顶部填写 `lbfgsb_root` 和 `tensorlab_root` 的实际位置。常规调用只需：

~~~matlab
run('requirements.m');
run('revision/round2/rr2_stage1_tau.m');
~~~

`requirements.m` 检查已有工具包与 MEX、配置项目和外部包路径；路径缺失时按脚本提示填写后重新运行。已经成功编译的 `lbfgsb_wrapper` 会复用，不因这次 MATLAB 文件更新而要求重编。第一阶段结束后先看图，再手工选方法运行第二阶段，详见第 5 节。

首次配置时，可在正式批次前单独运行小问题检查：

~~~matlab
r4_preflight(true); % 汇总核心、gamma、缓存、KKT、profile与外部基线检查
~~~

这些是正确性检查，不是性能结果。若 MATLAB path 中仍有聊天附件旧辅助包，先移除，避免同名函数遮蔽当前仓库。

### 可选：手工路径设置参考

正常使用 `requirements.m` 时不需要逐条执行下列 addpath；保留供定位路径问题时使用。

~~~matlab
repo = pwd;
addpath(fullfile(repo,'revision'));
r4_setup();   % 自动加入 ncpd_algos、utils、revision/shared、baselines、round2 等

% 改为两个外部工具包的实际安装位置：
lbfgsb_root = 'E:\your_path\L-BFGS-B-C-master';
tensorlab_root = 'E:\your_path\tensorlab';
addpath(fullfile(lbfgsb_root,'Matlab'));
addpath(genpath(tensorlab_root));

which HalpernBCD -all
which halpernstep -all
which lbfgsb_wrapper -all
which nlsb_gndl -all
which cpdgen -all
which mtkrprod -all
which mpcg -all
r4_dependencies(r4_method_ids(),true);
~~~

如果 `lbfgsb_wrapper` 已成功编译且 `exist('lbfgsb_wrapper','file')` 返回 3，无须重新编译。首次安装才需要 `mex -setup C` 和 `r4_build_lbfgsb(lbfgsb_root)`。Tensor Toolbox 与 Tensorlab 是不同的软件；GN 使用 Tensorlab 的 `nlsb_gndl`，不会再经过 `cpd_nls/cpd_core` 的自定义 Algorithm 分派。安装来源及接口说明见 [外部基线说明](../baselines/README.md)。

## 2. 所有方法共同的目标与停机条件

所有方法使用相同张量、秩、非负初始因子和正则化参数。求解、接受/回退判据及
KKT 停机统一针对原 LaTeX 中的全局目标：

\[
F_\xi(U)=f(U)+\frac{\xi}{2}\sum_n\|U^{(n)}\|_F^2
=\frac12\|Y-\operatorname{CP}(U)\|_F^2
 +\frac{\xi}{2}\sum_n\|U^{(n)}\|_F^2,\qquad U^{(n)}\ge0.
\]

AHALS 坐标分子补上 `-xi*V`，使固定其他列时的非负更新匹配 ridge 二次子问题。
删除强制零列复活，保留可行边界解；`xi=0` 时零曲率平坦列保留原值。有限次内层
循环仍是整个因子块的非精确求解。内核版本为 `ridge_ahals_norm_update_v1`，
内层停止规则为 `ahals_norm_update_ratio_v1`。公式与目标一致，并不自动
满足外层收敛定理的全部条件，本次不改写作者证明或自动启用理论认证。

评价终点拟合质量使用未正则化 `f_data=0.5*||Y-CP(U)||_F^2`；相对重构残差、
终点拟合分布及 objective-gap 质量副图同样使用 `f_data`。`F_xi` 另行保留为
求解目标记录，KKT 始终使用它的梯度。

令 x=pack(U)，统一计算

\[
\eta(x)=\frac{\|x-\max(0,x-\nabla F_\xi(x))\|_2}{\max(1,\|x\|_2)}.
\]

默认 **全部方法、全部类别使用 stop_tolerance=1e-6**。这是单位步长投影梯度映射的相对二范数，不是 L-BFGS-B 原生未归一化无穷范数 pgtol，也不是普通梯度范数。规则版本是 projected_kkt_relative_v1。

检查点是每个完整外层迭代实际采用的因子元组，包括未到周期保护检查点的 Halpern 迭代；初始点也检查，初始评估耗时计入时间。若一轮发生保护回退，就检查回退后实际采用的点。检测点与返回点一致。check_interval 只控制接受加速的保护检查，不控制 KKT 检查频率。

原论文的变化量条件不再作为正式精度停止条件。gtol/ftol/xtol 仅为旧接口兼容字段。外部引擎的正原生目标/步长容差设为零，由适配器执行共同 KKT 条件；精确停滞、线搜索失败等原生终止仍如实报告，不自动等于 KKT 达标。

主实验所有类别统一最多 1000 次外迭代。共同时间上限暂沿用上一版的 60 秒；它是继承设置，不是作者本次 10×10 参数要求新指定的值。这些是资源上限，不是收敛成功条件。单次操作可能越过时间上限，统计只将上限以内的在线记录计为达标，并另报超时量。

KKT 小表示一阶驻点精度，不能单独证明全局最优。最终仍报告直接重构残差、相对残差、因子恢复误差、正则化目标和重复实验分布。

## 3. 23 个执行配置与新的 N/E/R

~~~matlab
methods = r4_method_ids();
numel(methods)    % 23
~~~

构成为：4 个基线 AHALS/HER/L-BFGS-B/GN、1 个 HC 代表，以及 HA/HFA/HFB × N/E/R × BF/AF 的 18 个动态系数配置，共 23 个。HC 代表使用 ID：HC-N-BF。所有 Halpern 配置均显式写出 N/E/R，例如 HFA-N-BF、HFA-N-AF、HFA-E-BF、HFA-R-AF；N 不再省略。旧的省略 N 写法只保留为兼容输入和历史记录别名。

对每一因子块，记 W_k 为本轮 AHALS 输出，X_{k-1} 为上一轮实际采用的因子，W_{k-1} 为上一轮对应的 AHALS 输出：

\[
h_{k-1}=X_{k-1}-W_{k-1},\quad s_k=W_k-X_{k-1},\quad
\gamma_k=\frac{\|h_{k-1}\|_F}{\|h_{k-1}\|_F+\|s_k\|_F}.
\]

零分母取零。N/E/R 分别用 W_k、W_k+gamma*s_k、W_k-gamma*s_k 作为计算系数的参考量。实际 Halpern 组合的基点仍是原 AHALS 输出；不会把调整参考点偷偷替换为实际基点。版本记录为 previous_correction_budget_v1。

BF 使用上一轮算子输出作历史参考，并使用未再次投影的调整参考；AF 使用上一轮实际迭代点作历史参考，并将本轮调整参考投影到非负正交象限。R 的调整参考因是可行点的凸组合，额外投影可以不改变它，但历史选择仍可能不同。

**HC 的系数只依赖迭代编号，六个 HC 标签数学上同轨迹，因此正式批次只运行一次 HC-N-BF。**其余五个等价 HC 标签已从默认列表移除，不再重复计算。历史 ID 仍可用于识别旧记录或显式复现实验；不能把旧结果混入本轮 23 配置的 profile。

## 4. 第一阶段：全部配置的总 tau-plot

先做一个保持同规则的小规模试跑：

~~~matlab
pilot = struct('methods',{r4_method_ids()},'datasets',1,'starts',2, ...
    'max_time',2,'max_iters',20,'inner_iters',5,'stop_tolerance',1e-6);
pilot_dirs = rr2_run_synthetic('legacy-paper','smoke', ...
    fullfile(repo,'revision','results','kkt_ner_pilot'),1,pilot);
~~~

检查无接口/维度错误后，正式执行：

~~~matlab
run('revision/round2/rr2_stage1_tau.m');
~~~

脚本自动识别路径；若更换保存磁盘，只修改顶部 outroot。所有 19 个 Halpern 配置均为 halpern_safeguard=false，即 check=0：每轮采用加速点，不执行周期接受保护，但每步 KKT 停机和在线记录照常运行。HER 与外部基线保留各自的原生接受/重启机制。

正式 HER 适配器显式设置 `her_restart_objective='regularized'`，其重启比较也使用
`F_xi`；用于质量评价的未正则 `f_data` 不替换接受或重启判据。

正式配置保留原始数据尺度、xi=1e-30；按本次要求，每类生成 10 个独立 tensor instances，每个 instance 生成 10 个不同初值。内层 (inner_tolerance,inner_iters)=(0.1,500)，所有类别 max_iters=1000，stop_tolerance=kkt_target=1e-6。每类 10×10=100 个配对问题、100×23=2300 次方法运行；十类合计 1000 个配对问题、23000 次方法运行。

这里 `inner_tolerance=0.1` 表示本次明确采用的范数比条件。对单个因子块的一次
内层求解，`A^0` 是传入因子，`A^m` 是第 m 次完整内扫描后的因子：

\[
\|A^m-A^{m-1}\|_F\le0.1\|A^1-A^0\|_F.
\]

满足等号也停止；首轮更新为零时第一轮后即退出。若代码累计平方更新量，则比较
`eps <= 0.01*eps0`。这对应 Gillis–Glineur 论文 §3.2、式(3.2)及 Algorithm 3
中的动态条件，来源见 [当前内层规则与文献](../README.md#inner-ahals-stopping-rule)。
`inner_tolerance` 现在可以配置为 `[0,1]` 内的值；例如设为 `0.01` 时，平方量比较阈值为 `1e-4`。
设为 `0` 时，仅更新量恰为零才提前结束，否则继续到扫描上限；`1` 表示只做一次完整扫描。
配置值会传入 AHALS、HER 和 AHALS-H 的候选子问题求解，并写入结果，不改变外层 KKT 阈值。
正式默认 `inner_iters=500` 是本实验保留的固定
上限，没有照搬论文按计算成本设置的上限，不能据此声称完整复现论文算法。
外层逐步 KKT 检查、23 配置、N/E/R 规则、ridge 公式及主实验 `check=0` 保持。

同一个 (class, dataset, start) 下，所有方法收到完全相同的 Y 和 U0；初值在方法循环之外生成，各方法的随机执行顺序不会重新生成 U0。不同 start 使用不同初始化种子。60 秒沿用前轮共同时间上限，满足 KKT 可提前结束；实际耗时以日志为准。

主图的时间成本为

\[
t_{p,m}=\inf\{t:\eta_{p,m}(t)\le10^{-6}\text{ 且 }t\le T_{\max}\}.
\]

使用真实在线记录中的首次达标时间；未达标为 Inf。未完成任务不是算法失败，只有完整配对组进入正式总图。所有方法都失败的问题仍留在分母中。时间比为 t(p,m)/min_m t(p,m)，所以 tau=1 表示该方法达到共同 KKT 精度的时间是该问题上最快的；不是把目标函数或迭代次数定义为 1。

主要输出：

~~~text
reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01/
  main_index.mat
  main23/legacy_paper_paper/class_01/...class_10/
  total_tau_23_configurations/
    pooled_performance_profile.pdf
    pooled_performance_profile_N.pdf
    pooled_performance_profile_E.pdf
    pooled_performance_profile_R.pdf
    pooled_profile.mat
    pooled_time_to_target.csv
    pooled_absolute_quality.csv
    pooled_methods.csv
    pooled_protocol.csv
    pooled_stopping_protocol.csv
  objective_gap_tau_23_configurations/
    pooled_performance_profile.pdf
~~~

N/E/R 分面仅拆开显示，仍使用完整 23 配置的时间分母；不会重新计算各分面的最快时间。主 KKT 图使用 `F_xi` 的在线 KKT。`objective_gap_tau_23_configurations` 下的质量副图使用未正则化 `f_data`：同一张量及初始点的最好观测值为 b，目标为 b+gap_fraction*max(f0-b,1e-14)，其中 gap_fraction=1e-4。它不是全局最优性证书，首次达到该拟合阈值也不要求同时达到 KKT。

新质量副图保存 `gap_metric='unregularized_data_fit_half_squared_v1'`，不能与旧的
`F_xi` gap 文件混合。保留完整轨迹的旧批次可离线重新分析质量指标，但这不会把
旧内核运行转化成当前 ridge/范数比版本的实验结果。

每类还保存 kkt_profile.*、objective_gap_profile.*、quality_by_run.csv、quality_summary.csv 和两种首次达标时间表。最终独立校验的 KKT 不会回填到已计时轨迹中制造提前达标。

第一阶段到此结束，不自动挑选方法，不启动 median。

## 5. 第二阶段：作者看图后选择 median 方法

打开 [rr2_stage2_median.m](rr2_stage2_median.m)，填写：

~~~matlab
selected_methods = {'HFA-E-BF','HFB-R-AF','AHALS'}; % 仅为格式示例，按总图自行选择
selection_reason = '填写选择理由';
selection_name = 'manual_selection_01';
~~~

脚本中实际默认名单仍为空。方法数不限为三，也不自动增加任何基线。如果 stage 1 改了 outroot，同步修改 main_index_file，然后单独运行：

~~~matlab
run('revision/round2/rr2_stage2_median.m');
~~~

该阶段使用前六类的固定 dataset 1 与主实验保存的全部 10 个共同初值。选 m 个配置即 60*m 次运行。默认继承相同正 KKT 阈值、接受机制和资源上限，并保存真实因子历史，离线计算原 f/e gap、直接残差、KKT 和共享排列下的因子方向/权重误差。曲线仅覆盖实际观测区间，不将提前终止后的值补齐到时间末端；图表记录每个时间位置可用的样本数量。

记录大因子历史会增加开销，因此 median 运行时间不替换 stage 1 的速度排名。离线恢复误差计算耗时单独保存。结果在 <outroot>/median_selected/<selection_name>/。

只有另做固定预算诊断时，才显式选择：

~~~matlab
index = load(fullfile(repo,'revision','results','reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01','main_index.mat'));
fixed_dirs = rr2_run_median(index.main_dirs(1:6), selected_methods, ...
    fullfile(index.outroot,'median_fixed_budget_separate'),struct('fixed_budget',true));
~~~

这一选项对所有选中方法统一 stop_tolerance=0，只保留预算和数值异常终止，并写入独立协议标记。不要把它与默认 KKT median 混合。

## 6. 后续补充实验

主 stage 1/2 不自动运行以下实验。每项使用新目录，保留共同初值与统一 KKT 设置。

### 当前文献范数比内层停止规则

默认论文协议采用文献范数比 0.1（平方量阈值 0.01）和固定 500 次上限。
可在独立的新结果目录中进行内层阈值消融，例如设置 `inner_tolerance=0.01`
（平方量阈值 `1e-4`）；更严格的阈值可能增加内层扫描和耗时。
统一入口中对应字段为 `settings.inner_tolerance`，旧 runner 对应 `cfg.inner_tolerance`。
需要单独检验更高一阶精度时，采用下面的外层 KKT 实验；内层阈值与外层 KKT 阈值分开设置。

### 无噪声与更严格 KKT 精度

~~~matlab
accuracy = struct('methods',{selected_methods},'stop_tolerance',1e-8, ...
    'max_time',120,'max_iters',10000);
accuracy_dirs = rr2_run_synthetic('legacy-paper','noiseless', ...
    fullfile(repo,'revision','results','kkt_ner_accuracy'),[],accuracy);
~~~

显式覆盖 stop_tolerance 时，runner 默认同步 kkt_target。legacy-paper 保持 xi=1e-30；观测无噪声是生成参数 noise_levels=[0,0]，与 xi 无关。若研究 xi=0 或归一化数据，它是单独的目标/尺度实验，不能并入原主图。

`r4_config('accuracy')` 不再隐式将 `xi` 置零；无噪声和更严格精度组保留所选
profile 的正则系数。拟合误差可能不为零，应同时报告 `f_data` 质量和 `F_xi` 的 KKT。

### 周期保护机制实验

~~~matlab
guarded = struct('methods',{selected_methods},'halpern_safeguard',true, ...
    'check_interval',5,'stop_tolerance',1e-6);
guarded_dirs = rr2_run_synthetic('legacy-paper','paper', ...
    fullfile(repo,'revision','results','kkt_ner_guarded_q5'),1:2,guarded);
~~~

周期 q 只改变加速接受检查，每个完整外迭代仍计算 KKT。无检查主实验的记录不能当作有检查机制实验重放；r4_paired_ablation 的等 sweep 比较属于单独离线诊断，不用来代替主图计时。关于理论，仅引用论文实际证明的保护条件及子序列结论；重新定义 gamma 与数值停机不自动证明无保护全序列收敛。

### 真实数据

先准备含数值张量 Y 与元数据 dataset_name/preprocessing/objective_space 的 MAT 文件，再调用：

~~~matlab
observed = struct('methods',{selected_methods},'starts',20,'stop_tolerance',1e-6);
real_dir = rr2_run_observed('prepared_tensor.mat',rank_value,'legacy-paper', ...
    fullfile(repo,'revision','results','kkt_ner_observed'),observed);
~~~

COIL 预处理/分类分别由 rr2_prepare_coil20、rr2_classify_coil20 提供。神经数据、Enron 的原数据预处理不能由缺失的输入文件凭空复原；应使用论文对应预处理并完整记录来源、划分和目标空间。

## 7. 复用、计时与版本核对

逐块立即加速时，最后一块的 MTTKRP/Gram 缓存可用于当前目标与最后一块梯度。完整 KKT 还要取得其余梯度在最终点的值，不能拼接不同中间点的旧梯度。有效的最终点乘积可继续用于下一轮第一块；只有因子参数完全匹配才可复用。接近消减误差时直接重构残差，其开销必须计时。

接受判据、停机、日志共享同一点的目标/梯度结果；各外部适配器使用原生所需梯度构造 KKT，不为停机额外重复整个梯度。最终独立校验计入 validation_time，不改写在线首次达标时间。查看结果中的 work、details、stopping 和 CSV，不把标量目标调用次数直接等同于昂贵张量乘积次数。

manifest 保存方法列表、KKT 规则与阈值、gamma 规则、接受机制、数据参数和源码指纹。恢复运行只接受相同配置与同一源码；修改 solver/helper 后使用新目录。两个可编辑入口不进入数值源码指纹，但其实际配置和人工选择会保存。绝对结果路径写入索引后，不要随意移动目录。

论文的实验节需要同步更新：统一 KKT 定义和逐外迭代频率；新的 gamma 与 N/E/R 参考机制；HC 单一代表与去重说明；主 tau 的 KKT 目标与单独 objective-gap 副图；缓存复用和完整梯度成本；尚未完成的新图表保留待实验标记。
