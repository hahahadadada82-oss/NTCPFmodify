# 统一实验执行说明

六类论文实验、保护回退统计、内层灵敏性和R25补充的最新分阶段调用，见
[EXPERIMENT_SEQUENCE_zh.md](EXPERIMENT_SEQUENCE_zh.md)。本文件其余部分说明
`settings.study_stage='manual'` 时的原有自由配置入口；分阶段入口仍只修改同一个
`run_experiments.m`，不自动替作者选择方法。

**以后主要修改和运行仓库根目录的 `run_experiments.m`，文件名末尾有 s。** 原来的 `run_experiment.m` 只是兼容入口，会转到同一个文件，不再维护另一套参数。

这一个入口可以选择 AHALS、HER、GN、L-BFGS-B，以及以 AHALS、GN、L-BFGS-B 为基础的 Halpern 配置。先进行配对实验和 \(\tau\)-plot 分析，再由你手动指定方法画 median 曲线。

## 1. 重启 MATLAB 后怎么运行

第一次确认配置区中的这些路径：

```matlab
settings.auto_setup = true;
settings.mingw_root = 'D:\mingw81';
settings.lbfgsb_root = '';     % 可留空自动查找；也可填写 L-BFGS-B-C-master 的绝对路径
settings.tensorlab_root = '';  % 可留空自动查找；也可填写 tensorlab 的绝对路径
settings.run_checks = true;
```

然后在 MATLAB 中：

```matlab
repo = 'E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130';
cd(repo);
run('run_experiments.m');
```

也可以直接打开该文件，修改配置区后点击 Run。不要仅在命令窗口给 `settings` 赋值再运行脚本，因为脚本开头会重新建立自己的配置。

`auto_setup=true` 会自动调用 `requirements.m`，按本次选中的方法恢复环境。已有且有效的 MEX 会复用；需要构建接口时才调用编译流程。`D:\mingw81` 应包含 `bin\gcc.exe`。这一步不会下载外部工具包。

- 只选择 AHALS/HER：无需 Tensorlab、L-BFGS-B MEX 或 MinGW。
- 选择 GN：需要 Tensorlab。
- 选择 L-BFGS-B：需要 L-BFGS-B-C 及其连续迭代 MEX；Windows 环境使用已指定的 MinGW。
- Tensor Toolbox 与 Tensorlab 是两个不同工具包，前者不能代替 GN 所需的后者。

仍然可以单独运行 `requirements`；单独调用时，除非显式指定 `requirements_selected_bases`，默认准备四类求解器。通常直接运行统一入口即可。

想先确认参数、方法数和运行总数，可以设置：

```matlab
settings.action = 'plan';
```

这只打印配置，不生成张量、不运行求解器，也不编译。确认后改回 `'new'`。

## 2. 张量与实验规模

当前默认配置为：

```matlab
settings.action = 'new';
settings.run_name = 'my_experiment';
settings.dims = [200,200,200];
settings.rank = 5;
settings.factor_type = 'dense';
settings.collinearity_mode = 'pairwise';
settings.collinearity = 0.95;
settings.noise_levels = [0,0];
settings.noise_distribution = 'half-normal';
settings.xi = 1e-30;
settings.normalize_data = false;

settings.datasets = 1;
settings.starts = 3;
settings.max_iters = 1000;
settings.max_time = 60;
settings.kkt_tolerance = 1e-6;

settings.new_output_dir = '';  % 自动创建新的结果目录
settings.source_class_dir = '';
```

正式做每类 10 个 instance、每个 instance 10 个初值时，改为：

```matlab
settings.datasets = 10;
settings.starts = 10;
```

不同方法在同一个 instance 的同一次配对实验中使用完全相同的初值。打印顺序会随机打乱，但配对关系不变。

比较较低与较高共线性，可以写：

```matlab
settings.collinearity = [0.2,0.95];
```

程序会分开运行、分开保存两批结果。`pairwise` 表示每对不同因子列的余弦达到目标值；`mean` 是旧的平均余弦定义，两者不能只凭相同数字当成同一数据设置。稀疏因子和 rank=1 不控制列共线性，详见 [COLLINEARITY_zh.md](revision/COLLINEARITY_zh.md)。

`xi` 是目标函数的 ridge 系数；观测噪声由 `noise_levels` 决定。`[3,3]` 是两个噪声阶段的参数，不能解释为最终总噪声幅度恰好为 3%。

## 3. 到底运行 23、38、58 还是 61 种

保持以下组合设置：

```matlab
settings.method_mode = 'grid';
settings.modifications = {'N','E','R'};
settings.projections = {'BF','AF'};
```

然后按目标选一行：

| 对比范围 | 方法数 | `base_methods` | `standalone_methods` | `steps` |
| --- | --- | --- | --- | --- |
| 原论文式比较：AHALS 加速配置 + 四个基线 | **23** | `{'AHALS'}` | `{'HER','GN','L-BFGS-B'}` | `{'HC','HA','HFA','HFB'}` |
| 只研究两个新增求解器的加速 | **38** | `{'GN','L-BFGS-B'}` | `{}` | `{'HA','HFA','HFB'}` |
| 三种基础求解器全部比较，另加 HER；当前默认 | **58** | `{'AHALS','GN','L-BFGS-B'}` | `{'HER'}` | `{'HA','HFA','HFB'}` |
| 上述配置再加入每个基础求解器的 HC | **61** | `{'AHALS','GN','L-BFGS-B'}` | `{'HER'}` | `{'HC','HA','HFA','HFB'}` |

每个基础求解器有 \(3\times3\times2=18\) 个动态 Halpern 配置，再加其自身，共 19 个。HC 的等价配置只运行一个代表 `ENGINE-HC-N-BF`，不会重复跑六次。HER 是独立对比方法，不再套一层 Halpern。

如果只想指定少数方法：

```matlab
settings.method_mode = 'custom';
settings.custom_methods = { ...
    'AHALS', 'AHALS-HFB-N-BF', 'HER', ...
    'GN', 'GN-HFB-N-BF', ...
    'L-BFGS-B', 'L-BFGS-B-HFB-R-AF'};
```

方法名中的 N 不省略。缺少相应未加速基线时，程序会自动补入，并打印最终方法清单。

## 4. 打开 sliding-window 检查

默认已开启：

```matlab
settings.halpern_safeguard = true;
settings.check_interval = 5;
settings.window_reference = 'certified_pg';
```

`check_interval=5` 控制正常运行时每五个外层点进行一次接受检查；`1` 表示每步检查。**所有方法的正则化 KKT 停机判断仍在每个实际点执行。**

不同基础求解器保留各自的算法结构：

- **AHALS 加速：** 每个因子块先进行原有 AHALS 更新，再做该块的 Halpern 步。参考点仍由上一检查点出发，对每个因子的每列进行一次精确 ridge 列更新，记录为 `exact_column_scan`。
- **GN/L-BFGS-B 加速：** 将全部变量的一次原生接受步作为 \(T\)，随后进行全变量 Halpern 步。参考点必须通过 `certified_pg` 的下降证书；原生参考步不满足时，使用带回溯的投影梯度参考点。

若原生 GN/L-BFGS-B 在未达到共同 KKT 时无法继续，带保护的加速方法会先采用已认证参考点完成检查点；必要时从上一检查点重新构造 PG 参考点。随后永久改为逐步认证的 PG 检查点，继续使用剩余的共同预算。第一个恢复检查点距离其源检查点不超过 \(q\) 个实际更新。

这部分时间与计算量全部计入实验，并记录为 `native_recovery`、`pg_recovery`。恢复步与原生 GN/L-BFGS-B 步分别计数，原生退出原因保存在 `native_exit_reason`。

时间、迭代及内部调用预算耗尽不会触发恢复；无法在浮点精度下确认下降等情况会报告相应失败状态，不会当成 KKT 成功。新开启保护的实验不能使用旧的 `window_reference='native'`；该名称仅保留用于历史结果解释或无检查配置中的非活动字段。

若要做无检查消融实验，可显式设置：

```matlab
settings.halpern_safeguard = false;
```

不要把 \(q\) 设为零。无检查结果不对应检查点收敛定理。

## 5. AHALS 的正则化子问题与指标

`BCD_blkUpdt` 的 ridge 列更新公式保持不变，内层停止阈值现在由配置传入。当前更新与 LaTeX 中的子问题一致：

\[
\min_{A\ge0}\ \frac12\|M-AG^\top\|_F^2+\frac{\xi}{2}\|A\|_F^2.
\]

其列更新的分母是 \(H_{rr}+\xi\)，增量分子中包含 \(-\xi A_{:r}\)，因此求得该列的非负 ridge 最小值。对每次因子子问题求解，内层停止条件为

\[
\|A^{(\ell)}-A^{(\ell-1)}\|_F
\le\delta\|A^{(1)}-A^{(0)}\|_F,
\qquad \delta=\texttt{settings.inner\_tolerance}.
\]

默认 `delta=0.1`，默认扫描上限为 500。要改为更严格的范数比例 `0.01`，只需在 `run_experiments.m` 配置区写：

```matlab
settings.inner_tolerance = 0.01;
settings.inner_iters = 500;
```

内核累计的是平方变化量，会自动比较 `delta^2`：`0.01` 对应 `1e-4`。不要为了平方实现而把配置本身再改成 `1e-4`。参数会传入 AHALS、HER 和 AHALS-H 的内层，并保存实际使用值；不会改变 GN 的 `cg_tol`、L-BFGS-B 参数或外层 KKT 阈值。更小的比例可能增加内层扫描和耗时，达到扫描上限时仍会结束该次子问题求解。

允许 `0 <= delta <= 1`：`0` 只在更新量恰为零时提前结束，否则继续到上限；`1` 在第一次扫描后结束。首次扫描更新量为零时，对任意允许阈值都立即退出。旧的五参数 `BCD_blkUpdt` 调用仍默认使用 `0.1`；直接调用内核时可用第六参数指定比例。检查点参考仍只扫描一次，不受候选内层阈值影响。

源码更新或阈值改变后，使用 `settings.action='new'` 和新结果目录。原默认论文协议仍为 `0.1`；使用 `0.01` 的批次应按实际设置报告，不能与 `0.1` 的结果混写。

`r4a_check_block` 会调用已有的 `r4_check_regularized_ahals`，使用可明显区分正则项影响的非零 \(\xi\) 算例核查解析解、边界解、下降性和停止条件。这是待在实际 MATLAB 环境执行的正确性检查，不是性能实验结果。

优化、接受判断及 KKT 使用正则化目标 \(F_\xi\)；终点拟合质量使用不加正则项的数据拟合值 \(f\)。达到同一个 KKT 阈值说明近似一阶稳定性，不能单凭它认定全局最优。终点 \(f\) 分布可以比较观察到的解质量。

- `gap_fraction`：以本批最佳观测 \(f\) 为参考设置 objective-gap 目标。
- `recovery_threshold`：无噪声相对重构误差的分析阈值。
- 这两个设置都不替代共同 KKT 停机准则；最佳观测值也不是已证明的最优值。

## 6. 先看 τ 图，再单独选择 median

第一阶段自动生成：

| 文件 | 看什么 |
| --- | --- |
| `all_methods_kkt_profile.pdf` | 所有选中方法达到共同 KKT 阈值的时间性能图。 |
| `all_methods_objective_gap_profile.pdf` | 所有方法达到共同最佳观测拟合目标的时间性能图。 |
| `AHALS_*`、`GN_*`、`L_BFGS_B_*` profile | 各基础求解器及其加速方法的组内比较。 |
| `baseline_*profile.pdf` | 所选 AHALS、HER、GN、L-BFGS-B 基线方法之间的比较；HER 本身已有加速机制。 |
| `*_endpoint_distributions.pdf` | 各次运行的预算内终点拟合值和 KKT 分布。 |
| `quality_by_run.csv` / `quality_summary.csv` | 单次结果、成功比例和汇总质量。 |
| `paired_acceleration_summary.csv` | 加速方法与各自基线的配对成功和时间比。 |

\(\tau\) 的横轴是**时间比**，不是迭代次数。总图以同一配对试验中全部选中方法的最快成功时间为分母；组内图仅用该图显示的方法。应结合成功比例、终点质量以及恢复次数判断效果。若运行进入 PG 恢复阶段，最终表现也包含该阶段的贡献，解释加速效果时应同时报告。

看完以后，在同一个配置区手动填写：

```matlab
settings.action = 'median';
settings.existing_dir = 'E:\你的结果目录'; % 其中应有 manifest.mat
settings.median_methods = { ...
    'AHALS', 'AHALS-HFB-N-BF', ...
    'GN', 'GN-HFB-N-BF', ...
    'L-BFGS-B', 'L-BFGS-B-HFB-R-AF'};
settings.median_dataset = 1;
settings.median_axis = 'both';          % 'time' / 'iteration' / 'both'
settings.median_output_dir = '';        % 自动放入该批结果的 median 子目录
```

再次运行 `run_experiments.m`。这里读取第一阶段已保存的标量轨迹，不重新运行求解器、不编译 MEX，也不会自动选“最好的三个”方法。

每个方法根据该 instance 各初值的**预算内终点未正则化拟合值**排序，选择中位位置对应的一条真实运行轨迹。偶数个初值时，从中间两条中选初值编号较小的一条，不把两条曲线平均。无有效终点的运行按 \(\mathrm{Inf}\) 排序并保留在统计中；任一中位位置无效时，该方法不生成代表曲线，并明确记录。

每个 PDF 有三个面板：未正则化拟合值、相对重构误差、在线正则化 KKT。曲线只画到实际保存的预算内终止点，不延长到未运行的时间或迭代次数。输出包含 `median_time.pdf`、`median_iteration.pdf`（依所选横轴）、`median_curves.mat`、`selected_runs.csv`、`all_starts_endpoints.csv` 和 `endpoint_summary.csv`。这与逐时刻对不同运行取点态中位数是不同的图。第一阶段没有保存完整因子轨迹，若还需要随迭代变化的因子恢复误差，应另做选定方法的诊断实验。

## 7. 续跑、重分析和数据复用

续跑同一批：

```matlab
settings.action = 'resume';
settings.existing_dir = 'E:\你的结果目录';
```

只重分析：

```matlab
settings.action = 'analyze';
settings.existing_dir = 'E:\你的结果目录';
```

这两种操作使用保存的实验配置，不把配置区中的新张量或新算法参数混入旧批次。修改计算源码或实验设置后应使用新的结果目录；不要修改保存的源码签名强行续跑。

`source_class_dir` 可在新实验中复用参数匹配的旧批次中的张量和初值，要求有兼容的 `manifest.mat`、`instances`、`runs`。它不接受仅有 `Y.mat`、`X_true.mat`、`initialset.mat` 的独立文件夹，也不会直接复用旧运行时间。

每个张量只保存一次。筛选阶段按次保存关键标量轨迹、初始/最终因子、指标和诊断，不保存完整因子轨迹或重复的观测张量。
