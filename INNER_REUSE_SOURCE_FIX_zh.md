# inner=0.1 旧screen源码版本不一致：复用输入后重新求解

## 本次报错的原因

`04_inner_off/delta_0p1/` 原来会调用 `r4a_reuse_study_runs` 复制原screen结果，因为主实验的inner tolerance也是0.1。此前安装的数值补丁改变了MATLAB源码签名，旧结果不能作为当前实现的求解结果直接复制。因此，仅删除 `selected/` 或改为 `action='new'`，原代码仍会在0.1档遇到同一检查。

本次只修改根目录的任务执行逻辑。对于关闭safeguard的默认inner tolerance任务：

- 旧screen与当前数值源码签名一致：继续原有严格复用流程，协议、输入、驱动和运行环境仍须通过检查。
- 旧screen与当前数值源码签名不同：不复制旧求解结果；调用原有驱动，读取同一批实际张量、真实因子和初值，重新运行所选方法。
- 缺少数据、输入不一致、损坏的来源记录或目标目录已有不兼容的复制结果：仍然报错，不会绕过检查或自动删除文件。

该分支不修改求解器、AHALS内层更新、KKT条件、safeguard算法、实验配置、张量或初值。R25仍按原有OFF计划生成R25数据。本次不改变其他阶段的结果复用策略。

## 文件放置

在现有合并补丁的基础上，将本ZIP中的以下文件直接放到仓库根目录，与 `run_experiments.m`、`requirements.m` 同级；已有同名文件时替换：

1. `r4u_run_study.m`：在实际复制旧结果前决定是否需要重新求解，并纠正任务数提示。
2. `r4u_inner_reuse_policy.m`：新增只读判定；保护目标目录免于混入旧结果。
3. `r4u_check_inner_reuse.m`：新增临时MAT文件检查，不运行数值求解器。
4. 本说明和更新后的 `SUPPLEMENT_UNCHECKED_FIX_zh.md`。

不要将这些根目录文件放入 `allatonce/`。压缩包不含 `run_experiments.m`，因此不会覆盖你手动设置的参数；也不含结果数据。本次不需要重编译MEX。

## 你已经删除selected结果，仅保留studies：这样重新运行

在 `run_experiments.m` 的用户配置区确认以下参数；每个字段保留一次赋值：

```matlab
settings.study_stage = 'inner';
settings.action = 'new';

settings.study_name = 'paper_revision_6classes_seed1_t600_noise3_3';
settings.study_root = '';
settings.study_selection_name = 'noisy_dense_methods_v1';
settings.study_case_ids = [2, 4];
settings.study_inner_cases = [2, 4];

settings.study_inner_datasets = 10;
settings.study_inner_starts = 10;
settings.study_inner_tolerances = [0.3, 0.1, 1e-2, 1e-4];
settings.study_inner_safeguard = false;
settings.study_rank25_safeguard = false;
```

保留原来的两类方法名单、200×200×200、seed=1、[3,3]噪声参数、600秒预算及其余配置。`study_root=''` 指向当前仓库内原来的 `allatonce/results/studies/`；不要删除该处的原screen数据。若数据已移至其他仓库，需要将 `study_root` 指向实际保存原study的studies父目录。

替换文件后，在仓库根目录的MATLAB命令窗口执行：

```matlab
clear r4u_run_study r4u_inner_reuse_policy
rehash
run_experiments
```

`auto_setup=true` 时仍由现有入口恢复环境。没有必要重新运行screen、safeguard或main来启动本次OFF inner实验。源screen的C02、C04应保存本次请求的10个instance及每个instance的10个实际初值；当前驱动从已完成的screen结果读取U0，故保留原 `runs/`，不要只留下图或CSV。

运行到0.1档遇到旧源码版本时，应该看到：

```text
[study reuse] Screen MATLAB sources differ from the current version. Importing the original tensors and initial factors only; no old solver results will be copied.
[study reuse] Recompute inner=0.1 ...
```

之后会打印所选方法的实际运行记录。C02每档400次，C04每档300次；四档合计2800条结果。若两个0.1来源都不兼容，删除selected后这2800条全部重新计算。输出仍为：

```text
allatonce/results/selected/noisy_dense_methods_v1/04_inner_off/
```

所有任务仍应显示 `guard=0` / `H unchecked`。`check_interval=5` 不会把检查重新打开。

本阶段完成后，运行R25只需把同一文件中的 `study_stage` 改为 `'rank25'`，`action` 保持 `'new'`，`study_rank25_safeguard=false` 保持不变。

## 后续中断时

如果在安装本补丁后中断运行，保留已生成的结果，把配置中的 `action` 改为 `'resume'`。配置和源码保持一致时，会跳过已完成的当前版本求解结果。对于0.1档，不兼容的旧screen结果仍只作为输入来源，不会在续跑时重新复制进来。

## 验证范围

已做MATLAB静态语法检查、根目录调用路径审查和源码文件差异检查。新增 `r4u_check_inner_reuse()` 使用临时MAT文件覆盖同版本复用、旧版本重新求解、空目录、续跑目录、部分复制结果、缺失来源信息等分支，不运行求解器。当前制作环境没有MATLAB，未在此环境执行MATLAB检查函数或正式数值实验。
