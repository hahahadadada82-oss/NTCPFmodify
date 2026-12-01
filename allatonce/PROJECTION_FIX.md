# 原始候选点与非负投影：接口修复说明

## 外层算法

令 x 包含全部因子矩阵的元素。每步仍然是：

1. 原生 GN/L-BFGS-B 从上一个实际迭代点出发，完成一次接受的整体更新。
2. 使用已有 `halpernstep` 计算 HA/HFA/HFB 系数；N/E/R 与 BF/AF 仍按原定义参与系数计算。
3. 将加速候选点投影到非负集合，得到下一实际迭代点。
4. 在实际点更新/复用目标值与梯度，计算共同 KKT 停机指标，并更新原生求解器继续迭代所需的状态。

`check=0` 时不增加目标函数下降比较、回溯或加速接受条件。
原生求解器自身的线搜索/信赖域过程用于定义其基础更新。

原有 `halpernstep` 已经使用 `W=max(0,native_base)`，最终更新仍为：

```matlab
xnext = max(0, W + beta*(anchor-W));
```

因此，在这段代码之前要求原始候选点的每个分量严格非负是不恰当的。
修复版允许有限、实数的原始候选点进入投影；初始锚点和已接受的实际迭代点仍须非负。

## 修改的文件

- `r4a_transform.m`：修正投影前置条件；历史基点使用投影后的点；非有限输入保留明确诊断。
- `r4a_run_lbfgsb.m`：基线也执行最终投影；缓存、目标值、梯度及 KKT 对应最终实际点；记录原始基点的最小值及负分量数量。
- `r4a_run_gn.m`：基线最终投影及历史基点采用相同语义。
- `r4a_check_core.m`：增加 38 种配置下的带负分量候选点检查，以及 NaN/Inf 和错误实际迭代点检查。
- `r4a_restart_class1_after_fix.m`：从旧批次配置及已保存输入开启新版本实验。
- `VALIDATION.md`：记录复现、验证及其范围。

这里不增加中间投影基点的目标函数评估。只有最终实际点与原生缓存点不同时，才评估实际点。
`history.base_F` 是原始 native proposal 的目标值；实际点上的 trace/KKT/终点指标继续使用实际目标值。
现有 C 网关会识别返回点的变化，并用实际点/梯度构造曲率对。
无需重编译 MEX。

## 安装与检查

将修复包中的 `allatonce` 文件夹合并到仓库根目录，然后在 MATLAB 中运行：

```matlab
repo = 'E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130';
cd(repo);
addpath(fullfile(repo,'revision'),'-begin');
addpath(fullfile(repo,'allatonce'),'-begin');

clear r4a_setup r4a_transform r4a_run_lbfgsb r4a_run_gn r4a_check_core r4a_check
rehash
r4a_setup();

checks = r4a_check();
assert(checks.passed);
```

## 使用同一批输入重跑

代码修改后必须使用新的结果目录，以便同一组图中的结果对应相同的实现版本。
不要修改旧 manifest 的签名或关闭版本检查。

如果失败批次显式设置了 `cfg.output_dir`：

```matlab
old_dir = cfg.output_dir;
[outdir,cfg] = r4a_restart_class1_after_fix(old_dir);
```

也可以显式传入出错批次的结果目录：

```matlab
old_dir = '填写出错批次的实际结果目录，该目录中有 manifest.mat';
[outdir,cfg] = r4a_restart_class1_after_fix(old_dir);
```

该函数读取旧配置，保留方法、时间预算、种子、instance/初值数量等设置，
建立新的并列目录，复制已有 `instances` 与 `initials`，重新运行各求解器。
旧实验和旧结果保留。新批次打印实际输出目录，便于之后在同版本下正常续跑。

当前环境执行了 C 层边界舍入机制复现和 MATLAB 语法解析；完整 MATLAB 自检需要在实验机运行。
此次修复没有测量 Class 1 加速效果。
