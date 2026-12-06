# 两类 noisy dense 补充实验：整理后的完整入口

本轮仅运行 C02（低共线性 0.2、有噪声）和 C04（高共线性 0.95、有噪声），顺序为 **safeguard → inner → rank25**。原 screen 已完成时不需要重跑；main 不是这三个阶段的前置依赖。

## 1. 一次更新，后续只改阶段

将本更新包解压到仓库根目录，覆盖同名文件，与 requirements.m 保持同级：

- run_experiments.m：已经整理好的完整入口，默认 stage=safeguard、action=new。
- r4u_study_plan.m、r4u_run_study.m、r4u_run_class1.m：上一版按类别选方法的适配文件，本包中的内容与上一版一致。

可以先备份本机旧的 run_experiments.m。此次直接使用包内完整文件，不再把若干配置段追加到旧配置后面。

MATLAB 命令窗口运行：

```matlab
cd('E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130');
run_experiments
```

auto_setup=true 会自动调用 requirements 恢复所需环境。该完整文件已经调用 r4u 适配入口，不需要再运行安装脚本。

## 2. 已整理的固定配置

| 项目 | 值 |
|---|---|
| 原 screen study | paper_revision_6classes_seed1_t600_noise3_3 |
| 本次结果选择名 | noisy_dense_methods_v1 |
| 类别 / inner 类别 | 都是 [2,4]，各只赋值一次 |
| C02 方法 | AHALS-HFB-E-BF、AHALS-HFB-R-AF、AHALS-HFA-E-BF、AHALS |
| C04 方法 | AHALS-HA-R-AF、AHALS-HFB-E-AF、HER |
| 尺寸 | 200×200×200 |
| 主协议秩 / 高秩阶段 | rank=5 / study_rank=25 |
| 噪声 | half-normal；加性、乘性阶段参数均为3 |
| 共享输入 | seed=1；主实验每类10个instance×10个初值 |
| 每次预算 | max_iters=1000；max_time=600秒 |
| 外层停机 | 正则化目标的KKT阈值1e-6，每个实际迭代点检查 |
| 主协议内层参数 | inner_iters=500；inner_tolerance=0.1 |
| 检查周期 | q=5 |
| 灵敏性参数 | [0.3,0.1,1e-2,1e-4]，4档；每类5×5配对 |

原 study_name、seed、噪声定义、预算等与父 screen 保持一致。study_include_hc=true 只保持原23方法screen协议；逐类补充实验仍严格使用4种/3种方法。

每个设置在用户配置区只保留一次。后续在文件中修改 stage/action，不是在命令行先改 settings 后再运行脚本。

## 3. 第一步：safeguard

默认已配置：

```matlab
settings.study_stage = 'safeguard';
settings.action = 'new';
```

保存文件后运行 run_experiments。

- 读取原 C02/C04 screen 保存的实际张量和初始因子。
- C02复用AHALS，新增3种Halpern的check-on运行；C04复用HER，新增2种Halpern的check-on运行。
- 两类均采用q=5，与原screen相同方法的check-off结果配对比较。
- 在原结果完整且通过配置/源码/环境一致性检查时，共700条记录、500次新增求解。

该阶段统计实际检查、拒绝/回退次数、耗时，以及on/off终点质量差异。是否能得出“回退很少”，应依据结果。

## 4. 第二步：inner tolerance

第一步完成后，只将文件顶部阶段改为：

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
```

保存，再运行 run_experiments。无需再改其余设置。

- 仅C02/C04，各保留自己的4种/3种名单。
- 使用原screen前5个instance、每个前5个初值；R5、q=5、check-on。
- 扫描[0.3,0.1,1e-2,1e-4]四档；0.1档复用第一步的safeguard结果。
- 共700条记录、525次新增求解。

全局inner_tolerance仍为0.1；扫描由study_inner_tolerances决定。本版保留用户最新的4档，没有另加1这一档。

如确实要将灵敏性实验扩大到每类10×10，只改study_inner_datasets和study_inner_starts为10；四档对应2800条记录、2100次新增求解。

## 5. 第三步：R=25

第二步完成后，只将阶段改为：

```matlab
settings.study_stage = 'rank25';
settings.action = 'new';
```

保存，再运行 run_experiments。保持rank=5和study_rank=25不变：前者记录父screen主协议，后者决定本阶段实际求解R25。

- 每类新生成R25张量，10个instance×10个初值。
- 每类先运行check-on，再运行check-off；on/off使用相同的实际张量和初值。
- C02的off复用AHALS，只重新运行3种Halpern；C04的off复用HER，只重新运行2种Halpern。
- 共1400条记录、1200次新增求解。

## 6. 输出位置与续跑

所有补充实验保存在：

```text
仓库/allatonce/results/selected/noisy_dense_methods_v1/
```

| 阶段 | 子目录 |
|---|---|
| safeguard | 02_safeguard/q005/C02_dense_low_noisy_R5/ 和 C04_dense_high_noisy_R5/ |
| safeguard配对对比 | comparisons/guard_q005_vs_screen/ |
| inner | 04_inner/delta_0p3/、delta_0p1/、delta_0p01/、delta_0p0001/，各自再分C02/C04 |
| R25 check-on | 05_rank25/on_q005/，各自再分C02/C04的R25目录 |
| R25 check-off | 05_rank25/off/，各自再分C02/C04的R25目录 |
| 阶段按类汇总 | 各阶段/by_case/C02/summary/、C04/summary/ |

τ图、终点原目标值分布、因子恢复分布按类别分别生成。C04没有单独选择AHALS，因此原paired_acceleration_summary.csv中相对AHALS的速度比可能为NaN/无配对；这不影响C04与HER的图形比较。

中断续跑：保持当前stage及其它参数，只改settings.action='resume'。只重新分析：保持当前stage，改为'analyze'。预览任务：改为'plan'，不运行求解器。

main是可选的结果整理阶段：在safeguard之后，将所选方法的screen check-off结果复用到03_main并重新分析；不新增求解。当前这三组补充实验可以直接跳过main。

## 本次修改与验证

本次只整理run_experiments.m的说明和用户配置区，并更新本说明。原配置区之后的执行函数保持一致，三个r4u文件、数值求解器、数据生成、KKT、safeguard、签名校验以及旧结果均未修改。

交付前核对每个配置字段只赋值一次，核对三阶段输入/复用关系，并做MATLAB静态语法检查。开发环境无MATLAB，未执行正式实验。
