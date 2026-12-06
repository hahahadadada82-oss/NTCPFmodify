# 两类 noisy dense 补充实验：显式关闭 inner 和 R25 的保护检查

本轮名单保持不变：C02用AHALS-HFB-E-BF、AHALS-HFB-R-AF、AHALS-HFA-E-BF、AHALS；C04用AHALS-HA-R-AF、AHALS-HFB-E-AF、HER。

## 1. 更新与设置

更新包中的文件放在仓库根目录，与requirements.m同级。包内run_experiments.m已设置为stage='inner'、action='new'，并包含：

```matlab
%% 6. 保护检查与分析
settings.check_interval = 5;
settings.study_q_values = 5;
settings.study_inner_safeguard = false;
settings.study_rank25_safeguard = false;
settings.gap_fraction = 1e-4;
settings.recovery_threshold = 1e-8;
```

前两个参数继续保留为5。它们控制检查周期，不能用来关闭检查，且保持原screen协议有助于严格复用旧结果。后两个布尔开关是本次新增的阶段设置，必须更新planner等文件后才生效。

| 设置 | 作用 |
|---|---|
| study_inner_safeguard=false | inner阶段所有阈值关闭外层保护检查 |
| study_inner_safeguard=true | 恢复原带检查的inner实验 |
| study_rank25_safeguard=false | R25只运行一次无检查版本，不先跑带检查版本 |
| study_rank25_safeguard=true | 恢复原R25 check-on/check-off成对实验 |
| study_stage='safeguard' | 仍运行带检查实验，不受上面两个开关影响 |
| run_checks=true | 启动前正确性/配置自检，不是迭代中的safeguard开关 |

未填写两个新开关的旧配置保留旧行为。显式false用于当前study_methods_by_case逐类完整名单流程。不要把check_interval改成0或Inf；配置仍要求它为正整数。

关闭的是我们方法的外层接受检查。每个实际迭代点的共同KKT停机检测保留，AHALS内层与HER原算法保持原实现。

## 2. 先运行无检查的 inner tolerance 实验

在run_experiments.m文件中保持：

```matlab
settings.study_stage = 'inner';
settings.action = 'new';
settings.study_case_ids = [2, 4];
settings.study_inner_cases = [2, 4];
settings.study_inner_datasets = 5;
settings.study_inner_starts = 5;
settings.study_inner_tolerances = [0.3, 0.1, 1e-2, 1e-4];
settings.study_inner_safeguard = false;
```

保存文件，在MATLAB命令窗口运行：

```matlab
cd('E:\tensor_ALS\tensor_ALS_code\code_for_review\NTCPFmodify-reviewer4-revision-20261130');
run_experiments
```

auto_setup=true会自动调用requirements恢复环境。设置要改在文件中；脚本开头会重建settings，因此不能先在命令窗口设置再运行脚本。

该阶段只使用原screen前5个instance、每个前5个初值，全部方法在同一对数据/初值上比较。0.1档保留，但改为复用原screen的无检查结果：

- C02复用原screen对应4种方法的0.1结果。
- C04复用原screen对应3种方法的0.1结果。
- 其余3档使用相同保存输入，重新运行无检查方法。
- 共700条结果记录、525次新增求解。

这里不再复用safeguard中的0.1结果，因为其检查策略不同。全局inner_tolerance仍为0.1，扫描值由study_inner_tolerances控制。inner只要求它使用的前5×5源配对完整，不要求源C04第9、10个instance完成。

## 3. 再运行无检查的 R=25 实验

inner完成后，只切换阶段并保持新开关：

```matlab
settings.study_stage = 'rank25';
settings.action = 'new';
settings.study_rank25_safeguard = false;
```

其余参数不变，保存后再次运行run_experiments。

该阶段每类生成新的R25张量与共享初值，10个instance×10个初值。C02四种方法运行400次，C04三种方法运行300次，共700次新求解；只运行无检查版本，没有check-on任务或对它的依赖。

两个秩字段继续保持：

```matlab
settings.rank = 5;        % 父screen主协议
settings.study_rank = 25; % 本阶段实际秩
```

## 4. 结果目录与续跑

父study和本次选择名不变：

```matlab
settings.study_name = 'paper_revision_6classes_seed1_t600_noise3_3';
settings.study_selection_name = 'noisy_dense_methods_v1';
```

新结果位于：

```text
allatonce/results/selected/noisy_dense_methods_v1/04_inner_off/
allatonce/results/selected/noisy_dense_methods_v1/05_rank25_off/
```

各目录再分C02/C04；inner还按delta分目录。新目录与原04_inner、05_rank25分开，避免把on/off混入同一份灵敏性统计，已有safeguard结果保留。

R25的rank_comparison_summary.csv使用可用的父screen R5无检查摘要，只保留本类选定方法，并与当前R25无检查摘要对照；不会自动加入R5带检查摘要。缺失的父screen摘要不会触发额外求解。

中断后保持同一阶段、参数和方法名单，把action改为'resume'。只分析用'analyze'；只预览计划用'plan'。

实际求解日志应包含：

```text
guard=0 q=5
Halpern acceptance: always (unchecked); KKT at every actual iterate.
```

guard=0表明外层检查关闭；q=5只是保留的配置值。无检查结果的safeguard统计显示0 actual guarded runs属于正常情况。

## 5. 结果解释

某一组R5、inner_tolerance=0.1实验中零回退，支持报告该设置下全部已执行检查通过。它不能直接证明其他inner_tolerance或R25也必然没有回退。

本次两个false设置明确选择无检查的数值实验。继续报告共同KKT成功率、预算内终点原目标值和有噪声情况下的因子恢复分布。原检查点收敛结论仍对应带保护的算法。

## 6. 修改与验证

修改根目录r4u_study_plan.m、r4u_run_study.m、run_experiments.m及本说明；新增根目录r4u_check_supplement_guards.m。原r4u_run_class1.m、AHALS/HER数值源码、生成器、KKT、原签名函数和旧结果未修改。

run_checks=true时会在正式求解前执行无求解器的配置检查：核对false是否成为always、方法/预算/输入配对、0.1复用源、R25仅一次运行、父R5协议和输出隔离。

开发环境完成静态MATLAB语法检查和代码审查，但没有MATLAB，未运行正式求解器。配置检查在用户MATLAB中执行。
