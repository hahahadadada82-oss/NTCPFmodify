# inner=0.1 使用主实验已有结果，不重复求解

主实验已完成的inner=0.1结果仍保存在原screen目录。本次补充实验只需要计算另外三档阈值。旧结果保持原来源，不复制成当前源码版本的新运行，不修改其源码签名。

## 安装

将本补丁的 `r4u_run_study.m` 放到仓库根目录，与 `run_experiments.m` 同级，替换现有同名文件。本次没有修改求解器、数值源码签名、AHALS内层、KKT、保护开关或显式驱动。已完成的0.3结果可以继续使用。

该文件在e39bce7f复用修复基础上，只改inner汇总范围：删除某档扫描值后，任务清单可以保留它的历史记录，但本次汇总不再读取这一档的部分结果。

## 配置与续跑

若程序仍在重复计算0.1，可以先Ctrl+C停止，保留已完成文件。在 `run_experiments.m` 的用户配置区修改原有赋值：

```matlab
settings.study_stage = 'inner';
settings.action = 'resume';

settings.inner_tolerance = 0.1;  % 原主协议，保持不变
settings.study_inner_tolerances = [0.3, 1e-2, 1e-4]; % 本次需要补算的档位

settings.study_inner_safeguard = false;
settings.study_rank25_safeguard = false;
```

保留原study_name、study_selection_name、study_root、C02/C04方法名单、10x10规模、seed、600秒预算和其他设置。不更改原来的manifest或结果文件。

在仓库根目录的MATLAB命令窗口运行：

```matlab
clear r4u_run_study
rehash
run_experiments
```

新的求解列表为两类x三档，共6个任务。C02的0.3已经完成，会跳过已有求解结果；其余所选任务继续。计划中不再有0.1，所以不会调用0.1的旧结果复制或重新求解分支。

## 0.1结果和图从哪里取

保留原来的：

```text
allatonce/results/studies/paper_revision_6classes_seed1_t600_noise3_3/01_screen/C02_dense_low_noisy_R5/
allatonce/results/studies/paper_revision_6classes_seed1_t600_noise3_3/01_screen/C04_dense_high_noisy_R5/
```

已有KKT tau图、原目标值分布图和因子恢复分布图可以作为0.1档的原实验图。若旧图显示的方法名单与本次补充实验不同，正式并排比较时应读取旧结果数据，按同一方法名单重新绘图；这只做离线绘图，不运行求解器。尤其tau图的相对时间分母取决于参比方法集合，不能仅隐藏旧图中的曲线而当作新方法集合的profile。

论文中0.1使用原screen完整结果，不使用刚刚重新开始计算的 `04_inner_off/delta_0p1/` 部分结果。本次自动汇总只包含三档新阈值，不会自动把原screen结果加入四档汇总表，也不会复制旧PDF。需要四档同图或同表时，可以在全部补充实验结束后离线汇总原screen和这三档已保存的数值结果。

旧的 `stage_manifest.mat` 中保留0.1任务记录是正常的，不会导致它被重新执行。汇总目录中若遗留此前生成的0.1单独图，也只是旧文件；本次新生成的inner灵敏性图/表只含当前选择的三档。

## 关于源码签名

源码签名是多个目录中文件内容的综合指纹，分析/测试代码、未使用的求解器或未启用的safeguard分支改变都可能使其变化。它不是inner tolerance的数值，也不等于原实验未完成或结果作废。本次通过明确省略0.1求解任务来使用已有研究结果，没有取消其他任务的版本与配置检查。

验证：修改后的MATLAB执行器已通过静态语法检查，数值目录与驱动字节未变；当前制作环境没有MATLAB，未执行正式实验。
