> **2026-12-01 当前协议更新：下文保留为前轮修稿讨论档案，不是当前代码说明。**
> 当前 `BCD_blkUpdt` 保留五参数调用兼容性（默认阈值0.1）和单输出，新增可选第六参数传入范数比例，ridge 坐标公式保持。内层采用 Gillis–Glineur §3.2、Algorithm 3 的动态范数比停止条件。ridge 分子含 `-xi*V`，允许零边界解，`xi=0` 零曲率平坦列保留。
> `inner_tolerance=0.1` 表示相邻更新Frobenius范数不超过首轮的0.1即停止，包含等号与首轮零更新退出；平方量实现阈值为0.01。现在允许配置 `[0,1]` 内的比例，例如0.01对应平方阈值1e-4，实际值传入AHALS/HER/AHALS-H并写入结果。`inner_iters=500`保留默认固定上限，没有照搬论文成本上限，不能称为完整复现原文算法。阈值改变后另建结果目录，不能混写默认0.1批次。版本为 `ridge_ahals_norm_update_v1`，停止规则为 `ahals_norm_update_ratio_v1`；[文献与定义](../README.md#inner-ahals-stopping-rule)。
> 原LaTeX的全局求解目标为 `F_xi=f_data+xi/2*sum||U||²`，所有求解、接受/回退和KKT针对该目标。评价终点质量使用未正则化 `f_data`，`F_xi`另作求解目标记录。
> 下文 exact-ridge / positive-xi reference 的推导及相关验证属于注明的前轮版本；公式匹配和内层停止条件不自动证明外层全部条件，也不代表本次 MATLAB 数值验证已完成。此前“恢复分母-only原文件”和“固定平方更新量比例0.1”的中间说明均已被当前明确指示替代。
> 当前检查为 `r4_check_regularized_ahals`，`r4_check_original_ahals`仅兼容转发，需要在实际 MATLAB 环境运行；本说明不改写作者原收敛证明。
> 作者已指定全部方法逐实际外层点采用统一 KKT 残差停机（默认 1e-6），周期参数仅控制加速接受。
> N/E/R 已按 gamma=||Xprev-Wprev||/(||Xprev-Wprev||+||W-Xprev||) 恢复，零分母取零，版本 previous_correction_budget_v1。
> 正式比较为 23 个执行配置：四基线 + HC-N-BF 单一 HC 代表 + HA/HFA/HFB × N/E/R × BF/AF。HC 等价标签不重复运行。
> 当前方法名称全部显式写出 N/E/R（如 HFA-N-AF），N 不再省略；旧省略写法仅作兼容别名。
> 主 tau 每类10个实例×每实例10个共同初值，所有类别 max_iters=1000、inner_tolerance=0.1（inner_iters=500）、KKT=1e-6；十类共23000次求解，同一配对问题各方法共用相同Y/U0。60秒上限沿用前轮设置。
> 主 tau 是 `F_xi` 共同 KKT 首次达标时间，objective-gap 质量副图使用未正则化 `f_data`，单独保存。
> median 默认继承相同 KKT 规则和每实例10个初值；固定预算仅显式 fixed_budget=true 开启。新结果目录 reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01，stage2匹配。
> 此前内核版本的结果保留在旧目录，不能与当前 ridge/范数比停止规则版本混写或合并。不修改已有 manifest/source_signature 强行续写。
> 因此下文“删除 E/R”“恢复式(51)作主停机”“median自动禁用精度停机”等建议已被替代，不得直接复制进论文。
> 环境入口为仓库根目录的 `requirements.m`；先 `run('requirements.m')`，再运行 `revision/round2/rr2_stage1_tau.m`。
> 完整当前执行方案见 [round2/README_zh.md](../round2/README_zh.md)。本更新没有改写作者选定的收敛证明。
>
> 提交前应同步：新的参考调整公式/幅度上界、逐外迭代 KKT 定义、缓存复用与实际成本、N/E/R 消融和HC去重说明。
> KKT仅说明一阶精度，仍需未平移重构误差、恢复误差与成功率；未运行的实验不能填写结论。

---

# Reviewer 4：逐条回应与具体修订方案

核对对象：`paper_black_clean_20261017.pdf`（13页）及仓库
`hahahadadada82-oss/NTCPFmodify` 的提交
`ed568f291596b0dc3e8f85c2cd19fa4bf3fb1a25`。
本文区分原稿/原代码的事实、建议采用的修订，以及尚未获得的新实验结果。
没有原始 LaTeX 源文件，故提供替换段落与证明片段，不声称已修改提交的 PDF。

## 最先处理的四个问题

1. AHALS 即使未精确求解整个因子子问题，也逐步保持非负；原来的 E/R/N
   投影缺陷机制因此失效。删掉这部分并不等于删掉 Halpern 系数。
2. 原证明确实用了整因子 `argmin`，不能只把 exact 改成 unaccelerated。
   修订方案采用固定一次全列 HALS 参考扫描，重写证明以免要求整因子精确最优。
3. 末块加速后仍可能复用 MTTKRP；实际代码正属于可复用的情形。
   “每次目标比较必然多一次张量级运算”的贡献表述需要收缩。
4. 旧曲线不能直接改名当作修订实验：E/R 初始 0/0、正则项实现、计时、
   初始点与目标记录等均影响其解释，需要按新入口重跑。

## 1. AHALS 非负性、gamma 恒零和变体合并

**判断：接受该意见的核心数学结论。** AHALS 的“不精确”指它没有把整个
因子矩阵 NNLS 求到最优，不是允许违反约束。只要每列使用 `max(.,0)`，
有限步 AHALS 的结果就非负。因此 `P_Omega(T(U))=T(U)`，式(27)的分子恒零；
若分母为零须依原稿约定定义 gamma=0，而不是计算 0/0。

在给定动态系数和历史选择后，E/R/N 坍缩为同一更新。但 BF/AF 不能一律
合并：式(41)分别使用前次算子输出 W 和前次完成更新的可行迭代 U，两者可能因 Halpern
组合而不同。应将其命名改为“算子输出历史 / 更新迭代历史”，不要称作前后投影。
q>1时，上一轮U可能尚未经过窗口检查，不能把它称为上个接受的checkpoint。

**具体修改：**摘要删除 forward/backward modifications；p2贡献第二条改为
周期 safeguard；p5 III-C 删除式(26)–(38)及其无效机制例子；p6删除(40)、(42)
中 E/R 分支，重写(41)的解释；Algorithm 2 删除 M 参数；Figure 4 不应再把
AHALS 输出画在非负集合外；Figure 5 的重复变体全面重跑/合并；全文
HFAEBF/HFBEBF 改为清楚的 HFA/HFB 与 history 标记。不要直接重命名旧曲线。

**回复立场：**感谢指出可行性与子问题求解精度的区别，承认投影缺陷修正冗余，
说明保留下来的 Halpern 系数和历史差别。无需替失效的 E/R 机制辩护。

## 2. 目标评价、非精确参考步与一阶结论

“不需要每次用目标值做接受检测”可以成立；“只要下降即可推出驻点”不成立。
例：非负约束上 f(x)=x²，x_s=1+2^{-s} 严格下降却收敛到非驻点1。
窗口条件必须通过参考扫描或投影梯度残差连接到最优性。

**建议的新证明：**令 R 是固定一次全列 ridge-HALS 扫描，每列解析更新一次，
并非把每个因子 NNLS 解到底。固定 xi>0 时，R 连续、F(R(Z))≤F(Z)，且

\[
 D(Z):=F(Z)-F(R(Z))=0\quad\Longleftrightarrow\quad Z\text{满足KKT}.
\]

原接受条件使

\[
 F(Z_s)-F(Z_{s+1})\ge\tfrac12D(Z_s).
\]

因此 D(Z_s)→0；正则项保证检查点有界；对任意收敛子列取极限，由连续性
得到 D(Z*)=0，即 KKT。完整英文证明见 `reference_convergence.tex`。
这保留了有限次 AHALS 候选生成，不再依赖整因子精确最小化。

证明的结论是**正则化目标的每个检查点聚点是一阶驻点**，不是整序列已经
收敛到唯一点，更不是局部极小、全局最优或 HFB 加速率。q>1 时未检查的
中间点不自动继承这个结论。定期不重叠的检查窗口宜称 periodic checkpoints，
不要不加定义地称为 sliding-window 收敛。

**不能回复“交替算法只能到一阶驻点”。** 有相关二阶结果：

| 文献 | 主要条件/实际对象 | 为什么不能直接用于本稿 |
|---|---|---|
| Lee et al., *First-order Methods Almost Always Avoid Saddle Points* | C²；相关 BCD 是固定小步长的 block coordinate gradient descent；块 Hessian 有界，更新映射具非奇异 Jacobian | 非负投影在边界不光滑/可降维；这里是有限 HALS、自适应历史系数和条件分支 |
| Li–Zhu–Tang, ICML 2019, Theorem 8 / Corollary 1 | 无约束两块 AM；analytic、strongly bi-convex；严格鞍点处 cross-Hessian 满行秩；有界轨迹等 | 本稿有非负边界与多块结构；合并两个 CP 因子通常不再形成凸块；交叉 Hessian 条件未验证 |
| Song–Shen–Shi | C²、Lipschitz 梯度、随机初值；对具体 BCGD/镜像/近端方法，二阶结论还显式依赖极限存在等条件 | 不是所有 AHALS/外推/safeguard 的通用定理 |

即使避开严格鞍点，要声称局部极小，还必须排除退化的非极小驻点，并保证
所讨论序列的收敛。一般非负 CP 的相应景观性质没有在本稿中证明。
不能把“非孤立驻点”当作所有避鞍定理的共同障碍，后续文献已经处理了该情形。
完整准确条件、定理编号与 BibTeX 在 `saddle_literature.md`。

**具体修改：**p7–8 IV节使用新证明替换，不能保留原(48)/(50)的整因子精确最优
不等式；摘要、贡献、结论统一为 checkpoint accumulation-point stationarity。
补一句：Halpern 系数决定候选与经验效率，safeguard 提供一阶保证。
“aggressive”若保留，只能是经实验测量的行为，不是理论下降保证。

## 3. 可复现性与原始数据定义

仓库连接器本次仍返回该 URL 的 visibility=private，与你已公开的说明不一致。
这不能证明你没有完成操作，可能是另一个仓库/连接器状态；但目前不能写成
“已验证审稿人可匿名访问”。提交前需核对正确 URL 的未登录可见性，并固定
release/commit。数据中的部分 .mat/.csv 是 Git LFS 指针，需要确认真实对象
能取回；仅打开文件名不等于数据可下载。

原 dense 生成器 `test_CreateTensor_diff_nonnegative.m`：

- 每个模式先生成非负、支撑互不重叠的归一化列 A_orth。
- 高共线基底使用 shared=abs(randn)+0.5，加 0.1*abs(randn) 的逐列扰动，
  再归一化得到 A_coll。
- 对 `(1-w)*A_orth+w*A_coll` 归一化，用最多50次二分调整 w，使平均列余弦
  与目标相差小于1e-3。
- 原辅助函数平均的是非零余弦对，零列/零内积被排除；当前 dense 正目标下
  各列为正，因此等同于所有不同列对的平均。新代码明确统计全部有效列对，
  并报告 mean/min/max。

若列都非零且使用所有列对，定义为

\[
 c(A)=\frac{2}{\kappa(\kappa-1)}\sum_{r<s}
 \frac{a_r^\top a_s}{\|a_r\|_2\|a_s\|_2}.
\]

不要无条件称 c=.8 为“很高”。例如大量独立 U(0,1) 正分量形成的随机列，其
余弦在高维趋近 (E X)²/E X²=3/4。新增 c=.95/.99、相同维数和秩的对照更明确。

设 a(l)=sqrt(l/(100-l))，原噪声代码是

\[
 Z'=Z+a(l_1)\frac{\|Z\|_F}{\|N_1\|_F}N_1,
 \qquad
 Y=Z'+a(l_2)\frac{\|Z'\|_F}{\|N_2\odot Z'\|_F}(N_2\odot Z').
\]

Dense 用 N1,N2=abs(randn)：非负半正态、均值不为0，不是零均值 Gaussian。
Sparse 用有正有负的 randn，最终数据可能含负观测，这不妨碍约束因子非负。
l=3 对应每阶段相对扰动范数 sqrt(3/97)≈.1759，不能写成“噪声幅度3%”；
两个阶段叠加后的总 SNR 必须另算。新生成器将实际噪声比保存在 metadata。

原 sparse 因子为 10*rand 乘随机掩码；原脚本参数 .2 实际意味着保留概率.2，
期望80%零；不做列归一化，也未重抽全零列。新参数直接叫 zero_fraction=.8。
所有方法必须拿到同一组已生成的非负初值；不要让一种方法投影 randn、另一种
方法直接使用未投影 randn。

**具体修改：**p9 V节加可复现性段/附录：生成公式、噪声分布、种子、确切数据
与初始化个数、MATLAB/包版本、硬件、预算、正则系数、停止条件、脚本入口。
新 cfg 按原 Table II 的10类尺寸/秩生成，主配置新增数据归一化和 xi=1e-10；
这些新设置须写进修订稿，不能暗称与旧结果完全相同。

## 4. CP 定义与单位超对角张量

建议把 Definition II.4 标题改为 **CP model and prescribed-rank approximation**。
区分“CP秩是精确表示所需的最小项数”与“给定κ求近似”，不需要坚持用同一句
定义同时涵盖两者。

I 必须明确定义为 κ×...×κ 的 N阶单位**超对角**张量：所有索引相同时为1，
否则为0。固定 I 的 Tucker 写法等于 CP 的秩一项和，数学上成立。Kolda–Bader
2009 的 §2.3/图2.4给出超对角张量，§4/式(4.2)说明 CP 为该 Tucker 特例。
其 CP 式(3.3)直接使用权重向量 lambda，并不是直接写 `[I;U,...]`。
据此回应“我们补齐定义并采用 CP model/approximation 的准确术语”，比争辩
“这就是标准 CPD 定义”更稳妥。替换英文见 `replacement_passages.tex`。

## 5. 缩放、置换小节

既然已经删除 II-C，就保持删除。仅在 V节指标定义旁用几行说明归一化与
**跨模式共享同一个置换**，不再增加背景小节。原公式逐模式使用不同 Pi_j，
不能完整表达同一 CP 分量在各模式的对应关系。新 `r4_factor_error.m` 用共享
Hungarian 指派，并分开记录方向误差与分量权重误差；出现零列时方向指标为 NaN。

## 6. Figure 1 的具体顺序

当前 p2 图把 u^(1) 放在斜向深度，把 u^(3) 放在竖直方向；Kolda Fig.3.1 的
常用约定是 mode1竖直、mode2水平、mode3深度。图上没有轴标，不能仅凭方向
宣判数学错误，但确实造成解释歧义。

**直接改图：**竖直 u_r^(1)，水平 u_r^(2)，斜向 u_r^(3)，立方体加 I1/I2/I3；
末项下标 R 统一成 κ；左侧若是观测张量 T，用≈，若用=则明确左侧为重构张量
T_hat。正文顺带注明展开与 Khatri–Rao 的顺序一致。

## 7. MTTKRP 复用和算法贡献

“加速后所有缓存都失效”对当前代码不成立。最终块缓存

\[
 P_W=T_{(3)}K(U,V),\quad Q_W=(U^TU)\ast(V^TV)
\]

完全不依赖 W。在 `HalpernBCD` 中计算 P_W 时，U/V 的本轮加速已经完成；随后
只加速 W，原 P_W/Q_W 仍可计算最终候选目标。HER 同样可用它评估
`(Uhat,Vhat,W)` 的 surrogate，以及 `(Uhat,Vhat,What)` 的实际接受目标。
但回退到 `(U,V,W)` 时，缓存里前两块是 Uhat/Vhat，通常需要新的收缩。
如果整个 sweep 后同时外推全部因子，旧缓存也通常失效。

因此要按“缓存依赖哪些因子、这些因子何时被改动”讨论，不能按“是否加速”
一概而论。HER 论文 §3.1.3 已讨论 cheap surrogate；新回复应承认这一点。
同一内层 AHALS 的动机（与 HER 控制变量）可以保留，但不能把内层算子称作
完全任意：候选可以更一般，承担证明的 reference 必须满足验证过的条件。

**具体修改：**摘要、p1介绍HER的开销段、p2第三贡献删除“必然节省一次
O(κ*Prod I_n)评价”的说法；新增缓存恒等式/有效性说明；报告总time、MTTKRP、
函数评价、reference开销、系数计算与高精度直接残差开销。
这项修订后的贡献是系数构造与周期控制机制，不是新的 MTTKRP 算法或更低复杂度阶。

## 8. MU 与数值 blow-up

审稿人可能混淆 MU 与 HALS。MU 是逐元素乘比值；本文实际算法是投影的
加性/解析列 HALS 更新，可以澄清。但“小正数xi保证一切稳定”的说法不可保留。

当前旧代码的更新遗漏 ridge 梯度里的 xi*A，展开后多一个 xi*A_old 项，因此
并不等于论文正则子问题的列最小化。新 `BCD_blkUpdt.m` 修正这一点并去掉零列
人为复活。xi>0 的理论作用是强凸/有界子水平集；xi=1e-30 很可能在普通尺度
的浮点加法中不起作用，也不保护 Halpern 分母。HFB 即使所有量非负，也可能
出现 phi=-1（例如 anchor=1,reference=2,new=1）。

**具体修改：**明确使用 HALS 而非 MU；披露正则系数与数据尺度；保护系数分母
与非有限值，异常时退回基础候选/参考点并计数；统计 NaN/Inf、fallback、因子
范数与参考步数值失败。高精度终端误差直接计算残差，不用相消后被截成0的目标。

## 9. Algorithm 3 的 exact 与 U_k

解释意图为“不加速参考步”可以，但 p7的argmin、p8(48)/(50)确实表达整因子
精确最优，必须重写。新名称建议：

**one unaccelerated cyclic column-HALS reference sweep**。

一次扫描中每列解析最小化一次，不精确求解整因子矩阵的 NNLS。参考扫描不受
candidate的inner_tolerance控制；有限内层 AHALS只用于候选。这既明确可实现，
又使连续映射证明成立。

无上标 U_k 应定义为所有因子的tuple
`mathbf U_k=(U_k^(1),...,U_k^(N))`。Algorithm3明确：从上次接受点 Z_s生成
reference B_s与 q次候选 Y_s；比较同一个带xi的F；失败时整体替换全部因子；
时间预算落在窗口内时检查最后部分窗口，或返回最后接受点。

## 10. 中位数、f(k)-f_min与解质量

**更正先前可能的误读：**按实际 `getChop/getMin/getResult`，f_min不是随k变化
的逐迭代最小值。每个初始化i先对每算法的保留轨迹取最小，再跨算法取最小：

\[
 b_i=\min_s\min_{k\in\text{retained}}f_{s,i,k},\qquad
 \mathrm{curve}_s(k)=\operatorname{median}_i(f_{s,i,k}-b_i).
\]

它是每次初始化的固定 best-observed reference。p9 “per-iteration minima”
与代码不符。代码还将短轨迹截断/终止后恒值延拓；“所有方法实际继续运行至
固定时长”也不能在保留这份处理时原样使用。

**本轮停止规则修正：**主tau恢复原稿式(51)，并对全部12种方法使用同一个
`ntcpf_stopping_test`：相邻实际接受点的
`max{|fit_k-fit_(k-1)|/fit_k, max_n ||U_k^(n)-U_(k-1)^(n)||_F/||U_k^(n)||_F}`
不超过epsilon_1时停止；fit为未加ridge的半平方残差，其比例与全文平方残差相同。
类1–2的epsilon_1=1e-6、外迭代上限5000，其余类为1e-8、1000。
共同60秒预算是本轮另外加入的统一上限，不能写成原稿既有条件。
L-BFGS-B/GN的native目标/步长容差设为0，不再额外按gtol/ftol/xtol提前退出；
无法避免的机器精度停滞或求解失败单列真实原因，不算满足式(51)。KKT与绝对
残差作为诊断另报，式(51)本身不能证明找到驻点或最优解。

固定张量median保留单独的固定预算诊断目的：对作者选中的全部方法统一设
`stop_tolerance=0`，继承主批次60秒及5000/1000上限，另存原`parent_cfg`。
不因某法native返回而补齐到预算末端，曲线仅使用真实记录区间；该组不替换主tau
计时。新的结果写入`reviewer4_common_stop_rerun`，不能与此前停止规则不一致的
结果合并。正文式(51)、实验设置及median图注应明确写出这两个阶段的区别。

点对点中位数是一条统计曲线，不必对应任何真实单次运行，也不是最终选中的
因子解。中位数表示典型水平，单独不能证明稳定性，须加IQR/成功率；best结果
适合另表反映多次重启可得到的最好质量。非凸只意味着可能到不同驻点，不能
在未证明时统一称不同局部极小解。

gap能说明相对已观测结果的进展，不能单独证明接近全局最优。补充：

1. 直接相对重构误差 `||T-Xhat||/||T||`；若 f=半平方，则等于sqrt(2f)/||T||。
2. 同一正则目标的单位投影梯度映射残差。
3. 无噪声、xi=0下，已知真因子可达到0，报告1e-6/1e-8/1e-10等明确阈值的
   拟合成功率与时间；不要把1e-8称机器精度。xi>0带有偏差，另作统一正则比较。
4. 共享置换的因子方向误差及权重误差；噪声拟合与真实因子恢复分开。

新runner保留全部轨迹，完整配对，按预算确定固定reference，点对点画中位数/IQR。
旧getChop把合法0值当缺失的处理不进入新分析。

## 11. 新基线、文件与重跑

新增两个明确的 all-at-once 算法：官方 L-BFGS-B-C 引擎（边界x≥0），以及
Tensorlab的 bound-constrained `nlsb_gndl`，通过CP结构的梯度/JHJ乘积与PCG
做inexact Gauss–Newton。二者与AHALS/HER/HFB使用同一xi、初值和损失归一化。
没有把无约束GN结果事后截断当作非负GN，也没有复制受限制的Tensorlab源码。

GN adapter 直接使用 `nlsb_gndl(F,dF,lower,upper,U0,options)` 的六参数接口，
不经过 `cpd_nls` / `cpd_core` 的自定义Algorithm分派。残差和梯度使用Tensorlab
的 `cpdgen` / `mtkrprod`，CP结构的矩阵乘由 `r4_gn_product` 提供，并通过
`r4_check_gn_product` 与独立构造的显式Jacobian核对。
ridge项同时加到objective、JHF、JHJx和块预条件器。L-BFGS-B通过官方MEX回调
记录接受点，试探线搜索点不能伪装成外迭代。

原[11]是块Newton/不同损失的相关方法，不宜作为“all-at-once二阶太贵”的依据；
原[29]针对广义损失，不能直接代表标准最小二乘inexact GN开销。

**完整入口、依赖安装、文件作用和命令见 `revision/README.md` 与
`revision/baselines/README.md`。** 先 `r4_smoke_test(false)`，装依赖后
`r4_smoke_test(true)`，再 smoke，最后 paper/hard/accuracy/ablation。
主paper为200张量×20初值=4000配对问题，5方法=20000次solver run。
这是新配置；不能继续用“200 instances”当profile的4000问题分母。

本工作环境没有MATLAB/Octave，代码已提供语法检查和独立数学核查，外部求解器
与正式实验需要在作者机器执行。没有新曲线或新的算法胜负结论可写入response。

## 12. tau-plot精确定义

令p是固定张量及共同初始化，t_ps是方法s首次达到**同一质量目标**的时间；
预算内未达标记Inf。设r_ps=t_ps/min_j t_pj，rho_s(tau)为r_ps≤tau的比例。
全失败问题各比值为Inf并留在分母；未运行的job与数值失败分开。

- 横轴tau=1：该方法是该问题最快的方法（含并列）。
- rho_s(1)：最快解决的问题比例。
- tau=2：在最快方法两倍时间内达到同一目标的问题比例。
- 曲线尾部平台可小于1，不能强制补点(10,1)。

新runner采用相对于同一配对问题best-observed reference的统一下降目标；它衡量
目标质量的time-to-target，最终KKT另报。若所有方法都没有改善初值，标记无观测
进展，不让所有算法因返回U0而算成0秒成功。不同方法的outer iteration工作量
不同，跨AHALS/L-BFGS-B/GN的主图用时间，不用“次数更少”当作速度证据。

## 13. Table III可证明什么、如何替换

原表是一个Class2张量的20次初始化：HFA17次、HFB19次整个运行无回退。
它支持“多数起点的候选一直通过检查”，不能直接证明额外下降更大。

接受条件仅给 D_H≥D_B/2。例如F(Z)=100,F(B)=80,F(Y)=89，候选通过但下降
11小于reference的20。q=5时还比较了5次候选sweep和1次reference，本来就不是
等工作量。零回退也不意味着reference扫描没有成本。

替换表建议以算法为行，列出：有效检查数、回退率的中位数/IQR、零回退run比例、
reference时间占比、系数fallback比例，以及同起点q次基础扫描与q次实际候选的
额外下降 `F(B_q)-F(Y)` 的正值比例/中位数。允许负值，不预设加速必然逐步下降。
配合端到端同精度时间，才能支持“加速”的结论。

可选局部诊断固定其他因子，计算 `F(W_AHALS)-F(U_Halpern)`。如果 W 已是该
整块精确最小点，任何可行Halpern点都不可能进一步降低这个块的目标；因此不要
承诺每个Halpern步都比精确块解更aggressive。全程路径优势与局部下降是两件事。

## 最小必要实验包

| 优先级 | 实验 | 目的 |
|---|---|---|
| 必须 | AHALS/HER/HFB/L-BFGS-B/约束GN；同数据、同初值、同xi | 回答缺少全变量方法与公平性 |
| 必须 | 每次运行绝对相对残差、KKT、best/median/IQR、成功率 | 回答解是否找到及中位数误读 |
| 必须 | q=1/5/10与不加速基线；reference/评价/MTTKRP成本 | 说明周期检查和加速各自作用 |
| 必须 | TableIII换成回退分母+等sweep额外下降+时间效果 | 避免从接受率推断下降优势 |
| 建议 | 固定尺寸秩，c=.8/.95/.99对照；噪声分布明确 | 回应“0.8不一定困难” |
| 建议 | xi敏感性与xi=0无噪声精度、inner tolerance敏感性 | 数值可靠性、正则偏差与内层精度 |

## 核对文稿位置的总清单

| 位置 | 要删除/修改的内容 | 替换方向 |
|---|---|---|
| p1摘要 | E/R/projection策略、必然新增MTTKRP、HFBEBF未经重跑的排名 | HFB+周期参考保障+缓存复用+实测比较 |
| p1引言 | 二阶方法普遍昂贵；HER必然额外完整目标评价 | structured inexact GN、cheap restart surrogate |
| p2贡献第2/3项 | modification贡献与错误复杂度结论 | reference safeguard与可核成本 |
| p2 Definition II.4/II.5 | approximation称CPD、未定义I | CP model、rank与approximation区别；超对角I |
| p2 Fig1 | mode1/3方向、R、等号 | mode轴与κ一致，近似/重构含义明确 |
| p3原II-C | 冗长背景 | 已删除；只在实验保留共享匹配说明 |
| p5–6 III-C/D | E/R/N、before/after投影解释、无效示意例子 | 删除E/R；历史选择与最终projection |
| p6 Algorithm2 | M分支、未落实的分母约定 | 明确beta=0 fallback、计数 |
| p7 Algorithm3 | 整因子exact argmin、U_k含义 | 固定列参考扫描、tuple、全因子回退 |
| p7–8 IV | exact factor proof与不匹配实现 | `reference_convergence.tex` |
| p9 V/式51/表II | 数据生成、软件、指标、median/ref定义不足 | 公式+seed+共用init+残差/KKT+预算 |
| p9–11 Figs5–9/TablesIII–V | 重复变体、极小字体、无绝对解质量 | 新基线+可读PDF矢量图+统计分布 |
| p11经验推荐/结论 | 依赖E/R的变体推荐与旧胜负结论 | 依据新实验，清楚列明适用范围 |

字体以最终双栏打印尺寸核验，图轴/图例建议不小于约8–9pt；将多子图拆分或用
跨双栏宽度，长消融移到补充材料。不要仅在放大PDF时判断可读。

## 主要原始来源

- Kolda–Bader, 2009: https://www.mathsci.ai/publication/TensorReview.pdf
- Lee et al.: https://arxiv.org/pdf/1710.07406
- Li–Zhu–Tang, 2019: https://proceedings.mlr.press/v97/li19n/li19n.pdf
- Song–Shen–Shi: https://optimization-online.org/wp-content/uploads/2017/11/6343.pdf
- Attouch–Bolte–Svaiter: https://bolte.perso.math.cnrs.fr/MPA.pdf
- HER原文: https://orbi.umons.ac.be/bitstream/20.500.12907/42387/1/59_Accelerating_Block_Coordinate_Descent_for_Nonnegative_Tensor_Factorization.pdf
- Tensor Toolbox: https://www.tensortoolbox.org/cp_opt_doc.html
- Tensorlab: https://www.tensorlab.net/doc/complexoptimization.html
- L-BFGS-B-C: https://github.com/stephenbeckr/L-BFGS-B-C
- Dolan–More: https://arxiv.org/html/cs/0102001v2
