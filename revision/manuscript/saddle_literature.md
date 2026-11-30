# Reviewer 4：检查点驻点证明与严格鞍点文献

## 1. 修订立场

本次修订采用固定的一遍全列 HALS 参考扫描：按模式、按列顺序更新，每个列子问题用闭式公式最小化一次；整个因子矩阵的 NNLS 子问题并未被精确求解。参考扫描不使用内层收敛容差，也不含 Halpern 加速。用于生成候选点的 AHALS 内层停止规则与参考扫描分开说明。

因此，应删除原稿中将整个因子矩阵写成 `argmin` 的假设，改用 `reference_convergence.tex` 的证明。不能仅把原稿的 “exact” 解释成 “unaccelerated”：原稿的强凸增长不等式及任意比较点最优性不等式实质使用了整因子精确最小化。

新证明的关键是参考映射 R 连续，下降量 D(U)=F(U)-F(R(U)) 非负，且 D(U)=0 当且仅当 U 满足 KKT。检查点测试使 D(Z_s) 趋于零，再对任意检查点收敛子列取极限，即得聚点驻点。这项结论不要求整个因子子问题精确求解。

仅有窗口内函数值下降不足以证明驻点。例如在 x≥0 上令 f(x)=x²，取 x_s=1+2^(-s)。函数值严格下降，甚至对固定 q 有 f(x_s)-f(x_(s+q))≥|x_s-x_(s+q)|²，但极限 1 的梯度为 2。必须补充下降与最优性之间的联系。

本次可承诺的是：**固定正则化参数 ξ>0 时，所有接受检查点的聚点为一阶 KKT 点。**不由此声称全序列收敛、局部极小、全局最优或 Halpern 的理论加速率。

## 2. 文献核对表

页码按所链接 PDF 的页序计。预印本与期刊版本可能采用不同定理编号；下列编号仅指已核查的可读版本。

| 文献与位置 | 实际适用条件与结论 | 对本稿的使用边界 |
|---|---|---|
| Lee, Simchowitz, Jordan & Recht (2016)，PDF 第5页 Theorem 4；第7页 Corollary 9、Theorem 11 | 无约束 C² 目标，梯度全局 L-Lipschitz，固定步长 0<α<1/L；初始分布相对 Lebesgue 测度绝对连续。先排除收敛到指定严格鞍点；集合结论使用至多可数条件。局部极小结论另需极限存在及 strict-saddle landscape。 | 不是对任意随机初始化算法的局部极小保证；投影和自适应历史更新不属于所分析的梯度映射。 |
| Panageas & Piliouras (2017)，PDF 第5页 Theorems 2–3；第8页 Corollary 11 | 普通梯度下降，C²、足够小的固定步长；允许非孤立严格鞍点，并可在开凸、前向不变区域上用 Hessian 界代替全域界。局部极小仍需极限存在和 strict-saddle property。 | 不能将“非孤立驻点”说成所有避鞍结果的共同障碍；但该扩展没有自动覆盖非负投影或 Halpern。 |
| Lee et al. (2019)，作者预印本第6页 Theorem 2；第11–14页 Section 5.4、Assumption 3、Propositions 6–7、Corollary 5 | 一般结果要求 C¹ 自映射且处处 Jacobian 非奇异。BCD 应用具体指固定小步长的 block coordinate gradient descent，块 Hessian 有统一界 L_b，α<1/L_b。结论是严格鞍点吸引域测度为零。 | 不能把这里的 BCD 扩张成任意精确 AM、AHALS 或带 safeguard 分支的历史依赖算法。 |
| Song, Shen & Shi，作者上传版本，PDF 第3页 Assumption 1；第7页 Theorems 2–4 | 无约束 C² 目标，梯度全局 Lipschitz，绝对连续随机初始化；BCGD 使用固定小步长。Theorem 4 明确以序列收敛为条件，结论是极限几乎必然满足二阶必要条件。 | 较早标题含 “Minimizers”，但所链接版本准确表述为二阶必要条件；不能省略条件而写成任意 BCD 收敛到局部极小。 |
| Li, Zhu & Tang (2019)，PDF 第3–4页 Assumptions 2–3、Theorem 8、Corollary 1 | 无约束两块标准 AM；目标解析、强双凸，块解唯一；严格鞍点处交叉 Hessian 满行秩。结合有界迭代得到二阶驻点。 | 这是标准 AM 确有二阶结果的直接证据；但约束、多块、交叉 Hessian 和本稿实际映射均需另外核查。 |
| Li, Zhu & Tang (2019)，PDF 第6页 Assumption 4、Theorem 10、Corollary 3 | 无约束两块 proximal AM；C²、块 Hessian 有界 L_f，proximal 系数 β>L_f。KL 与有界性用于整序列收敛。升为局部极小还要 strict-saddle property。 | 不是本稿的投影加动态 Halpern 算法；不能把逐因子凸直接当成把多个因子合并后的双凸。 |

这里的严格鞍点是无约束驻点处 Hessian 存在负特征值。非负约束问题中的二阶必要条件应在相应的可行临界锥上检查，不能直接照搬整个 Hessian 的判据。

## 3. 为什么现有避鞍定理不能直接用于本算法

1. **约束和映射不同。**非负投影在边界不可微，而且可以将正测度集合映到低维边界。现有定理的 C¹、Jacobian 非奇异或微分同胚条件没有自动成立。
2. **历史和分支不同。**动态 Halpern 系数使用历史因子，参考扫描与候选点之间又有接受分支。增广历史状态并不自动得到满足已知定理的光滑可逆映射。
3. **块结构不同。**两块 AM 定理不能通过任意合并 CP 因子直接应用；合并多个因子通常破坏块凸性。
4. **景观条件未建立。**一般非负 CP 的每个非局部极小 KKT 点是否都是适当约束意义的严格鞍点，当前没有证明。排除严格鞍点也不自动排除退化的非极小驻点。
5. **收敛结论的层次不同。**本稿证明检查点聚点驻点；一些避鞍结论还要求迭代极限存在。两类结论不能互相代替。
6. **基础算法的性质不能自动继承。**即使基础 BCD 的特定版本有避鞍保证，接受 Halpern 候选后也改变了动力系统。函数值比较不能自动保留其严格鞍点吸引域的零测度性质。

因此，准确表述应为：已有附加假设下的 AM/BCD 二阶结果；本稿尚未为其约束、历史依赖的具体迭代验证这些假设。不要写“交替算法都无法保证局部极小”。

## 4. 与下降及非精确更新相关的补充依据

- **Attouch–Bolte–Svaiter (2013)**：作者 PDF 第8页 H1/H2/H3，第12页 Theorem 2.9 同时要求充分下降、相对最优性误差和连续性条件，再结合 KL 得序列收敛。它支持“下降还须联系最优性”的分析思路。但不能直接将其全序列定理套到本稿，因为本稿下降控制的是参考步，而非接受的 Halpern 位移；替换节采用自包含的聚点证明。
- **Bolte–Sabach–Teboulle (2014), PALM**：作者 PDF 第4页说明以块 proximal-gradient 步避免嵌套精确最小化；第14页 Lemma 3.3 给出下降性质。它支持“不必精确解整个因子子问题”，但本稿的 Halpern wrapper 不因此成为 PALM，也不能直接继承其全部结论。

## 5. 英文回复段落

以下为对应稿件、代码与交叉引用核验完成后可使用的回复模板。它们不声称已经完成新的实验，也不声称证明局部极小或加速率。

### Reviewer 4, Comment 2: role of the safeguard and scope of convergence

> We thank the reviewer for pointing out the need to distinguish the role of the Halpern trial steps from the role of the convergence safeguard. The revised analysis concerns accumulation points of the accepted checkpoint sequence. It uses a continuous reference-sweep map whose objective decrease is zero if and only if the current factors satisfy the first-order KKT conditions. The checkpoint acceptance rule makes this reference decrease tend to zero, which yields stationarity of every checkpoint accumulation point. Thus the proof does not infer stationarity from objective decrease alone. The Halpern construction supplies the trial points and is evaluated for empirical acceleration; the theoretical statement does not assert a Halpern-specific acceleration rate.

> The revised reference operation does not solve an entire factor-matrix NNLS subproblem to optimality. It performs one unaccelerated cyclic pass over the factor columns, using the closed-form nonnegative quadratic minimizer for each column. The finite inner work used to generate Halpern trial points is separate from this reference operation. Removing the reference safeguard would remove a hypothesis of the present convergence argument, so the unsafeguarded variant is not covered by the theorem.

### Reviewer 4, Comment 2: local minimality and relevant literature

> We agree that first-order stationarity is weaker than local minimality. Strict-saddle avoidance and second-order convergence results are available for certain gradient, block-coordinate, and alternating-minimization methods, including the results of Lee et al. and Li, Zhu, and Tang. Those results impose assumptions on the objective landscape and on the iteration mapping that have not been established for our nonnegative, projected, history-dependent Halpern method. We therefore restrict the claim to first-order stationarity of checkpoint accumulation points of the regularized problem. Neither local or global optimality nor convergence of the complete sequence is asserted.

### Reviewer 4, Comment 9: what the reference sweep computes

> We have replaced the expression “exact BCD sweep” with an explicit definition of the unaccelerated reference sweep. Its blocks are the Nκ factor columns, visited once in a fixed cyclic order using the most recently updated factors. Each column subproblem is a strongly convex nonnegative quadratic with a closed-form minimizer. Consequently, no iterative stopping tolerance is needed in the reference sweep, and no exact minimization of an entire factor matrix is assumed. The proof has been rewritten for this reference map rather than retaining the earlier full-factor argmin assumption. We also explicitly define U_k as the tuple of all factor matrices and distinguish the accepted checkpoint from unchecked intermediate trial iterates.

### Safe wording if asked whether “exact” originally meant “unaccelerated”

> The intended algorithmic distinction is between an accelerated trial and an unaccelerated reference. However, the previous mathematical statement additionally imposed exact factor-block minimization. We have removed that unnecessary requirement and supplied a proof for the explicitly specified reference sweep. Thus the correction is both terminological and mathematical.

## 6. Primary-source links

1. Lee et al. (2016): [PMLR record](https://proceedings.mlr.press/v49/lee16.html), [paper](https://proceedings.mlr.press/v49/lee16.pdf).
2. Panageas & Piliouras (2017): [paper and DOI](https://doi.org/10.4230/LIPIcs.ITCS.2017.2), [PDF](https://drops.dagstuhl.de/storage/00lipics/lipics-vol067-itcs2017/LIPIcs.ITCS.2017.2/LIPIcs.ITCS.2017.2.pdf).
3. Lee et al. (2019): [journal record](https://link.springer.com/article/10.1007/s10107-019-01374-3), [author preprint](https://arxiv.org/pdf/1710.07406).
4. Song, Shen & Shi: [author-uploaded record](https://optimization-online.org/2017/11/6343/), [PDF](https://optimization-online.org/wp-content/uploads/2017/11/6343.pdf).
5. Li, Zhu & Tang (2019): [PMLR record](https://proceedings.mlr.press/v97/li19n.html), [paper](https://proceedings.mlr.press/v97/li19n/li19n.pdf).
6. Attouch, Bolte & Svaiter (2013): [author PDF](https://bolte.perso.math.cnrs.fr/MPA.pdf), [author-uploaded record](https://optimization-online.org/2010/12/2864/).
7. Bolte, Sabach & Teboulle (2014): [author PDF](https://ssabach.net.technion.ac.il/files/2022/03/BST2014.pdf).

## 7. BibTeX entries

预印本的页码与作者 PDF 内部页码仅用于定位，上表不应被直接当成正式出版物页码。Song 等人的条目按所核查的作者上传稿列为预印本，不虚构出版卷期。

```bibtex
@inproceedings{LeeSJR2016,
  author    = {Jason D. Lee and Max Simchowitz and Michael I. Jordan
               and Benjamin Recht},
  title     = {Gradient Descent Only Converges to Minimizers},
  booktitle = {Proceedings of the 29th Annual Conference on Learning Theory},
  series    = {Proceedings of Machine Learning Research},
  volume    = {49},
  pages     = {1246--1257},
  year      = {2016},
  url       = {https://proceedings.mlr.press/v49/lee16.html}
}

@inproceedings{PanageasPiliouras2017,
  author    = {Ioannis Panageas and Georgios Piliouras},
  title     = {Gradient Descent Only Converges to Minimizers:
               Non-Isolated Critical Points and Invariant Regions},
  booktitle = {8th Innovations in Theoretical Computer Science Conference},
  series    = {Leibniz International Proceedings in Informatics},
  volume    = {67},
  pages     = {2:1--2:12},
  year      = {2017},
  doi       = {10.4230/LIPIcs.ITCS.2017.2},
  url       = {https://doi.org/10.4230/LIPIcs.ITCS.2017.2}
}

@article{LeeEtAl2019,
  author  = {Jason D. Lee and Ioannis Panageas and Georgios Piliouras
             and Max Simchowitz and Michael I. Jordan and Benjamin Recht},
  title   = {First-order methods almost always avoid strict saddle points},
  journal = {Mathematical Programming},
  volume  = {176},
  number  = {1--2},
  pages   = {311--337},
  year    = {2019},
  doi     = {10.1007/s10107-019-01374-3},
  url     = {https://link.springer.com/article/10.1007/s10107-019-01374-3}
}

@misc{SongShenShi2017,
  author = {Enbin Song and Zhubin Shen and Qingjiang Shi},
  title  = {Block Coordinate Descent Almost Surely Converges to a
            Stationary Point Satisfying the Second-order Necessary Condition},
  year   = {2017},
  note   = {Author-uploaded preprint, Optimization Online},
  url    = {https://optimization-online.org/2017/11/6343/}
}

@inproceedings{LiZhuTang2019,
  author    = {Qiuwei Li and Zhihui Zhu and Gongguo Tang},
  title     = {Alternating Minimizations Converge to Second-Order
               Optimal Solutions},
  booktitle = {Proceedings of the 36th International Conference
               on Machine Learning},
  series    = {Proceedings of Machine Learning Research},
  volume    = {97},
  pages     = {3935--3943},
  year      = {2019},
  url       = {https://proceedings.mlr.press/v97/li19n.html}
}

@article{AttouchBolteSvaiter2013,
  author  = {Hedy Attouch and J{\'e}r{\^o}me Bolte and Benar Fux Svaiter},
  title   = {Convergence of descent methods for semi-algebraic and tame
             problems: proximal algorithms, forward--backward splitting,
             and regularized {Gauss--Seidel} methods},
  journal = {Mathematical Programming},
  volume  = {137},
  number  = {1--2},
  pages   = {91--129},
  year    = {2013},
  doi     = {10.1007/s10107-011-0484-9},
  url     = {https://bolte.perso.math.cnrs.fr/MPA.pdf}
}

@article{BolteSabachTeboulle2014,
  author  = {J{\'e}r{\^o}me Bolte and Shoham Sabach and Marc Teboulle},
  title   = {Proximal alternating linearized minimization for nonconvex
             and nonsmooth problems},
  journal = {Mathematical Programming},
  volume  = {146},
  number  = {1--2},
  pages   = {459--494},
  year    = {2014},
  url     = {https://ssabach.net.technion.ac.il/files/2022/03/BST2014.pdf}
}
```
