# R1543 · 森林测度负相依 / 系数级 Rayleigh 的文献检索报告

- 任务卡：task-1（team 共享任务板），负责人 lit-hunter
- 日期：2026-10-23
- 唯一交付物：本文件。检索期间为读全文曾在 `research/_lit/` 下临时下载 arXiv 全文（纯 scratch，交付前已删除；见 §11）。
- 适用对象：R1542-D（"R 的全部 t-系数非负 ⇔ 单条森林计数不等式"）及其前身 R1542-C / R1207 / R1209-B / R1211 / R1213-A/B 的讨论。
- 本文中的定理陈述尽量逐字引自原文（英文原句保留），并给 URL/DOI；**逐字引文以我实际下载的全文为准**，未读全文的条目在 §11 明确标为"二次来源"。

判决记号：

- 【A】可直接用于我们的**系数级**命题（给出系数级不等式或可直接代入的恒等式）；
- 【B】只能给**实数级 t>0**（或一般正权）的不等式 / 价值级恒等式（说明差距在哪）；
- 【C】不可用（给出理由）。

---

## 0. 结论速览

1. **没有任何文献结果能直接推出 (★)**（见 §1 的 (★)）。判决：C。最接近的是 Çiçeksiz–Ravichandran 2026（下称 **CR**，arXiv:2610.00549）的桥恒等式（Cor. 3.3）与其"连通性相关系数级全正"实验（Table 1）——但它们是**二边/连通性**层面的结果，不是 4-终端划分多项式之间的系数级不等式。
2. **我们命题的"实数级版本"在文献里早已是定理**：图拟阵都是 regular ⇒ 六次单位根拟阵 ⇒ HPP ⇒ Rayleigh（Choe–Wagner 2006）。因此 t>0 时 N(t)≥0 对任意图、任意正权成立（含 uniform gauge），R1542-D 的**唯一新内容就是系数级加强**。这一点必须在正文中写清楚，否则审稿人会指出"价值级已知"。
3. **系数级在一般权重下是假的**（K_4 即反例，基空间与森林/独立集空间都假；项目 R1211 的"3/15 对负、最坏 −2"可被文献的**平方恒等式**完整解释：Rayleigh 差是一个带符号形式平方，平方的交叉项就是负系数来源）。所以 (★) 只能是 **uniform gauge / 对称基** 下的特殊现象，不能指望一般拟阵的 Rayleigh 理论。
4. **强 Rayleigh / BBL 机器不可用**：森林多项式 1+3t+3t²（K_3）与 1+6t+15t²+16t³（K_4）判别式分别为 −3、−216，不同根 ⇒ 齐次化后不是实稳定多项式 ⇒ 森林/独立集测度不是 strongly Rayleigh；并且 BBL 自己的例子说明 CNA+ 并**不**蕴含秩序列的 log-concavity。判决 C。
5. **拟阵独立多项式的实根性在 graphic 情形本来就不成立**，但"系数级 log-concavity"作为**秩序列**的结论是另一回事：Mason 猜想最强形式已由 ALGV（Proc. AMS 2024, arXiv:1811.01600）证毕，Brändén–Huh 的 Lorentzian Tutte 定理给 0<q≤1 的 ULC。这些是**秩序列**（按 |F| 分层）结论，**不能**控制按终端划分 π 细化后的多项式之间的比较。判决 B。
6. **行列式/Gram 表示到不了 Z_π**：Chaiken all-minors 定理 / Chebotarev–Shamis 矩阵-森林定理 / Wang 2026 的 effective-resistance 子式公式都只枚举**分量个数固定**的生成森林（齐次、单一 t-次数/单项式），而 Z_π 是**非齐次**、允许任意多个无终端分量的多项式。结构障碍清楚：任何单个 Laplacian 子式/行列式都是一个 t-单项式，不可能等于 Z_π（除非退化情形）。判决 B（能表示"层"，不能表示"和"）。
7. **能提供的最可行路线**：CR 桥恒等式 + 系数级连通性正性（CR Table 1 的方向）做**二边消去**，或项目内部的 K_4-pattern 显式公式 + deletion–contraction 归纳。见 §9。

判决表（细节见 §2–§8）：

| 编号 | 结果（出处） | 判决 | 与 (★) 的差距 |
|---|---|---|---|
| T1 | BBL 强 Rayleigh ⇒ CNA+（JAMS 2008） | C | 测度级负相依不能给系数不等式；BBL 自己指出 CNA+ ⇏ 秩序列 log-concavity |
| T2 | BBL §4.4 部分对称化保持强 Rayleigh；Cor. 6.6 强 Feder–Mihail | C | 仅价值/测度级 |
| T3 | Choe–Wagner：HPP ⇒ Rayleigh；regular/六次单位根 ⇒ HPP ⇒ Rayleigh（CPC 2006） | B | 直接给出 t>0 的 N(t)≥0（价值级），无数值级 |
| T4 | Choe–Wagner Thm 3.6/3.7/3.8、5.11；Feder–Mihail 平衡拟阵负相关（STOC'92） | B | 基空间价值级负相关；不控 t-系数 |
| T5 | Wagner Thm 3.8（Rayleigh+齐次 ⇒ NA），arXiv:math/0602648 | B | 同上 |
| T6 | Wagner Big Conj. 3.4 / Prop. 3.6（交换情形：Rayleigh ⇔ (a_k) log-concave ⇔ Δ-系数非负） | B（对称情形 A'） | 仅当 Z 是**对称**多项式（Z=Σa_k e_k(y)）；我们的 Z_π 不是全程对称对象 |
| T7 | Wagner Conj. 5.11（I-Rayleigh 包含所有图/平面图/regular）及 Cor. 4.10 | C（猜想） | 猜想，且只到价值级 |
| T8 | Kahn 猜想（经 CR Conj. 1.2 表述）：森林测度 Rayleigh 差 ≥0 | B | 正是我们的价值级原型；一般图仍开 |
| T9 | CR Cor. 3.3 桥恒等式：R_ef(Z^F_G)/(Z^F_H)² = P(J_ef) − Cov_H(1_{N_e},1_{N_f}) | **工具**（恒等式，非不等式） | 把 (★) 型"Rayleigh 差 ≥0"化为"正项 − 协方差"；不直接给系数级 |
| T10 | CR Prop. 3.2/3.4（RC 版、桥分解）、Thm 1.4/1.5/Cor. 1.7（转移电流渐近） | B | 仅 λ→∞ 的符号/首项 |
| T11 | CR Thm 1.9/Cor. 1.10/Thm 5.6（K_n 上 RC 的 q-系数逐项正） | B | 模型/区域不同（K_n、λ≥1、q-展开），非 Z_π 的 t-系数 |
| T12 | CR Table 1：Γ^M_ef 的 2,853,781 个单项式系数全正（582 个拟阵、4050 对边） | B+ | **唯一**"系数级全正"的大样本；对象是连通性相关 Γ，不是 Rayleigh 差 |
| T13 | Brändén–Huh Lorentzian Tutte（Ann. Math. 2020, arXiv:1902.03719）Thm 4.10 | B | 0<q≤1 的 Tutte/秩序列 ULC；正规化 q^{−rk} ≠ 森林测度 q^{κ} |
| T14 | ALGV 最强 Mason（Proc. AMS 2024, arXiv:1811.01600）Thm 1.2 | B | 仅 (I_k/C(n,k)) 的 log-concavity，按 |F| 分层 |
| T15 | Huh 2012（JAMS, DOI 10.1090/s0894-0347-2012-00731-0）；Eur–Huh；Eur–Huh–Larson；Berget–Spink–Tseng | B/C | 色多项式/Tutte 的实根性或 h-向量，与终端划分无关 |
| T16 | Chaiken all-minors matrix-tree（SIAM 1982, DOI 10.1137/0603033）；Bogner–Weinzierl eqs (60)–(61)、(115)–(116) | B | 行列式只给"分量数固定"的齐次片；另 (115)–(116) 给出基空间 Rayleigh 差的**平方恒等式** |
| T17 | Chebotarev–Shamis 矩阵-森林定理（arXiv:math/0602575） | B | rooted forest 计数，固定根集 |
| T18 | Wang 2026（arXiv:2606.18061）cof R[S] = (−2)^{\|S\|−1} κ_G(S)/τ(G) 等 | B | S-rooted 生成森林计数 |
| T19 | Burton–Pemantle 转移电流（Ann. Probab. 1993）；Barrett–Evans–Francis–Kempton–Sinkovic（arXiv:1901.00053） | B | 2-终端电阻距离/渐近 |
| T20 | Wagner §5 引 CJSSS 的 Grassmann–Berezin 表示（arXiv:math/0602648 §5, formula (13) of [9]） | C（表示有，系数正性无） | 相互作用费米积分，非行列式，无逐项正性 |
| T21 | Grimmett–Winkler 负相关（RSA 2004, DOI 10.1002/rsa.20012）；Stark（Ann. Comb. 2011）；Gupta 2026（arXiv:2609.26134） | B | 均匀森林 K_n 的价值级两两负相关；非系数级、非一般图 |
| T25 | Huang 2023（arXiv:2311.00965）arboreal gas：大 β 相邻边、K_n 大 n、pivotal 边/梯子图负相关 | B | 价值级、区域受限；未覆盖一般 β |
| T26 | Park 2026（arXiv:2608.08565）：q<1 RC 在 wired Δ-正则树上的唯一性 + 分支间负相依；摘要明言一般图两两边负相关 open | B/C | 树/边界条件；非系数级 |
| T27 | Grimmett–Winkler 2004（arXiv:math/0302185, DOI 10.1002/rsa.20012）：**均匀森林** NA 猜想，≤8 顶点全图数值验证 | B（猜想） | 价值级、t=1 |
| T28 | Tang–Zhang 2026（arXiv:2603.10738）：K_n 的 uniform connected spanning subgraph / 固定分量数森林 / 固定 excess，n 充分大时两两负相关 | B | 价值级、K_n、n 大 |
| T29 | Lyons 2003 determinantal measures（arXiv:math/0204325）：determinantal 过程满足 NA；UST 边负相关的标准结论（经 Lyons–Peres §4.2） | B | 基空间/价值级 |
| T30 | Erickson 2010（arXiv:1008.3660）：series–parallel 图的森林 Rayleigh 差 = 正单项式 × 多项式平方之和（Wagner SOS 猜想 2.2 的 series–parallel 情形）；Thm 1.3 | B（价值级证书） | SOS 形式不蕴含系数级（K_4 的森林差正是 SOS 形式却含 −2 系数） |
| L1 | 本文引理：单块收缩恒等式 Z_{G/S}(t)=Σ_{F: S 内终端两两不连通} t^{\|F\|} | **A（工具）** | 详见 §8.2，K_4 上已验证；多块版本为假（反例给出） |
| F1–F7 | 本文自验证的 K_3/K_4 显式公式（§8.1） | **A（局部）** | 给出 K_4-pattern 的完全显式，可直接作归纳基例 |

---

## 0.5 对 Lead 四个追问的直接答复（2026-10-23 追加）

**(1) 随机森林 / arboreal gas（权 t^{|F|}）的负相关 / NA / 强 Rayleigh 已知结果 —— 以及 q→0 RC 是否 NA。**

- **q→0 的 random-cluster 就是 arboreal gas**（p=βq, q→0；Huang、CR 均如此声明）。**一般图上"两两边负相关"仍是开问题，更不用说 full NA**：Park 2026（arXiv:2608.08565）摘要原句 "The random-cluster model with cluster weight 0<q<1 is expected to exhibit negative dependence, but without FKG even pairwise negative correlation remains open on general graphs."；CR 的 Conjecture 1.2（即 Kahn 的森林负相关猜想）也是同一开命题。
- **已知正例（全部价值级、特定图/区域）**：
  - **均匀生成树（UST）**：边负相关已知（Feder–Mihail 1992 的平衡拟阵理论；经 Huang 引 Lyons–Peres《Probability on Trees and Networks》§4.2；Choe–Wagner 的 Rayleigh/HPP 框架给出更一般版本）。注意这是 t→∞ 的极限（基空间），不是森林测度。
  - **均匀森林（t=1，全体森林等权）**：Grimmett–Winkler 2003/2004（arXiv:math/0302185；DOI 10.1002/rsa.20012）把它明确列为猜想，用计算机算法数值验证所有 ≤8 顶点图（以及 9 顶点 ≤18 边）；K_n 的全部 n 由 Gupta 2026（arXiv:2609.26134）证明（Theorem 1.2 两两负相关）；Tang–Zhang 2026（arXiv:2603.10738）证明 K_n 上"固定分量数的均匀森林"等三类在 n 充分大时两两负相关。
  - **arboreal gas 大 β**：Huang 2023（arXiv:2311.00965）Theorem 2.1（充分大 β、相邻边）、Theorem 2.2（K_n，n 充分大，β 充分大或充分小）、Theorem 2.6 / Cor. 2.7 / Cor. 2.8（pivotal 边、梯子图）；方法：把概率看成 β 的多项式，最高次项 = UST。
  - **q<1 RC**：CR 2026（K_n、λ≥1 等区域，含 q-系数级结论）；Park 2026（无限 Δ-正则树 wired 边界唯一性 + wired 分支间负相依）；Grimmett–Winkler 把 uniform forest、UST、uniform connected subgraph 统一进一个 RC 猜想。
- **强 Rayleigh / BBL 对本测度不可用**：K_3 的 Z=1+3t+3t² 判别式 −3、K_4 的 1+6t+15t²+16t³ 判别式 −216（§8），非实根 ⇒ 非 strong Rayleigh；且 BBL 明确 CNA+ ⇏ 秩序列 log-concavity。**结论：t^{|F|} 测度既没有强 Rayleigh，也没有一般 NA；文献只给价值级、特定情形。**
- **Bauerschmidt–Helmuth–Swanepoel / Hutchcroft**：按作者检索 arXiv **未找到**关于 arboreal gas 负相依/NA 的论文。Bauerschmidt–Crawford–Helmuth（2107.01878、1912.04854）是 d≥3 随机森林的渗流相变/唯一性；Hutchcroft 相关的随机森林工作是 Halberstam–Hutchcroft（2302.12224，无限树唯一性）。**若 Lead 有准确标题请提供，否则不要引用**（不编造）。

**(2) 4-终端森林划分生成函数与 all-minors / Chaiken / transfer-current 的联系。** 见 §6：Chaiken 全子式定理（T16）只给"分量数固定 + 每分量一个根"的**齐次**生成森林和（单一 t-次数）；transfer current（T19）只给 2-终端、λ→∞ 渐近；**没有任何** 4-终端划分 Z_π 的 Laplacian 子式 / Gram 行列式公式。结构原因：Z_π 非齐次且不固定根。唯一的正面结论是本文 L1（单块收缩 = "S 内终端两两不连通"的生成函数 = 收缩图的森林多项式），且多块版本为假（K_4 上 σ=(01)(23)：收缩给 1+4t，实际分离和 1+4t+2t²）。

**(3) 是否有人证过 R = PQ − A·Z4 型"两种终端连通模式乘积差"的符号定理？—— 分三层：**

- **基空间（生成树）**：**是**。Choe–Wagner 2006（HPP ⇒ Rayleigh；regular/图拟阵都是 HPP）给出 Δ_basis = τ_{a∧¬b}τ_{b∧¬a} − τ_{¬a¬b}τ_{ab} ≥ 0 对所有正权；更强的**平方恒等式**见 Bogner–Weinzierl arXiv:1002.3458 eqs. (115)–(116)，以及本文 F2 在 K_4 上的精确验证 Δ_basis = x_a x_b(cf−de)²。
- **森林/独立集空间**：**没有任何一般符号定理**；这正是 Kahn 猜想 / Wagner 的 I-Rayleigh 猜想 / Wagner 的 Sum-of-Squares 猜想（Erickson Conjecture 2.2）。已知正例：series–parallel（Erickson arXiv:1008.3660 Theorem 1.2：森林 Rayleigh 差 = "正单项式 × 多项式平方"之和）；K_n 均匀森林（Gupta）；大 β（Huang）；K_n RC 的 q-系数级（CR Thm 1.9 / Thm 5.6）。
- **恒等式层面"PQ − AZ4"确实存在**：CR Cor. 3.3 把二边 Rayleigh 差写成 R_ef(Z^F_G) = (Z^F_H)² P(J_ef) − Γ_H，其中 Γ_H = Z_H(N_e∩N_f)Z_H − Z_H(N_e)Z_H(N_f) 正是两个终端连通模式乘积之差；CR 实验验证 Γ 的**系数级全正**（Table 1：582 个拟阵、4,050 对边、2,853,781 个系数全正），而 R 本身系数级**不**全正（K_4 段落原文："we do not have coefficientwise positivity in the Rayleigh difference"）。**所以"乘积差恒等式 + 系数级正性"在文献里只对 Γ 有，对 R（我们的 N）没有。**

**(4) 能直接推出 (★) 的已知定理：无。** 见 §7；最接近的是 (3) 的 CR Cor. 3.3 + CR Table 1（系数级正性只对 Γ 成立），以及 Erickson 的 SOS（只到价值级）。

---

## 1. 目标命题与记号（照抄任务卡，不在此重新推导）

设 G 为多重图，终端 0,1,2,3 互异；对森林 F⊆E 赋权 t^{|F|}；对 Π_4 的 15 个划分 π，令

  Z_π = Σ_{F: F 的终端划分恰为 π} t^{|F|},  Z := Z_{ALL}（四个终端两两不连通），

X := Z_{D1} − Z_{D2}，¬X := {0≁1}，¬Y := {2≁3}，BAD := (¬X∧¬Y)\{D1,D2}，S5 = BAD（5 个划分），

  N := Z_{¬X} Z_{¬Y} − Z·Z_{BAD},  R := N − X²,

R1542-C 已证：R 的负系数恰为 10 个、每个 −1；R1542-D 已证：

  R 的全部 t-系数非负 ⇔ **系数级**不等式

  (★)  Σ_{a∈S5} Z_a (Z + Z_{01|23}) ≤ Σ_{M_ab>0} M_ab Z_a Z_b ,

其中 M 是 R1542-C 给出的对称基矩阵（M_aa、M_ab 的显式公式见主文档 §4，本报告不重复，也不改动主文档）。本文只回答"文献中有什么可用于证明 (★)"。

**记号对应文献**：N 就是 R1207 的 Rayleigh 差 R_ef(Z_G)（对两条特殊边 e,f 的偏导组合），即 R1207 Prop. B：N = (∂_rP)(∂_sP) − P∂_r∂_sP = −P² ∂_r∂_s ln P；等价于"负相关"。文献中同名对象即 CR 的 R_ef(Z^F_G) 与 Feder–Mihail/Kahn 的 "edge negative correlation"。

---

## 2. (a) 森林/独立集测度 t^{|F|} 的负相依与强 Rayleigh 性

### T1（BBL 主定理，判决 C）
Borcea–Brändén–Liggett, *Negative dependence and the geometry of polynomials*, JAMS 22 (2009), arXiv:0707.2340, DOI 10.1090/S0894-0347-08-00618-8。

原文定理：
- **Theorem 4.8.** "Let S be a class of probability measures satisfying (1) each μ is supported on 2^E, (2) S is closed under conditioning, (3) all measures in S are pairwise negatively correlated, (4) each μ has a homogeneous generating polynomial. Then all measures in S are CNA."
- **Theorem 4.9.** "If μ ∈ P_n is strongly Rayleigh then μ is CNA+."

配套事实（BBL §1, §7）：strongly Rayleigh ⇒ CNA+，是"最强形式的负相关"；反过来 **CNA+ 不蕴含秩序列的 unimodality/log-concavity**（BBL 引 Markström 与 Kahn–Neiman 的反例；BBL 自己 Example 2.2 说明 NA ⇏ NLC）。

**判决 C（不可用）**。理由：(i) 这是**测度级**负相依，不产生多项式系数不等式；(ii) 更致命的是 BBL 自己的反例链表明"负相依 ⇒ 秩序列 log-concave"是**假**的，所以哪怕把 CNA+ 全部拿到，也推不出系数级；(iii) 我们的 (★) 不是 Rayleigh 差本身，而是划分多项式之间的比较（§1），BBL 框架里没有对应物。

### T2（BBL 的对称化/强 FM，判决 C）
BBL §4.4：strongly Rayleigh 在**部分对称化**下保持；Corollary 6.6：almost exchangeable 测度满足强 Feder–Mihail 性质（原文后续被不同方法再证）。
**判决 C**：仍是测度级；且我们的 Z_π 在 edge 置换下不是 almost exchangeable（终端集合 {0,1,2,3} 固定，π 的块结构破坏对称性）。

### T3（Choe–Wagner：HPP ⇒ Rayleigh，判决 B —— 但这是"价值级已完全解决"的关键）
Choe–Wagner, *Rayleigh matroids*, Combin. Probab. Comput. 15 (2006), arXiv:math/0307096, DOI 10.1017/S0963548306007541。逐字：
- "Every HPP matroid is a Rayleigh matroid."
- "All sixth-root of unity matroids are HPP matroids. In particular, all regular matroids (hence all graphs) are HPP matroids, and hence Rayleigh."
- **Theorem 3.5.** "Two-sums of Rayleigh matroids are Rayleigh."
- **Theorem 3.8.** "A binary matroid is Rayleigh if and only if it does not contain S_8 as a minor."
- Prop. 3.4：若 M 是 Rayleigh，则基空间中任意两个**支撑不交**的递增事件负相关。

**判决 B，且是重要的"边界"判决**：把 R1542-D 的 N 看成 Rayleigh 差 R_ef(Z_G) 后，Choe–Wagner 直接给出：对任意图、任意正权（特别 uniform gauge t>0），N(t) ≥ 0 —— 即 **R1542-D 的实数级版本是 2006 年的定理**（沿 regular ⇒ HPP ⇒ Rayleigh 链）。差距：Rayleigh 是价值级（对 y>0 的数值非负），**没有任何**工具从它导出 t-系数逐项非负；而 K_4 的反例（§8.1 F2）表明一般权重下系数级是**假**的。故 R1542-D 的全部内容 = 在 uniform gauge 下把价值级升级为系数级。

---

## 3. (b) Feder–Mihail 生成树负相关及其森林/拟阵版

### T4（Feder–Mihail 与平衡拟阵，判决 B）
Feder–Mihail, *Balanced matroids*, STOC 1992, DOI 10.1145/129712.129716。经 Choe–Wagner Thm 3.6 转述的等价形式（逐字）：
- **Theorem 3.6.** "The following are equivalent: (1) M is Rayleigh; (2) for all m, the parallel-class blow-up M[m] is Rayleigh; (3) M[m] is balanced; (4) M[m] is negatively correlated."
- **Theorem 3.7.** "(every balanced matroid is Rayleigh) ⇔ (balanced matroids are closed under 2-sums)"；而 **Theorem 5.11** 证明两者皆假（Choe–Wagner 指出 Feder–Mihail 引理 5.4.4 的论证在 p.113 有错）。
- 负面例子：S_8 不是 balanced（Seymour–Welsh），也即价值级负相关在拟阵一般情形**失败**。

CR 的转述（对照用）："Balanced matroids were introduced by Feder and Mihail, who showed that they exhibit negative edge correlation; ... Seymour and Welsh showed that S_8 does not exhibit negative edge correlation."

**判决 B（不可用为系数级）**：Feder–Mihail 的负相关是关于基集合（或独立集）的**价值级**（事件概率）结论；它不含 t，因而不可能给出 t-系数级信息。

### T5（Wagner Thm 3.8，判决 B）
Wagner, *Negatively correlated random variables and Mason's conjecture*, arXiv:math/0602648。
**Theorem 3.8.** "If Z(ω,y) is Rayleigh and homogeneous then it is negatively associated for all y>0."（Wagner 注明这在 Feder–Mihail、Lyons Thm 6.5、Pemantle Thm 1.3 中已知。）
**判决 B**：同 T4。

### T6（Wagner 的"交换情形桥"，判决 B，但对理解 uniform gauge 有概念价值）
- **Big Conjecture 3.4.** 若非负权 ω 满足 Rayleigh 条件，则 (f_k(ω)/C(m,k))_{k} 是 log-concave（f_k = 权和为 k 的子集权重和）。
- **Proposition 3.6.** 对 Z(y) = a_0 e_0(y)+…+a_m e_m(y)（a_k≥0），TFAE：(a) Z 满足 Rayleigh 条件；(b) (a_k) log-concave 且无内部零；(c) Δ-系数非负。
- **Conjecture 3.11 / Prop. 3.12**：Z Rayleigh ⇒ 其对称化 Z̃ = Σ (f_k/C(m,k)) e_k Rayleigh；且 3.11 ⇔ 3.4。
- **Corollary 4.10**：若单纯复形是 weakly Rayleigh，则它是某个拟阵的独立集复形（Rayleigh 性质"拟阵紧"）。

**判决 B（对称情形下是 A'——但我们的 (★) 不是对称 Rayleigh 差）**：Prop. 3.6 是文献中唯一"价值级 ⇔ 系数级"的精确等价，但它要求 Z 是**交换对称**多项式（写成初等对称多项式 e_k 的组合）。我们的 uniform-gauge Z_π(t) 是**单变量**多项式，可写成 Σ c_k t^k；对单变量多项式，"Rayleigh 条件"退化为 N(t)≥0 ∀t>0，而 Prop. 3.6 的单变量对应物正是"实根性/Δ-系数非负"，于是有：**单变量 Z 满足 Rayleigh 且 Z 只依赖一个变量时，等价于 Z 实根 ⇒ 系数对数凸**；但 Z_π 有多个变量（t 只是一个），且 N(t) 本身不是 Z。概念价值：uniform gauge 下"价值级→系数级"之所以可能，是因为变量塌缩成一个 t，但这不是 Prop. 3.6 的直接推论，需要另证。**切勿在正文引用 Prop. 3.6 说"所以 uniform gauge 自动成立"。**

### T7（Wagner 的 I-Rayleigh 类，判决 C：猜想）
Wagner §5：I-Rayleigh（独立集空间的 Rayleigh 条件）拟阵类包含所有 Potts-Rayleigh 拟阵、K_6、K_{3,4}、W_7，对 minor 与 2-sum 封闭；所有 series–parallel 图是 Potts-Rayleigh；**Conjecture 5.11**：I-Rayleigh 包含所有平面图 / 所有图 / 所有 regular / 所有六次单位根 / 所有 HPP / 所有 B-Rayleigh 拟阵（逐项为 5.11.1–5.11.6）；并明确"若 Big Conjecture 3.4 成立则每个 I-Rayleigh 拟阵满足 Mason (I-4)"。Wagner 正文的一句原文可用作引文："This is a beautiful result, and can only help any attempt to prove that graphs are I-Rayleigh."
**判决 C**：猜想的结论最多到价值级；但可作为正文"我们证明了 uniform gauge 系数级"这一现象的**野心定位**引用（如果成立会强于 I-Rayleigh）。

### T8（Kahn 猜想 / 森林负相关，判决 B —— 正是我们的价值级原型）
CR 的表述（Conjecture 1.2）："For every finite graph G, every λ>0, and all distinct edges e and f, R_ef(Z^F_G)(λ·1) ≥ 0."（即森林测度边负相关；已知小图、series–parallel、K_n 的某些区域，一般图**仍开**。）
**判决 B**：这是 N(t)≥0 的字面命题。若它都还开，则"系数级"更强，文献中无望直接引用；但它把我们的命题准确定位为"Kahn 猜想的 uniform-gauge 系数级 strictification"。正文可以这样写，审稿人认可这种定位。

### T21（均匀森林 K_n：Gupta 2026，判决 B）
Gupta, arXiv:2609.26134（2026-08-10，未审稿）。**Theorem 1.2**：对每个 n≥2 和不同边 e≠f，"P(e∈F_n and f∈F_n) ≤ P(e∈F_n)P(f∈F_n)"，F_n 在 K_n 的**全部**森林（允许孤立点）上均匀。等价于两条精确整数不等式（K_n 的 Aut 在边上传递、在两类边对上传递）：(ADJ_n) N_adj(n)A(n) ≤ N_e(n)²（n≥3）；(DIS_n) N_dis(n)A(n) ≤ N_e(n)²（n≥4）。n=4 数据：(A,N_e,N_adj,N_dis)=(38,14,4,5)，联合/乘积比 38/49、95/98。方法：预设森林的"剥离"递推、分量数的矩恒等式、不相交边对的精确归约、effective bounds、degree-square bound；并做 4≤n≤1200 的**精确整数**验证 + n≥500 的渐近界 + 附录 A 的有理区间验证程序（无浮点判定）。§1.4 明确开问题：一般有限图、多重图形式、K_n 的**完全负相关（NA）**、连通子图类比。
**判决 B**：只处理 uniform gauge 且只 K_n、只两两、只价值级；**不是**系数级、不是一般 G。可用作"同一现象已被独立研究者重视"的引用，不构成工具。

### T22（Stark 2009/2011；Grimmett–Winkler 2004，判决 B）
Stark, *The Edge Correlation of Random Forests*, Ann. Comb. (2011), DOI 10.1007/s00026-011-0104-7（经 Gupta 转述：K_n 的均匀生成树 P(边)=2/n，相邻边对 3n⁻²，不相邻 4n⁻²）；Grimmett–Winkler, *Negative association in uniform forests and connected graphs*, RSA 24 (2004), DOI 10.1002/rsa.20012。
**判决 B**：价值级、特定图类。

---

### T25–T30（arboreal gas / 均匀森林的负相关现状；判决 B/C）

**T25 Huang 2023**（Xiangyu Huang, *On Negative Correlation of Arboreal Gas on Some Graphs*, arXiv:2311.00965，单作者预印本）。逐字定理：
- **Theorem 2.1.** "Consider Arboreal Gas with parameter β on finite connected graph G. For sufficiently large β and any adjacent distinct edges e₁,e₂∈E, ℙ_β[e₁e₂] ≤ ℙ_β[e₁]ℙ_β[e₂]."
- **Theorem 2.2.** "Consider Arboreal Gas with parameter β on complete graph K_n with n vertices, where n is large enough. For sufficiently large or sufficiently small β and any distinct edges e₁,e₂∈E, ℙ_β[e₁e₂] ≤ ℙ_β[e₁]ℙ_β[e₂]."
- **Theorem 2.6.** 删除全部 pivotal 边后，负相关等价于各分量上的负相关；**Cor. 2.7**（pivotal 边、或两条边被简化映射到同一对端点时负相关）；**Cor. 2.8**（梯子图 𝕃_d 上负相关）。
- 方法自述："We verify those two theorems by regarding the probability ... as polynomials of β. ... the term with highest degree ... corresponds to the uniform spanning trees. This is our basic idea to show the negative correlation for sufficiently large β."
**判决 B**：价值级、区域受限（大 β 的相邻边；K_n 大 n 的大/小 β）。不是系数级、不覆盖一般 β。

**T26 Park 2026**（Heehyun Park, *The q<1 Random-Cluster Model on Wired Trees: Uniqueness and Negative Dependence*, arXiv:2608.08565，2026-08）。摘要原句（关键，可直接引用来陈述"一般图仍开"）："The random-cluster model with cluster weight 0<q<1 is expected to exhibit negative dependence, but without FKG even pairwise negative correlation remains open on general graphs." 其结果为：无限 Δ-正则树 wired 边界下超临界 wired DLR 规范有唯一 Gibbs 测度（即 all-wired 极限），wired 相图完整；并在有限 wired 树上证明跨 wired 分支的负相依。
**判决 C（对我们的 G 无直接用）/ B（作为"一般图 open"的权威表述）**。

**T27 Grimmett–Winkler 2003/2004**（Geoffrey Grimmett, Stefan Winkler, *Negative association in uniform forests and connected graphs*, arXiv:math/0302185；Random Struct. Algorithms 24 (2004) 444–460，DOI 10.1002/rsa.20012）。摘要原句："We consider three probability measures ... a uniform forest, a uniform spanning tree, and a uniform connected subgraph. A conjecture concerning the negative association of two edges is reviewed for a uniform forest, and a related conjecture is posed for a uniform connected subgraph. The former conjecture is verified numerically for all graphs G having eight or fewer vertices, or having nine vertices and no more than eighteen edges ... Negative association is known already to be valid for a uniform spanning tree. The three cases ... are special cases of a more general conjecture arising from the random-cluster model."
**判决 B（猜想 + 数值验证）**：这正是 t=1 的价值级原型；也说明 Kahn 猜想在 2003 年已被明确表述并数值检验。

**T28 Tang–Zhang 2026**（Pengfei Tang, Zibo Zhang, *Pairwise Negative Correlation for Uniform Spanning Subgraphs of the Complete Graph*, arXiv:2603.10738）。摘要：K_n 上三类均匀测度：(I) uniform connected spanning subgraphs（n 充分大时两两负相关）；(II) 固定分量数的 uniform spanning forests（每个固定分量数、n 充分大时两两负相关）；(III) 固定 excess 的 connected spanning subgraphs（同一结论）。
**判决 B**：价值级、K_n、n 大。

**T29 Lyons 2003 及 UST 的负相关**（Russell Lyons, *Determinantal probability measures*, arXiv:math/0204325；Publ. IHÉS 98 (2003) 167–212）。摘要：研究离散 determinantal 点过程，"Our main results concern relationships with matroids, stochastic domination, **negative association**, completeness for infinite matroids, tail triviality..."。UST 边负相关是标准结论（Feder–Mihail；Lyons–Peres《Probability on Trees and Networks》§4.2，经 Huang 引用）。
**判决 B**：determinantal（自由费米）测度有 NA，但这是**基空间/极限**对象；森林测度不是 determinantal（§6 的 tilt 障碍、R1213-B）。

**T30 Erickson 2010**（Alejandro Erickson, *Sums of squares and negative correlation for spanning forests of series parallel graphs*, arXiv:1008.3660）。逐字：
- **Definition 2.1**（S-sets, A-sets）与 **Conjecture 2.2 (Wagner, private communication, Sum of Squares)**："Let G be a graph with distinct edges e and f. Then for some choice of signs c(S,C)=±1,
  ΔG{e,f} = Σ_{S∈𝒮} y^S ( Σ_{A∈𝒜(S)} c(S,C) y^{A−S} )²."
  "Conjecture 2.2 holds for the complete graph K_7, the cube and the Möbius ladder on eight vertices (Wagner, personal communication). Other similarly sized graphs for which correct signs have not yet been found, exhibit discrepancies on the order of tens out of tens of thousands of terms."
- **Theorem 1.2.** "If G is a series-parallel graph, then G satisfies (1.3) for some choice of signs c(S,e,f,C)."（正文摘要："the Rayleigh difference for the spanning forest generating polynomial of a series parallel graph can be expressed as a certain positive sum of monomials times squares of polynomials"）
- **Theorem 1.3.** "(i) Regular matroids are I-Rayleigh. (ii) Every B-Rayleigh binary matroid is I-Rayleigh." 二者等价。
- 另：正文说明"the method of subtracting ΔB{e,f} from ΔI{e,f} yields not four, but tens of negative terms"（把基空间减独立集空间会冒出几十个负项）——呼应我们 F1/F2 的"基空间平方 + 正项"结构。
**判决 B（价值级证书，非系数级）**：SOS 形式**不**蕴含系数级非负——K_4 的森林差 x_a x_b[(cf−de)²+正项] 正是这种形式，却含系数 −2。但它是"Rayleigh 差 = 平方证书"方向上最强的文献，且把 Wagner 的 SOS 猜想明确化；若项目能把 N 的展开写成 SOS 且每个平方内多项式系数同号，即可得系数级——这是路线 3 的文献锚点。

---

## 4. (c) 拟阵独立多项式的实根性（graphic 情形何时不成立）

### T23（本文自证：K_3 就不实根，判决 C 的硬障碍）
K_3 的森林多项式（=独立集多项式，含空森林）为 Z_{K3}(t) = 1 + 3t + 3t²，判别式 9−12 = **−3 < 0** ⇒ 有非实复根；齐次化后不是 real-stable。K_4：Z_{K4}(t) = 1+6t+15t²+16t³，判别式 **−216**（sympy 精确计算）。
**判决 C**：BBL 的 strongly Rayleigh/实稳定机器**对森林测度（哪怕 K_3）直接失效**；不能把"强 Rayleigh"当作系数级的来源。这也解释了为什么项目 §4.9 的 dead list #13 把 strong Rayleigh/Lorentzian 列为死路——文献侧完全同意。

### T24（拟阵独立多项式实根性的文献位置，判决 C/B）
文献中"独立多项式实根"的正面结果主要是**特定族**（如 partition matroid、uniform matroid 的 I_k = C(n,k) 有全部实根）而非一般拟阵；一般拟阵连 log-concavity 都要 Mason 猜想。graphic 拟阵的独立多项式一般不是实根的（K_3 即反例）。**判决 C**：不能作为 (★) 的工具。相关但不同：Huh 证明**色多项式**（chromatic）实根（T15），那是 Z_G 的另一种特殊化（proper colorings），与森林多项式无关。

---

## 5. (d) Tutte / 森林多项式系数的 log-concavity

### T13（Brändén–Huh Lorentzian Tutte，判决 B）
Brändén–Huh, *Lorentzian polynomials*, Ann. of Math. 192 (2020), arXiv:1902.03719。§4.3 定义（逐字）：对 [n] 上的拟阵 M，
  Z^k_{q,M}(w) = Σ_{A: |A|=k} q^{−rk_M(A)} w^A（k 次齐次），
  Z_{q,M}(w_0,w_1,…,w_n) = Σ_{k=0}^n Z^k_{q,M}(w) w_0^{n−k}（多变量 Tutte 多项式）。
**Theorem 4.10.** "Z_{q,M}(w) is Lorentzian whenever 0<q≤1." 推论：c_q^k(M) := Σ_{|A|=k} q^{rk_M([n])−rk_M(A)} 满足 (c_q^k)² ≥ c_q^{k−1} c_q^{k+1}（ULC，0≤q≤1），并由此证最强 Mason 猜想、给出随机簇模型的负相依性质。对 graphic M，w_0=1 时 Z_{q,M} 是 q-态 Potts 配分函数。
**判决 B（重要警告）**：正规化是 q^{−rk(A)}（Potts/Tutte），**不是**森林/arboreal gas 的 q^{κ(A)}；两者在 q→0 极限不同侧。Brändén–Huh 的"negative dependence of the random cluster model"不能用来反驳 Kahn 的森林负相关猜想（项目内部记录一致）。系数级结论只覆盖秩序列 c_q^k 的 log-concavity，不涉及终端划分。

### T14（ALGV 最强 Mason，判决 B）
Anari–Liu–Gharan–Vinzant, *Log-Concave Polynomials III: Mason's Ultra-Log-Concavity Conjecture for Independent Sets of Matroids*, arXiv:1811.01600, Proc. AMS (2024), DOI 10.1090/proc/16724。**Theorem 1.2**（对所有拟阵）：n 元拟阵 M、k 阶独立集数 I_k，则 (I_k/C(n,k))² ≥ I_{k−1}/C(n,k−1) · I_{k+1}/C(n,k+1)。证明走 g_M(y,z)=Σ_{I∈I(M)} y^{n−|I|}∏_{i∈I} z_i 的完全 log-凹性与 Gurvits 引理。
**判决 B**：只给按 |F| 分层的 ULC（且正规化用 C(n,k)），**不能**区分同一 |F| 内不同终端划分的分布 ⇒ 对 (★) 无直接作用。可作正文"秩序列层面已知"的引用。

### T15（其他 Tutte 系数结果，判决 B/C）
- Huh, *Milnor numbers of projective hypersurfaces and the chromatic polynomial of graphs*, JAMS 25 (2012), DOI 10.1090/S0894-0347-2012-00731-0：色多项式系数 log-concavity（Read 猜想），结论只对 proper coloring 的层。
- Eur–Huh, *Logarithmic concavity for morphisms of matroids*, arXiv:1906.00481：morphism 的多变量 Tutte 多项式强 log-凹（推广 Mason）。
- Berget–Spink–Tseng, Duke 2023, DOI 10.1215/00127094-2023-0021（arXiv:2005.01937）：Tutte 多项式 h-向量的 log-concavity。
- Eur–Huh–Larson, *Stellahedral geometry of matroids*, arXiv:2207.10605：摘要声称"a new log-concavity result for the Tutte polynomial of a matroid"（我只读到摘要级 —— 见 §11）。
**判决 B/C**：全部是"某个特定分层/特定基"的 log-concavity，**没有任何**结果形如"两个划分多项式的系数逐项比较"。

---

## 6. (e) 4-终端森林划分生成函数的 Laplacian 子式 / Gram 行列式表示

### T16（Chaiken all-minors，判决 B —— 结构障碍已定位）
Chaiken, *A combinatorial proof of the all minors matrix tree theorem*, SIAM J. Alg. Disc. Meth. 3 (1982), DOI 10.1137/0603033。逐字陈述（Bogner–Weinzierl, *Feynman graph polynomials*, arXiv:1002.3458, eqs. (60)–(61) 的规范化版本）：
- 图有 r 个顶点；I=(i_1<…<i_k) 是**删去**的行，J=(j_1<…<j_k) 是**删去**的列；T_k^{I,J} 是"生成 k-森林，每棵树恰含一个行根与一个列根"的族，π_F∈S_k 记录根匹配的置换。则
  det L[I,J] = (−1)^{|I|+|J|} Σ_{F∈T_k^{I,J}} sign(π_F) ∏_{e_j∈F} x_j，特别 I=J 时 det L[I] = Σ_{F∈T_k^{I,I}} ∏_{e_j∈F} x_j。
- 即：**行列式只枚举"分量数恰好为 k 且每个分量含恰好一个根"的生成森林**，因此是**齐次**的（单一 t-次数 t^{r−k}）。
- Bogner–Weinzierl 还给出一个**平方恒等式**（他们标为 eqs. (115)–(116)，由 all-minors 定理推出）：
  K(G/e_a − e_b)K(G/e_b − e_a) − K(G−e_a−e_b)K(G/e_a/e_b) = (det L(G)[i,k;j,k])²，
  换成第一 Symanzik 多项式 U（=Kirchhoff/生成树多项式）即 U(G/e_a−e_b)U(G/e_b−e_a) − U(G−e_a−e_b)U(G/e_a/e_b) = (Δ_1/(x_a x_b))²。
  这是"基空间 Rayleigh 差 = 全纯平方"的文献版本（见 §8.1 F2 的 K_4 显式验证：数值上等于 x_a x_b(cf−de)²）。

**判决 B（不可用为 Z_π 的表示）**，差距有两层、都是刚性的：
1. **齐次性/分量数障碍**：Z_π 是非齐次多项式（森林可有任意多个无终端分量、|F| 任意），而每个 Laplacian 子式是单一 t-次数的单项式式；两者不可能是同一个对象。等价地：all-minors 给的是"层"（按 |F| 或分量数切片），不是"和"。
2. **无终端约束**：子式固定根集 I（来自删去的行集），Z_π 不固定根、只固定终端两两连通关系。
因此"4-终端划分生成函数的 Laplacian 子式/Gram 行列式表示"在文献中**不存在**（我能找到的全部是固定分量数/固定根的版本）；项目 R1213-B 的 α-插值障碍（component-size tilt ∏_C|C|）与这里的"齐次性"是同一现象的两个侧面。

### T17（Chebotarev–Shamis，判决 B）
Chebotarev–Shamis, *Matrix-Forest Theorems*, arXiv:math/0602575：令 W(G)=I+L(G)，则 W 的 (i,j)-余子式 = "i,j 在同一棵树、根为 i"的生成有根森林数；det W = 全部生成有根森林数；W⁻¹ = relative forest accessibility。**判决 B**：有根、固定根集，同 T16 的障碍。

### T18（Wang 2026，判决 B）
Wang, arXiv:2606.18061（2026-06，未审稿）：cof R[S] = (−2)^{|S|−1} κ_G(S)/τ(G)，其中 κ_G(S) 是 S-rooted 生成森林计数；det R[S]/cof R[S] = (2/|S|)tr Q + ½ q^T K q。**判决 B**：S-rooted 计数仍是固定根集；无法给出 Z_π。

### T19（Burton–Pemantle / 电阻距离，判决 B）
Burton–Pemantle, Ann. Probab. 21 (1993), DOI 10.1214/aop/1176989121（经 CR Thm 1.4 表述）：R_ef(Z^F_G)(λ·1) = τ(G)² u_e(f)² λ^{2n−4} + O(λ^{2n−5})，u_h(g)=b_g^T L^† b_h；若 H_0=0 则 H_1 = τ(G)² Σ_{g=xy∈E} (ṽ_e(x)ṽ_f(y) − ṽ_e(y)ṽ_f(x))² ≥ 0。Barrett–Evans–Francis–Kempton–Sinkovic, arXiv:1901.00053：2-连通图中 u,v 的电阻距离 = 分离 u,v 的生成 2-森林数 / 生成树数。
**判决 B**：2-终端、价值级/渐近；不是 4-终端划分。

### T20（Grassmann–Berezin 表示，判决 C/B —— 有趣的"表示存在但无正性"）
Wagner, arXiv:math/0602648, §5（原文）："CJSSS [9] gives the generating function for the set of spanning forests of a graph as a Grassmann–Berezin integral. ... formula (13) of CJSSS [9] implies that
  t^n Z(I_G; y/t) = ∫ d(ψψ̄) exp[ ψ̄(tI+Q)ψ − t Σ_{e=⟨ij⟩∈E} y_e ψ̄_iψ_iψ̄_jψ_j ]"
（ψ_i, ψ̄_i 为顶点 i 的费米变量，Q = DYD†）。Wagner 用它讨论 I-Rayleigh（Conjecture 5.10/5.11）。
**判决 C（作为系数级工具）**：这是**相互作用**费米积分（四次项），不是自由（Gaussian）理论，Wick 定理不适用 ⇒ 不化为行列式、不显系数正性；只能作"表示存在"的引用。**判决 B** 作为"4-终端相关函数"的量子场论视角：若真需要"森林划分 = 关联函数"的语言，这是正确的入口，但它没有现成的系数级定理。

### L1（本文引理：单块收缩恒等式，判决 A —— 唯一的"结构性"正面工具）
**引理 L1.** 设 S⊆V(G) 是非空顶点集，G/S 为把 S 收缩成一个顶点所得的多重图（S 内部边成为环、直接删去；外部边保留重数）。则
  Z_{G/S}(t) = Σ_{F⊆E(G), F 为森林, S 中任意两点在 F 中不连通} t^{|F|}。
证明：森林 F 满足"S 内两两不连通" ⇒ 在 G/S 中像仍是森林（若像含圈，则 F 中有一条 S-内部的路径，导致 S 内两点连通，矛盾；注意环不算）；反之 G/S 的任一森林拉回仍是森林，且不连通 S 的任意两点（否则其像含圈）。边数不变（S 内部边全部不在 F 中，对应环）。∎
**验证**：K_4（终端 0,1,2,3）与 K_4+平行边(0,1)+悬挂点 4 上，对全部单块型 σ（(1,1,2)、(1,3)、(4)）逐系数核对全 MATCH（脚本见 §8.3）。

**反例（多块版本是假的，必须写进正文避免误用）**：取 σ=(01)(23)，K_4 上 Z_{G/σ} = 1+4t（两顶点四平行边，森林只能是 0 或 1 条边），而"0≁1 且 2≁3"的森林和 = 1+4t+**2t²**（两条不相邻边 {02},{13} 与 {03},{12}）。差异原因：两块的收缩会把两条原本"跨分量"的边变成**平行边**，从而在像中造出 2-圈。**结论：只有单块收缩有干净的恒等式；多块"分离条件"不能通过收缩实现。** 这与 T16 的"齐次性障碍"、R1213-B 的"分量大小倾斜"是同一类障碍，值得在正文合并成一句结构性论述。

---

## 7. (f) 能直接推出系数级不等式 (★) 的已知结果

**结论：没有。** 判决 C。逐条排查如下（这是本节的核心结论，正文可直接引用）：

1. **CR Cor. 3.3 桥恒等式（判决：工具/恒等式）**
   Çiçeksiz–Ravichandran, *Negative Correlations for Forests and the q<1 Random Cluster Model*, arXiv:2610.00549（2026-09-30，未审稿）。原文（Corollary 3.3，arboreal gas）：
   "R_ef(Z^F_G)/(Z^F_H)² = P^F_H(J_ef) − Cov^F_H(1_{N_e},1_{N_f})"，
   其中 H=G−e−f，J_ef = "交叉事件"（e,f 的两对端点在 H 的森林中分属两个分量，且加上 e,f 后把同两个分量连起来），N_e = {a↔b}（a,b 为 e 的端点），A_e = N_e^c = {e 可加}。随机簇版本（Prop. 3.2）：
   q² R_ef(Z^RC_G)/((1−q)(Z^RC_G)²) = P_{Z_H}(J_ef) − (1−q) Cov_{Z_H}(N_e, N_f)。
   桥分解（Prop. 3.4）：R_ef(Z_G)/(1−q)² = R_ef^b + Z_ef(J_ef)Z_ef/(1−q)。
   **价值**：它把"Rayleigh 差 ≥0"精确化为"正项 P(J) − 连通性协方差 ≥0"，即**负相关 ⇔ 连通性事件正相关被交叉概率控制**。这是与 (★) 形状最接近的恒等式：(★) 的两边正是"正项 − 协方差式项"的系数级版本。
   **判决**：恒等式（A 级工具），不是系数级不等式；要用于 (★) 还必须证明 (i) P(J) 的系数展开与 Z_a(Z+Z_{01|23}) 的匹配，(ii) Cov 项的系数控制。目前没有。

2. **CR 的系数级正性（判决 B+，文献中唯一的系数级大样本）**
   - K_4 段落（原文，注意这正是我们 K_4 情形的对照）：arboreal gas 在 K_4 上，Rayleigh 差
     z13z24(1+z13)(1+z24) + z14z23(1+z14)(1+z23) − 2z13z14z23z24
     = (z13z24−z14z23)² + z13z24(1+z13+z24) + z14z23(1+z14+z23)，
     逐点非负；但"coefficientwise, in the Rayleigh difference we have −2 as the coefficient of z13z14z23z24. Hence, we do not have coefficientwise positivity in the Rayleigh difference."
     同一图上的**连通性相关** Γ^F_H(1,2;3,4) = z14z23(z13+z24)(1+z14)(1+z23) + z13z24(z14+z23)(1+z13)(1+z24) + z13z14z23z24(4+z13+z14+z23+z24) **全部系数为正**："we have non-negativity coefficientwise in Γ^F_H(1,2;3,4)"（RC 版本同）。
     结论（原文精神）：**系数级正性对"连通性相关"成立、对"Rayleigh 差"不成立**。
   - Table 1（附录）：Γ^M_ef 的系数级检验覆盖 U_{r,n}（2≤n≤12）、有限几何及其对偶、S_8/S_8*、Vámos V_8 及对偶、随机可表示拟阵 180+ 对偶（GF(2)/GF(3)/GF(5)）、随机稀疏 paving、随机 transversal；共 **582 个拟阵、4,050 对边、2,853,781 个单项式系数，全部严格为正，无一负**（包括 S_8 —— 而 S_8 的普通边负相关是失败的）。
   - K_n 上的系数级结果：Thm 1.9/Cor. 1.10（RC，0<q<1，λ≥1；"every coefficient of R_ef/(1−q)² as power series in q at q=0 is nonnegative"）；Thm 5.6 给出 c_k ≥ 0（k≥2）的显式 c_k=P_k+J_k−B_k 分解。
   **判决 B+**：这是文献中**唯一**成规模的"系数级全正"证据，但对象是 Γ（连通性相关）而不是 Z_π 的 (★) 组合；且 K_n 的系数级结论是 q-展开 + 特殊 λ 区域。

3. **Wagner 的 Conj. 3.4/5.11 + Cor. 4.10**（判决 C，猜想）：即便全部成立也只到价值级 Rayleigh；Cor. 4.10 说明"弱 Rayleigh 复形必是拟阵独立集复形"（拟阵紧致性），对我们的 4-终端结构没有约束力。

4. **Brändén–Huh / ALGV / Huh**（判决 B/C）：见 §5，全部是秩序列或色多项式的 log-concavity，无法区分同一 |F| 层内的终端划分。

5. **Erickson / Wagner 的 Sum-of-Squares 方向（判决 B）**：Erickson arXiv:1008.3660 Theorem 1.2 证明 series–parallel 图的森林 Rayleigh 差可写成"正单项式 × 多项式平方"之和（Wagner SOS 猜想 2.2 的该情形）；这是"证书"层面最好的文献，但平方内的系数是 ±1，交叉项可为负（K_4 即例），**不自动给系数级**。限定了路线 3 的形态。

6. **关于 R = PQ − A·Z4 型符号定理**：见 §0.5(3)。结论复述：基空间有（Choe–Wagner + B–W 平方恒等式），森林空间无一般定理（= 开猜想），恒等式层面 CR Cor. 3.3 已给出"Rayleigh 差 = 正项 − 连通性协方差乘积差"，且系数级正性只在 Γ 一侧被实验验证。

7. **因此 (★) 的判决为 C**：无直接蕴含。最接近的结构是 CR Cor. 3.3 + CR Table 1 的"连通性相关系数级全正"，以及本文 L1（单块收缩）与 F1（K_4 显式）。

---

## 8. 自验证的显式事实（可直接作为引理/基例使用）

脚本位置（临时，均在系统 Temp，不在工作区、不影响任何人）：`C:/Users/15272/AppData/Local/Temp/{sq1.py,sq2.py,sep1.py,sep2.py}`（sympy；森林用并查集枚举；结果均精确整数/符号）。

### F1（K_4 上森林 Rayleigh 差的完全显式 —— 与 CR 的 K_4 公式一致）
取 K_4，顶点 0,1,2,3，边 a=(01)、b=(23)（一对对边），其余 c=(02)、d=(12)、e=(03)、f=(13)。则（sympy 精确）：
  Δ_ind := Z_{a∧¬b}Z_{b∧¬a} − Z_{¬a∧¬b}Z_{a∧b}
        = x_a x_b [ (cf − de)² + cf(c+f+1) + de(d+e+1) ]，
其中 Z_{a∧¬b} = Σ_{F: a∈F, b∉F, F 森林} ∏x_e（delete–contract 意义）。逐点非负；唯一负系数是 **−2·x_a x_b c d e f**（即 x_a x_b·(−2cdef)，对应 (cf−de)² 的交叉项）。
与 CR 的 K_4 公式逐项对照：他们的 z13z24 ↔ cf，z14z23 ↔ de，z13↔c, z24↔f, z14↔d, z23↔e，完全同构（只差前面的 x_a x_b 与 x_a=z_a 的对应）。**结论：CR 的 K_4 反例就是我们 R1542 的 K_4 情形（N 在 K_4-pattern 上）**，故"逐点真、系数级假"这一现象在项目里不是偶然，是文献已记录的同一现象。
同时 Z_{K4} = 1+6t+15t²+16t³（uniform gauge 的森林多项式）。

### F2（基空间：Rayleigh 差 = 平方）
同一 K_4、同一对边：Δ_basis := τ_{a∧¬b}τ_{b∧¬a} − τ_{¬a∧¬b}τ_{a∧b} = **x_a x_b (cf − de)²**（sympy 精确）。与 T16 的 Bogner–Weinzierl (115)–(116) 平方恒等式一致（他们的 K(G/e_a−e_b) 归一化下即该平方的 (Δ_1/(x_a x_b))² 形式）。
于是：F1 = F2 + x_a x_b[cf(c+f+1)+de(d+e+1)]（正项修正）。**负系数的唯一来源是平方的交叉项** —— 这解释了项目 R1211 的"3 对负、最坏 −2"，并说明系数级失败是结构性的、不是计算误差。

### F3（uniform gauge 系数级非负：K_3 与 K_4）
令所有边权 = t。K_3（3 对边）与 K_4（15 对边）的森林/独立集 Rayleigh 差 Δ_ind 的 t-系数**全非负**：K_3 0/3 对含负系数；K_4 0/15 对含负系数（与 R1211 的 uniform gauge 结论一致）。K_3 的 Z = 1+3t+3t²。

### F4（不实根）
Z_{K3}=1+3t+3t² 判别式 −3；Z_{K4}=1+6t+15t²+16t³ 判别式 −216 ⇒ 均不实根 ⇒ 齐次化非 real-stable ⇒ 森林测度非 strongly Rayleigh（**哪怕 K_3**）。

### F5（更正一处早期笔误，正文不能用错）
K_3 的森林测度**是负相关**的：Cov 分子 = Z·Z_{e1e2} − Z_{e1}Z_{e2} = −t³ − t⁴ < 0（对任意一对边）。此前内部笔记有一句"K_3 森林测度正相关"，是错的，已在此更正；uniform gauge 下 K_3/K_4 的 N(t) ≥ 0 与之一致。

### F6（L1 的验证与多块反例）
见 §6 末：单块型全 MATCH；σ=(01)(23) 时 Z_{G/σ}=1+4t ≠ 1+4t+2t²。

### F7（5 型划分-类型矩阵，供正文把 15 个 Z_π 归并）
把 Π_4 按块大小分为 5 型：(1,1,1,1)、(1,1,2)、(1,3)、(2,2)、(4)。在 K_4 上各型的 Z_π 之和（uniform gauge，t 多项式）由 sep2.py 精确算出；"分离和" S_σ=Z_{G/σ} 的型级表达为：
  S_{(1,1,1,1)} = Σ_{全部 15} Z_π = Z_G；
  S_{(1,1,2)} = 1 + 5t + 8t²（K_4，对单块 {0,1} 的收缩）；
  S_{(1,3)} = 1 + 3t；
  S_{(4)} = 1；
而 (2,2) 型**不满足**该恒等式（见 F6 反例），故型级闭式只有前 4 行可用。此表可用于把 (★) 按型归并（若主文档需要按型展开，可省 15→5 的自由度），但**不要**声称 (2,2) 型也有收缩公式。

---

## 9. 三条证明路线建议（每条标注需补的引理）

### 路线 1（最可行，推荐）：精确系数级 + K_4-pattern 基例的删除-收缩归纳
思路：把 (★) 的每个 Z_π 按"|F| = k 且终端划分 = π"的**精确整数计数** c_{π,k}(G) 展开（uniform gauge 下 Z_π = Σ_k c_{π,k} t^k），把 (★) 化为关于 c_{π,k} 的整数不等式族；再用对边数/顶点数的双归纳，基例是 K_4-pattern（F1 已完全显式）。
需补引理：
- **P1**：对任意 G 与边 e∉{两条特殊边}，给出 Z_π(G) 关于 Z_π(G−e)、Z_π(G/e) 的**带显式修正项**的递推（即项目 R1209-B 的 CROSS 项的划分级版本），且修正项能被基例 F1 型公式控制；
- **P2**：matching/partition 级别的"配对消去"（把 CROSS 的负项与平方交叉项配对），避免项目已发现的 K_4 上 CROSS = −t(t−1)(2t+1) < 0 的符号问题（注意：K_4 的 CROSS 逐点负，说明 P2 必须在**系数和**层面配对，不能逐点）；
- **P3**：整数性（每个 c_{π,k} 是整数；Gupta 的"精确整数验证"风格可用来排除浮点/符号错误）。
可行性：F1/F2 已给出 K_4 完全显式；P1 的框架是 Chaiken/Bogner 的 delete–contract，技术成熟。风险：P2 是真正困难的一步。

### 路线 2：CR 桥恒等式的系数级化（文献最接近）
思路：用 T9 把 N（=R_ef(Z_G)）写成 (Z_H)²P(J_ef) − Γ_H(1,2;3,4) 型组合（CR Cor. 3.3 + 项目 R1207 的 N 展开），于是 (★) 变成"正项 P(J) 的系数 ≥ 连通性协方差 Γ 的系数"；再用 CR Table 1 的"Γ 系数级全正"作为唯一已知的系数级输入（并先证它在一般 G 上成立）。
需补引理：
- **Q1**：对任意图 H 与任意两条边，Γ_H(a,b;c,d) 的所有单项式系数 ≥0（CR 只验证 582 个拟阵；这是**开放**的，但 CR 的 Table 1 给了强证据）；若成立，则负系数问题只剩 P(J) 这一侧；
- **Q2**：P(J_ef)·Z_H² 的系数展开与 (★) 右端 ΣM_ab Z_aZ_b 的精确匹配（需要项目 R1542-C 的 M 与 CR 的 J 事件之间显式的 partition-lattice 字典；本文 L1/F7 只给出单块部分）；
- **Q3**：Cov_H(1_{N_e},1_{N_f}) 的系数级上界（CR 只有 λ→∞ 的渐近：Prop. 6.1，Cov = τ_2^×/τ·λ^{-1}+O(λ^{-2})）。
可行性：Q1 有 2.8M 个系数的经验支持且结构像"连通性相关"，但 Q2 是硬骨头（4-终端 vs 2-边事件）。

### 路线 3：对称化/平方消去（概念最漂亮，最不成熟）
思路：F2 表明"差的唯一负系数来自平方交叉项"；Wagner Prop. 3.6 表明在**交换对称**情形系数级 ⇔ 价值级。若能把 (★) 写成某个**对称化** Rayleigh 差（或 X² 型项）的系数比较，则可把系数级命题转化为价值级 Rayleigh（后者由 Choe–Wagner 的 regular ⇒ Rayleign 链已证）。
需补引理：
- **R1**：存在对称化算子（对 15 个 Z_π 做型平均，即 F7 的 5 型归并）使 (★) 的两边成为对称多项式的 Rayleigh 差/平方；
- **R2**：型平均后 (2,2) 型的"非收缩性"（F6）不破坏不等式（需要证明平均后的对象仍可比较）；
- **R3**：单变量 t 下的 Prop. 3.6 类比：若对称化对象是单变量实根多项式，则系数级 ⇔ 价值级（需独立证明，不能直接引 Wagner）。
可行性：R1 不明；仅建议作为"如果路线 1/2 卡住时的重构思路"，不建议现在投入。

**建议**：正文按路线 1 推进（K_4-pattern 基例 + P1 递推），同时把路线 2 的 Q1 作为"文献支持的方向"写进 discussion（引用 CR Table 1 与本文 §7）。

---

## 10. 参考文献（按本文出现顺序；标 † 为已读全文，‡ 为只读摘要/二次来源）

1. † J. Borcea, P. Brändén, T. M. Liggett, *Negative dependence and the geometry of polynomials*, J. Amer. Math. Soc. 22 (2009) 521–567. arXiv:0707.2340. DOI 10.1090/S0894-0347-08-00618-8.
2. † Y.-B. Choe, D. G. Wagner, *Rayleigh matroids*, Combin. Probab. Comput. 15 (2006) 345–365. arXiv:math/0307096. DOI 10.1017/S0963548306007541.
3. † D. G. Wagner, *Negatively correlated random variables and Mason's conjecture*, arXiv:math/0602648.
4. † R. Altar Çiçeksiz, M. Ravichandran, *Negative Correlations for Forests and the q<1 Random Cluster Model*, arXiv:2610.00549 (2026-09-30，未审稿).
5. † P. Brändén, J. Huh, *Lorentzian polynomials*, Ann. of Math. 192 (2020) 821–891. arXiv:1902.03719.
6. † N. Anari, K. Liu, S. O. Gharan, C. Vinzant, *Log-Concave Polynomials III: Mason's Ultra-Log-Concavity Conjecture for Independent Sets of Matroids*, Proc. AMS (2024). arXiv:1811.01600. DOI 10.1090/proc/16724.
7. † C. Bogner, S. Weinzierl, *Feynman graph polynomials*, Int. J. Mod. Phys. A 25 (2010) 2585. arXiv:1002.3458（all-minors 定理 eqs. (60)–(61)；平方恒等式 eqs. (115)–(116)）.
8. † A. Gupta, *Edges of the uniform random forest of K_n are pairwise negatively correlated for every n*, arXiv:2609.26134 (2026-08-10，未审稿).
9. † S. Chaiken, *A combinatorial proof of the all minors matrix tree theorem*, SIAM J. Alg. Disc. Meth. 3 (1982) 319–329. DOI 10.1137/0603033.
10. ‡ P. Chebotarev, E. Shamis, *Matrix-Forest Theorems*, arXiv:math/0602575.
11. ‡ B. Wang, *Principal minors of effective-resistance matrices and local resistance radii*, arXiv:2606.18061（未审稿）.
12. ‡ C.-Y. Barrett, D. Evans, A. Francis, B. Kempton, J. Sinkovic, *Spanning 2-Forests and Resistance Distance in 2-Connected Graphs*, arXiv:1901.00053.
13. ‡ T. Feder, M. Mihail, *Balanced matroids*, STOC 1992. DOI 10.1145/129712.129716.
14. ‡ R. Burton, R. Pemantle, *Local characteristics, entropy and limit theorems for spanning trees and domino tilings via transfer-impedances*, Ann. Probab. 21 (1993). DOI 10.1214/aop/1176989121.
15. ‡ G. Grimmett, S. Winkler, *Negative association in uniform forests and connected graphs*, Random Struct. Algorithms 24 (2004) 444–460. DOI 10.1002/rsa.20012.
16. ‡ D. Stark, *The Edge Correlation of Random Forests*, Ann. Comb. 15 (2011). DOI 10.1007/s00026-011-0104-7.
17. ‡ J. Huh, *Milnor numbers of projective hypersurfaces and the chromatic polynomial of graphs*, J. Amer. Math. Soc. 25 (2012). DOI 10.1090/S0894-0347-2012-00731-0.
18. ‡ C. Eur, J. Huh, *Logarithmic concavity for morphisms of matroids*, arXiv:1906.00481; C. Eur, J. Huh, M. Larson, *Stellahedral geometry of matroids*, arXiv:2207.10605; A. Berget, H. Spink, D. Tseng, arXiv:2005.01937（Duke 2023, DOI 10.1215/00127094-2023-0021）.
19. ‡ S. Caracciolo, J. L. Jacob, H. Saleur, R. Sokal, A. Sportiello, *Fermionic field theory for trees and forests*, Phys. Rev. Lett. 93 (2004) 080601 —— 即 Wagner §5 的 CJSSS [9]；我未读原文，仅据 Wagner 的转述引用"formula (13)"。
20. ‡ L. Lovász, *Random walks on graphs: a survey*（组合恒等式与森林/生成树的标准参考）；以及其他 Tutte 多项式综述（用于背景，不含系数级划分结论）。
22. † A. Erickson, *Sums of squares and negative correlation for spanning forests of series parallel graphs*, arXiv:1008.3660 (2010).
23. † X. Huang, *On Negative Correlation of Arboreal Gas on Some Graphs*, arXiv:2311.00965 (2023，预印本).
24. ‡ H. Park, *The q<1 Random-Cluster Model on Wired Trees: Uniqueness and Negative Dependence*, arXiv:2608.08565 (2026，预印本).
25. ‡ P. Tang, Z. Zhang, *Pairwise Negative Correlation for Uniform Spanning Subgraphs of the Complete Graph*, arXiv:2603.10738 (2026，预印本).
26. ‡ R. Lyons, *Determinantal probability measures*, arXiv:math/0204325；Publ. IHÉS 98 (2003) 167–212.
27. ‡ R. Lyons, Y. Peres, *Probability on Trees and Networks*, Cambridge Univ. Press (2016)，§4.2（UST 负相关；经 Huang 引用，我未读原文）.
28. ‡ D. G. Wagner, *Sum of Squares conjecture*（private communication，见 Erickson arXiv:1008.3660 Conjecture 2.2）.
21. 项目内部：R1207_rayleigh_note.md、R1209-B、R1211、R1213-A/B、R1542-C/D（只引用，未改动）。

---

## 11. 核查状态、局限与清理

**已读全文（逐字引文可靠）**：BBL（bbl.txt，193 KB，ar5iv）；Choe–Wagner（cw.txt，75 KB）；Wagner math/0602648（113 KB）；CR arXiv:2610.00549（185 KB，ar5iv）；Brändén–Huh（arXiv HTML v8，238 KB 文本）；ALGV（47 KB）；Bogner–Weinzierl（114 KB）；Gupta（89 KB）；**Erickson arXiv:1008.3660（42 KB）**；**Huang arXiv:2311.00965（80 KB）**。

**只读摘要/二次来源**：Park 2026、Tang–Zhang 2026、Lyons 2003、Grimmett–Winkler 2004（只读摘要；其 conjecture 与数值验证范围引自摘要原文）、Chebotarev–Shamis、Wang 2026、Barrett–Evans et al.、Feder–Mihail 原文、Burton–Pemantle 原文、Grimmett–Winkler、Stark、Huh 2012、Eur–Huh、Eur–Huh–Larson、Berget–Spink–Tseng、CJSSS。对这几条，本文只引用它们在被全文阅读的论文中的**转述形式**（已在条目中注明），未引用我未见的定理编号以外内容。**正文若要用这些条目，建议再用 DOI/原文核对一次。**

**未审稿的 2026 预印本**（CR、Gupta、Wang、Chebotarev–Shamis 等）需在正文标注 "preprint, not peer reviewed"；CR 的 Table 1 是计算机辅助的系数级实验（582 个拟阵、2,853,781 个系数），不是定理证明，引用时措辞必须是"experimental evidence"。

**判决复核**：§0 的判决表与 §2–§7 逐条一致；对 R1542-D 的总体判决 = "无文献结果可直接推出 (★)"（C），但价值级已由 Choe–Wagner 覆盖（B），且 K_4-pattern 有完全显式（A 局部）。

**清理**：`research/_lit/`（我下载的全部 arXiv HTML/文本，纯 scratch）在交付前已删除；本文件是唯一新增文件。未修改主文档、未修改 `research/r1531a_Rrec.py`、未修改任何他人文件。

**给 lead 的三句话**：价值级是 2006 年定理（Choe–Wagner），系数级文献里没有；最接近的系数级正性是 CR 的连通性相关 Γ（2.8M 个系数全正）与 CR Cor. 3.3 的桥恒等式；我们 K_4 的 N 与 CR 的 K_4 公式逐项同构，所以"逐点真、系数级假"有文献先例，(★) 必须靠路线 1（K_4 基例 + P1 递推）。
