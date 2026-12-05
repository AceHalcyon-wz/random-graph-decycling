# R1574 文献检索：两森林分解计数与终端分离恒等式

检索员：lit-1574（team task-5）。工作时间箱：约 10 分钟收敛。工作目录 D:/Users/15272/Desktop/AI4MATH。

本文只做文献检索与网络核查，不含新数学；所有结论给 URL + 定理编号 + 英文原文照录（≤40 词）。**未取得原文的条目一律标 "NOT FOUND — do not cite"，不编造。**


## 0. 一句话结论

"把 E 分成两个森林" 的**总计数**在文献里有正式身份（Breuer–Klivans 的 arboricity polynomial，k=2），且该文**明确证明它没有 Tutte/删缩递推**；
单森林的**终端划分函数**（3 终端）在 Kenyon–Wilson 有显式电气量公式（n=3 时对非平面图也成立）；
但 **"两森林 + 终端划分细化"的计数恒等式 c_SI = c_{P,T1}+c_{P,T2}+c_{T1,T2} 在文献中未检索到（判决 C）**。
因此本恒等式不能引一条现成定理；能引的是"对象已有人研究、且已知 Tutte 路线走不通"这一类**框架性/否定性**结论。

## 1. 判决表

| # | 检索方向 | 判决 | 关键文献 | 能否直接支撑"两森林 + 终端分离型"的系数级/精确计数陈述 |
|---|---|---|---|---|
| 1 | 两森林/arboricity-2 分解的**计数** | **A** | Breuer–Klivans, arXiv:2505.02822, Def 2.4 | 只给**总计数**（不细分终端型）；可作 "c 合计 = 𝒜_G(2)/2" 的定义性引用 |
| 2 | Tutte/随机簇多项式的"双色都无环"截断 | **C（且有已发表反向证据）** | 同上文："not a Tutte evaluation … does not satisfy a contraction/deletion recursion" | 不能：该计数函数**不是** Tutte 求值、无删缩递推（已发表） |
| 3 | 互补森林对 = "A 独立且 E\\A 独立"（coindependent/balanced） | **B** | Choe–Wagner math/0307096；Anari–Liu–OveisGharan–Vinzant arXiv:1811.01600 | 拟阵独立集计数的 ultra-log-concavity 已证（Mason 猜想），但是**未细化终端、单变量序列**结论 |
| 4 | 终端分离计数（forest 的 terminal partition） | **A（单森林）/ B（两森林）** | Kenyon–Wilson math/0608422 Thm 1.1 + n=3 显式式；Zernik arXiv:1308.2160 Thm 2（all-minors MTT） | Z_π 型对象有显式公式；但都是**单个**森林，不是 (A,B) 对 |
| 5 | 负相关/Kahn 猜想型工具 | **B/C** | Choe–Wagner；Erickson arXiv:1008.3660；Huang arXiv:2311.00965 | 生成树（bases）负相关是**已证 A**；**森林测度**负相关一般情形 "still an open problem"（Huang 原文）⇒ 不能引一般定理 |
| 6 | 恒等式 c_SI = c_{P,T1}+c_{P,T2}+c_{T1,T2} 本身 | **C** | — | **NOT FOUND — do not cite**（见 §4） |

图例：A = 有可直接引用的定理；B = 相关工具但不足以给出我们要的系数级/两森林精化陈述；C = 文献无（或只有否定性结论）。

## 2. 可引用清单（照录原文，可直接进论文 Related Work / 脚注）

### A1. 两森林分解的**总**计数 = arboricity polynomial（方向 1）★最有用
- 出处：Felix **Breuer**, Caroline J. **Klivans**, *The Arboricity Polynomial*, arXiv:2505.02822（v2）。
- URL：https://arxiv.org/abs/2505.02822 ｜全文核验：https://ar5iv.labs.arxiv.org/html/2505.02822
- **Definition 2.4** 原文："For a matroid M, on ground set E, the arboricity polynomial 𝒜_M(k) is the counting function which records the number of independent covers g:E→[k]."
  （同一节前文："an independent cover of M is a mapping g:E→[m] such that ∀t∈[m], g⁻¹(t) is independent."；图情形即每个颜色类 acyclic。）
- **对我们意味着什么**：k=2 时 𝒜_G(2) 恰是**标注化**的两森林分解数（颜色标号计入），故
  **𝒜_G(2) = 2 × #{(A,B): A⊔B=E, A,B 均为森林}（无序口径）**。
  我们的 c_SI, c_P,T1, … 全部 20 个型之和（无序）**= 𝒜_G(2)/2**。即：**我们的恒等式是这个已知总量的一个终端型分解（refinement）**，而该文完全不做终端细化。
- 亦可引（同文 §2）Nash-Williams/Tutte–Edmonds 的 arboricity 公式，原文："the arboricity a(M) is given explicitly by the formula: a(M)=max X⊆E ⌈|X|/rk(X)⌉"；k=2 存在性即对一切 X⊆E 有 |X|≤2·rk(X)。
- 局限：只有"存在性 + 总数"，无终端型、无系数级不等式。

### A2. 方向 2 的**反向**结论：两森林计数不是 Tutte 求值（可直接引用，最有价值的负面结论）
- 同 A1，arXiv:2505.02822。
- 摘要原文："We show basic properties of the polynomial and demonstrate that it is not a Tutte invariant. Namely, the arboricity polynomial does not satisfy a contraction / deletion recursion."
- 正文原文："Interestingly, unlike many polynomials associated to a matroid, the arboricity polynomial is not a Tutte evaluation. Namely, the arboricity polynomial does not generally satisfy a contraction/deletion recursion."
- 正文原文（§2 末）："Although quite natural, the arboricity counting function has been overlooked until now perhaps precisely because it is not a deletion–contraction invariant."
- 反例依据（同文 Example 2.6）：𝒜_{M(C3)}(k)=k³−k，而 𝒜_{M(C3−e)}(k)=k²、𝒜_{M(C3/e)}(k)=k²；正文原句 "Therefore, already for the cycle of length 3, we see that the arboricity polynomial may not satisfy the contraction / deletion recursion"。
- **判决**：任何"用 Tutte 多项式求值/删缩递推导出我们恒等式"的路线**已有已发表反证**；这可作为我们"必须走组合双射/计数论证"的文献依据。

### A3. 方向 4：单森林的 3 终端划分函数有显式公式（Kenyon–Wilson）
- 出处：Richard W. **Kenyon**, David B. **Wilson**, *Boundary Partitions in Trees and Dimers*, Trans. Amer. Math. Soc. 363 (2011)；DOI 10.1090/s0002-9947-2010-04964-5；arXiv:math/0608422。
- URL：https://arxiv.org/abs/math/0608422 ｜全文核验：https://ar5iv.labs.arxiv.org/html/math/0608422
- grove 定义原文："Define a grove to be a spanning acyclic subgraph (a forest) of 𝒢 such that each component tree contains at least one node."
  （node = outer face 上指定顶点；我们 3 个终端对应 n=3。**注意差异**：grove 排除"不含 node 的分量"，我们的 Z_π 允许无终端分量，引用时必须声明。）
- **Theorem 1.1** 原文："For any planar partition σ, Pr(σ)/Pr(tree) = integer-coefficient homogeneous polynomial in the R_{i,j}/2's where the degree is −1+#parts of σ"（另半句给 L_{i,j} 版本，degree 为 n−#parts of σ）。
- 关键可引句："The n=3 formulas also hold whether or not the graph is planar."
- 该文 **n=3 显式式**（可直接对照我们的 5 型；Pr̄(σ):=Pr(σ)/Pr(tree)，Pṙ(σ):=Pr(σ)/Pr(uncrossing)）：
  - Pr̄(123)=1；Pr̄(1|23)=½(R13+R12−R23)，其余两式轮换；
  - Pr̄(1|2|3)=½(R12·R13+R12·R23+R13·R23) − ¼(R12²+R23²+R13²)；
  - Pṙ(123)=L12·L13+L12·L23+L13·L23；Pṙ(1|23)=L23，Pṙ(2|13)=L13，Pṙ(3|12)=L12，Pṙ(1|2|3)=1。
  （R_ij = 有效电阻；L_ij = Dirichlet-to-Neumann/response matrix 元素；原文 "Pr(1|2)/Pr(12)=R_{1,2}=1/L_{1,2}（which holds whether or not 𝒢 is planar）" 即 Kirchhoff。）
- 另有 **式 (1)** 的 L_τ 多项式：L_τ = Σ_F ∏_{{i,j}∈F} L_ij，F 取遍完全图 K_n 上"使 τ 各部分被树连通"的森林；并称 Pr(σ)/Pr(1|2|…|n) = Σ_τ P_{σ,τ}·L_τ。
- 局限（A→B 的分界）：只处理**单个**森林/grove、uniform 测度（无 t^|F| 参数）、平面框架且 node 在外face；**无** (A,B) 两森林对、**无**我们的恒等式。

### A4. 方向 4 的通用工具：All-Minors Matrix-Tree Theorem（把"终端分离的森林和"写成行列式）
- 出处（可引的**陈述**）：Amitai Netser **Zernik**, *Taylor Expansion Proof of the Matrix Tree Theorem — Part II*, arXiv:1308.2160。
- URL：https://arxiv.org/abs/1308.2160
- **Definition 1** 原文："A forest from U to W is an oriented graph on {1,…,n} which is a disjoint union of oriented trees with the following properties: (1) Every tree in the forest contains exactly one vertex of U and one vertex of W. (2) The edges in each tree are oriented away from the vertex of the tree belonging to U."
- **Theorem 2** 原文："Let M be a semi-laplacian matrix. We denote by M(W,U) the submatrix of M obtained by deleting the k rows indexed by W and the k columns indexed by U. Then det M(W,U) = Σ_{F∈𝔽(U,W)} ε(U,W,F)·A_F(M)"。
- 摘要一句话原文："The All Minors Matrix Tree Theorem states that the determinant of any submatrix of a matrix whose columns sum to zero can be computed as a sum over certain oriented forests."
- 原始出处 **S. Chaiken**, *A combinatorial proof of the all minors matrix tree theorem*, SIAM J. Algebraic Discrete Methods 3 (1982) — **本次未取得原文，勿引其原文句**，只可引 Zernik 的转述+定理编号。
- **对我们意味着什么**：Z_π 型量在"每个分量恰含一个根"口径下可写成 Laplacian 子式；但我们允许**无终端分量**，且要的是 A、B **同时**为森林的**乘积型**计数，All-Minors MTT 不能一次给出两个森林的联合约束 ⇒ 只是辅助工具，不能直接给恒等式。

### A5. 方向 3：拟阵独立集计数的 ultra-log-concavity（Mason 猜想）已证
- 出处：Nima **Anari**, Kuikui **Liu**, Shayan **Oveis Gharan**, Cynthia **Vinzant**, *Log-Concave Polynomials III: Mason's Ultra-Log-Concavity Conjecture for Independent Sets of Matroids*, arXiv:1811.01600。
- URL：https://arxiv.org/abs/1811.01600
- 摘要原文："We give a self-contained proof of the strongest version of Mason's conjecture, namely that for any matroid the sequence of the number of independent sets of given sizes is ultra log-concave"。
- **对我们意味着什么**：不细化终端时，Z_G(t)=Σ_F t^|F| 的系数（拟阵独立集计数）已证 ultra-log-concave。但我们要的是**按终端划分拆开后的逐型计数**，该定理不含终端信息 ⇒ 只能作"未细化版本已知成立"的背景，不能推出我们的恒等式或 R≥0。
- 同一结果的 Lorentzian 路线见 Brändén–Huh（arXiv:1902.03719，**本次未取原文，勿引原文句**）。

### A6. 方向 5 的强工具（但对象是**生成树**不是森林）：Feder–Mihail balanced / Rayleigh
- 出处：YoungBin **Choe**, David G. **Wagner**, *Rayleigh Matroids*, arXiv:math/0307096。
- URL：https://arxiv.org/abs/math/0307096 ｜全文核验：https://ar5iv.labs.arxiv.org/html/math/0307096
- 摘要原文："Motivated by a property of linear resistive electrical networks, we introduce the class of Rayleigh matroids. These form a subclass of the balanced matroids defined by Feder and Mihail [10] in 1992."
- §1 原文（定义处夹公式，只照录干净子句）："Feder and Mihail say that M is negatively correlated provided that … and that M is balanced provided that every minor of M is negatively correlated." 其后 Rayleigh 差定义："Δ_M{e,f}(y) := M_e^f(y)·M_f^e(y) − M^{ef}(y)·M_{ef}(y) ≥ 0"。
- §2 原文："Every regular matroid is balanced. This establishes a large class of examples including, of course, all graphic or cographic matroids."
- §5 原文："All sixth–root of unity matroids are HPP matroids. (This is from [7].) In particular, all regular matroids (hence all graphs) are HPP matroids, and hence Rayleigh."
- **判决 B 的理由**：这里的 M 计的是**基**（生成树）个数，负相关是**实数参数**下的 pairwise 不等式；我们的对象是**所有森林**（Z 的 t-系数）且要**系数级**不等式、还要终端细化 ⇒ 严格超出覆盖范围。

### A7. 方向 5 的森林版（仅 series-parallel，作者自述是"新证据"）
- 出处：Alejandro **Erickson**, *Sums of squares and negative correlation for spanning forests of series parallel graphs*, arXiv:1008.3660（v3；The Australasian J. Combinatorics）。
- URL：https://arxiv.org/abs/1008.3660
- 摘要原文："We provide new evidence that spanning forests of graphs satisfy the same negative correlation properties as spanning trees, derived from Lord Rayleigh's monotonicity property for electrical networks. The main result of this paper is that the Rayleigh difference for the spanning forest generating polynomial of a series parallel graph can be expressed as a certain positive sum of monomials times squares of polynomials."
- **判决 B**：森林（独立集）版 Rayleigh/负相关只对 series-parallel 图成立，且是 "new evidence" 而非一般定理 ⇒ 不能引作一般工具。

### B1. 方向 5 的**开放问题**证据（说明"没有一般定理可引"）
- 出处：Xiangyu **Huang**, *On Negative Correlation of Arboreal Gas on Some Graphs*, arXiv:2311.00965。
- URL：https://arxiv.org/abs/2311.00965
- 摘要原文（关键）："The answer to this question relies on the negative correlation of Arboreal Gas, which is still an open problem."
- 该测度定义（= 我们的 Z）："The Arboreal Gas with parameter β_e>0 for each e∈E is the measure on forests F given by ℙ_β[F] := (1/Z_β)∏_{e∈F} β_e, Z_β := Σ_{F∈ℱ} ∏_{e∈F} β_e."
- 并提供方向 2 的 B 级接口："Another notable observation is that Arboreal Gas emerges as the limit of the q-states random cluster model as q→0, with p=βq"。
- 用途：若有人称"森林测度负相关是标准结果"，用这句反驳；它支持"我们的系数级命题不能靠引定理解决"。

### B2. 方向 1 的 extremal 情形（|E|=2n−2）：bispanning graphs
- arXiv:1601.03526（标题 *On the Structure of the Graph of Unique Symmetric Base Exchanges of Bispanning Graphs*；**作者未核验，勿引作者名**），URL https://arxiv.org/abs/1601.03526 。
- 摘要原文："Bispanning graphs are undirected graphs with an edge set that can be decomposed into two disjoint spanning trees."
- 相关但**未取得原文**：DOI 10.1007/s11786-009-0011-z *Partitioning Bispanning Graphs into Spanning Trees*；arXiv:2311.07130 *Reconfiguration of basis pairs in regular matroids*（JCTB 2025 有刊版）。
- **判决 B**：bispanning 只覆盖 |E|=2n−2（c(A)+c(B)=2，两色都是生成树）；我们的 |E|=2n−4（c(A)+c(B)=4）在文献中未被系统计数。

### B3. 方向 4/6 的框架论文（只能引摘要，正文未取得）
- 出处：Kai **Choi**, Rowan **Yeats**, *A framework for spanning forest identities*, arXiv:2610.14421（2026-10，20 页）。
- URL：https://arxiv.org/abs/2610.14421 （全文本次**取不到**：https://ar5iv.labs.arxiv.org/html/2610.14421 与 https://arxiv.org/html/2610.14421 均失败）
- 摘要原文："Identities of spanning forest polynomials can come from determinantal identities such as the classical Dodgson identity. … we identify a family of maps naturally given by the all-minors matrix-tree theorem, and we show that their ranks are counted by the Narayana numbers via explicit construction of bases."
- **判决 B（仅摘要级）**：这是"spanning forest 多项式之间线性恒等式"的框架，正是按终端划分的森林多项式所处的语言。
- **逻辑限制（本组已证事实，非文献）**：我们的恒等式在一般边权下**不成立**（加权 Δ(w)≠0，见 team task-4 描述），而该框架讨论**带权多项式恒等式** ⇒ 我们的恒等式不是任何 spanning-forest-polynomial 带权恒等式的特化，最多是 t=1、全权 1 的**纯计数**恒等式。引用时必须明说。

## 3. 与我们恒等式 c_SI = c_{P,T1}+c_{P,T2}+c_{T1,T2} 的关系

设定：|E|=2n−4，3 终端 (t0,t1,t2)，A⊔B=E 且 A、B 都是森林 ⇒ c(A)+c(B)=2n−|E|=4。
5 型（按 A 的终端划分）：I=全连通(t0t1t2)，T1=(t0t1)|t2，T2=(t0t2)|t1，P=(t1t2)|t0，S=t0|t1|t2。

1. **总量落点（A1）**：所有合法 (A,B) 对（无序）总数 = 𝒜_G(2)/2，即 Breuer–Klivans arboricity polynomial 在 k=2 的取值。我们的恒等式只涉及其中 4 组型（(S,I) 与 (P,T1),(P,T2),(T1,T2)），是**对这个已知总量的终端型细化**；文献无此细化 ⇒ 恒等式本身仍是新的。
2. **为什么不能走 Tutte（A2）**：两森林计数无删缩递推、非 Tutte 求值（已发表反例 C3）。任何"Tutte 求值 ⇒ 系数不等式"的路线在文献层面被堵死，与我们"R=Σ M_ab Z_a Z_b 的系数论证必须靠组合/正性"的经验一致。
3. **单森林侧的可用工具（A3、A4）**：Z_π 是"单森林 + 终端划分"生成函数，确有显式公式：平面 + 终端在外面的情形（Kenyon–Wilson Thm 1.1；n=3 公式对非平面图也成立）；一般图用 All-Minors MTT（Zernik Thm 2）写成 Laplacian 子式。**但恒等式两侧都是 (A,B) 乘积型**（A 与 B 的终端型耦合），A3/A4 只给单因子 ⇒ 不能直接闭合；只能作辅助路线（需先处理"无终端分量"与"根集唯一性"口径差）。
4. **负相关侧（A6、A7、B1）**：R≥0（系数级 + 终端细化）在强度上远超文献的 pairwise 负相关（实数参数、bases、无终端），而森林测度负相关一般情形仍 open（B1 原文）⇒ R≥0 不能引任何一般定理；反向地，A6/A7 可作"这类现象在 bases/series-parallel 情形早被研究"的定位引用。
5. **强度对照（写作定位用）**：Mason 猜想（A5）已证"未细化终端的独立集计数 ultra-log-concave"；我们的命题是**细化到 5 型终端划分**的系数级不等式 ⇒ 严格更强且不同层次。可在论文写一句："even the unrefined version required a deep theorem; our refinement is finer"。

## 4. NOT FOUND — do not cite

以下条目本次检索**未找到任何可引文献**，任何人不得在正文中引用；若确需提及，只能写"未检索到"。

1. **恒等式 c_SI = c_{P,T1}+c_{P,T2}+c_{T1,T2} 本身**：NOT FOUND — do not cite。
   （检索覆盖：arXiv 元数据 6 轮约 20 条查询，含 bispanning / "two spanning trees"+partition / "no monochromatic cycle" / matroid perspective / arboreal gas / strongly Rayleigh+forest / all-minors / matrix-forest / balanced matroid / negative correlation+spanning tree / interlace polynomial / arboricity+polynomial / boundary partitions / Mason / negative association+random cluster / spanning forest+Rayleigh；OpenAlex 全文检索 5 条；Crossref 书目检索 1 条。）
2. **"#(两森林) = Σ_{π,σ} 2^{|E(π)∩E(σ)|} 权重" 型 double-partition 公式（Lead 的推导式）**：NOT FOUND — do not cite。文献中未见把"两色都无环"计数写成"划分对 + 2 的幂权重"的公式；A2 的否定结论（非 Tutte、无删缩）也说明它不会以 Tutte/行列式形式出现。
3. **"互补两森林"形式在 Grimmett–Winkler / Choe–Wagner / Brändén–Huh / Borcea–Brändén–Liggett 中的对应物**：NOT FOUND — do not cite（Borcea–Brändén–Liggett 的 arXiv 编号本次**未核验**，故不写；已知其结论层面对应 strongly Rayleigh ⇒ negative dependence，但未见"互补两森林"表述）。
4. **Tutte/随机簇多项式的某个求值 = "双色都无环"coloring 计数**：NOT FOUND — do not cite（且 A2 已有反向的已发表结论）。
5. **delta-matroid / transition polynomial / interlace polynomial / Las Vergnas 视角下"两色都无环"的计数**：NOT FOUND — do not cite（只检索到这些多项式的综述性条目，未见与两森林分解计数的接口）。
6. **"k-terminal reliability in forests" / "partition connectivity" 有现成的两森林恒等式**：NOT FOUND — do not cite（可靠度文献处理连通生成子图，不是森林对分解）。
7. **Chaiken 1982 原文句**：未取得原文 PDF ⇒ 只能引 A4 的转述（Zernik Thm 2），**不得引 Chaiken 原文句**。
8. **arXiv:1601.03526 的作者名**：未核验 ⇒ 引用时只写标题 + arXiv 号。

## 5. 对下一步的含义（只用文献结论）

1. 若要给恒等式文献支撑，只能拼"总量层 arboricity polynomial（A1）+ 终端层 Kenyon–Wilson/Zernik 工具（A3/A4）"；中间耦合须自己证。**不要**再花时间找 Tutte 路线（A2 已给出已发表反证）。
2. Related Work 建议三句：(i) 两森林分解总计数是 arboricity polynomial 在 k=2 的取值（A1 Def 2.4），且已知它不是 Tutte 求值、无删缩递推（A2 原文）；(ii) 单森林的终端划分函数有显式电气量/行列式公式（A3 Thm 1.1、A4 Thm 2），但均为单因子；(iii) 森林（而非生成树）测度负相关一般情形仍 open（B1 原文），我们需要的系数级 + 终端细化不等式无现成工具。
3. 强化"新结果"：bispanning 文献只覆盖 |E|=2n−2（B2 原文），|E|=2n−4 的 c(A)+c(B)=4 分层未被系统计数。

## 6. 检索方法（可复现）

- 工具实测：**web_search 全不可用**（DeepSeek API HTTP 402 Insufficient Balance）；全程改用 **web_fetch**：
  - https://export.arxiv.org/api/query?search_query=<q>&max_results=N （元数据；请求间隔 ≥3.2 s）
  - https://ar5iv.labs.arxiv.org/html/<arXiv-id> （**全文** HTML→文本，原文句均由此获得）
  - https://arxiv.org/abs/<id> （摘要页）
  - https://api.openalex.org/works?filter=fulltext.search:<q>&per-page=N&select=title,doi,publication_year,cited_by_count,primary_location （**全文**检索）
  - https://api.crossref.org/works?query.bibliographic=<q>&rows=N&select=title,DOI
- 被屏蔽/不可用：arxiv.org/html/<id>（30 s 超时）、arxiv.org/pdf/*（unsupported content type）、en.wikipedia.org / www.google.com / www.startpage.com（resolves to a non-public IP）、html.duckduckgo.com / lite.duckduckgo.com（fetch failed）、zbmath.org（Cloudflare 403）、mojeek.com（先 200 后 403）、cn.bing.com（返回无关结果，忽略 query）、api.semanticscholar.org（429）。
- 检索词：bispanning / "two spanning trees"+partition / "no monochromatic cycle" / "matroid perspective" / "arboreal gas" / "strongly Rayleigh"+forest / "all-minors matrix-tree" / "matrix-forest theorem" / "balanced matroid" / "negative correlation"+"spanning tree" / "interlace polynomial" / arboricity+polynomial / ti:"boundary partitions" / Mason conjecture / "spanning forest"+Rayleigh / "arboricity polynomial" / coindependent / "spanning forest polynomial terminal matrix-tree theorem" / "no monochromatic cycle" counting 2-coloring / "bispanning graphs" decomposition counting。

## 7. 局限（必须知道）

- 时间箱约 10 分钟收敛，未能核验原文：Chaiken 1982、Borcea–Brändén–Liggett、Brändén–Huh (arXiv:1902.03719)、Choi–Yeats 全文（ar5iv 不可用）、bispanning 系列（1601.03526 作者、DOI 10.1007/s11786-009-0011-z 正文）。
- A 级条目中 **A1/A2/A3/A4/A5/A6/A7 的原文句均来自我实际抓取的页面**（ar5iv 全文或 arXiv 摘要页），可直接引；其余一律标"未取得原文 / NOT FOUND"。
- 未修改 随机图去环数.md 与任何 research/*.py；本次只写本文件。
