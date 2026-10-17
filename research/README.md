# research/ — 探索留档与可复跑脚本

> **核心纪律**：**唯一权威 = 根目录 `AGENT.md` §1**（不回避困难 / 深度穷尽 / ≥50 轮自主持续 / 里程碑过"顶刊审稿人"对抗审查 / 简洁与去重优先）；本文件不复制其内容。

**按机制组织，不按轮次组织**：文件名描述脚本实现的**数学机制**，而非它诞生的
研究轮次。轮次可追溯性由根目录 `随机图去环数.md` 的**附录 A 路线台账**保留
（$=$ 按推进路线组织的 R 编号台账，R1188 整改后**不再按工作轮次分块**）。

**单一实现源约定**：凡经验证有效的机制均已下沉 `decycling/` 核心库；本目录
脚本只保留历史推导记录与可复跑留档，不得成为某机制的**唯一**实现。新工作
一律优先使用 `decycling/`。

**分层约定**：`pipelines/`（数值计算）不得依赖本目录；本目录可依赖
`decycling/`，跨子目录互导须用完整包路径 `from research.<子包>.<模块> import`。

---

## bounds/ — 严格界：上界删除调度 + 一阶矩条件化阶梯

### 上界机制（定理 C → D → D\* → D\*\*）
| 脚本 | 机制 | 对应结论 |
| --- | --- | --- |
| `upper_schedule_oneshot.py` | bang-bang 自顶向下扫描是否为最优删除调度 | 定理 D 的 u₁ |
| `upper_schedule_adaptive.py` | 多轮删除的自适应策略族是否优于现行策略 | 定理 D\* 的 u\* |
| `upper_fluid_ode.py` | 连续流体极限 ODE（直接刻画 ε→0，不做外推） | 定理 D\*\* 的 u_∞ |
| `upper_fluid_regular.py` | 定理 D\*\* 流体 ODE 移植正则图（初始剖面 δ_d） | 正则图 u_reg(d)（第 174 轮，超越文献 B(d)） |

### 一阶矩条件化阶梯（定理 B → E → F → G）
| 脚本 | 机制 |
| --- | --- |
| `firstmoment_pseudoforest_egf.py` | 定理 E：伪森林与森林的一阶矩指数是否同率 |
| `firstmoment_cond_m_verify.py` | 定理 F 的独立精确 DP 验证（对数域 max-plus 卷积） |
| `firstmoment_cond_m_table.py` | 定理 F：(m 条件化) 下界并入常数表，并与权威 θ_RS 三方对照 |
| `firstmoment_rigour.py` | 定理 F 的三项严谨性前提 R1–R3 |
| `firstmoment_degcond_probe.py` | 度序列条件化探针（定理 F 之后的下一层条件化） |
| `firstmoment_theoremG.py` | 定理 G：度条件化一阶矩的验证与常数表 |
| `firstmoment_alpha_table.py` | 定理 G 常数表 α_d(c) 与新下界 |
| `core_cond_probe.py` | 2-核条件化一阶矩（边际自由因子化）：核剖面 P_j=Poisson(λ)\|≥2 上 g_d_sup 求 β_d(core) ⟹ ℓ(2核)=0.126747 |
| `core_kkt_certify.py` | **R803：核剖面边界 KKT 认证（R58 遗留前置闭合）**——c=3/4/6 全 PASS ⟹ ℓ(2核) = 0.126757/0.200448/0.315186 升入锁定表（窗口 1.110）；**R1179-A 后 c=3/4 由 ℓ_LP = 0.1324/0.2125 取代（窗口 1.063/1.046）**；落盘 `firstmoment/core_kkt_certify.json` |
| `pf_unicyclic_profile.py` | **R806：退火最优伪森林的单环分量 fugacity 剖面**（exp(s·Ũ) 扩展 EGF）：阈值处边界鞍点 τ\*=0、υ~c·ln k；固定 κ<α₁ 内点鞍点 E[υ]=O(1) ⟹ **归约定理 R806-A：P1a(M2) ⟺ CM(d) 诱导伪森林二阶矩存在性**；落盘 `firstmoment/pf_unicyclic_profile.json` |

### g_d 上确界与 KKT 认证
| 脚本 | 机制 |
| --- | --- |
| `gd_sup_robust.py` | g_d 的稳健上确界求解器（两族取 max，修正网格漏解）**薄封装**：族 S 已下沉 `degcond` |
| `gd_alpha_table.py` | α_d / 下界常数表的早期并行实现（**已被 gd_alpha_sup_table 取代，勿用**） |
| `gd_kkt_solver.py` | g_d 的 KKT 求解器定版与交叉验证 |
| `gd_kkt_check.py` | KKT 平稳性核验 |
| `gd_kkt_verify.py` | KKT 解的严格可行性复核 |
| `gd_foc_sup.py` | **FOC 一致族 sup 求解器**：裁决"边界 sup"为熵墙伪影；**薄封装**转发 `degcond.g_d_foc` |
| `gd_boundary_kkt.py` | g_d 边界 KKT 认证（**薄封装**转发 `degcond.boundary_kkt_certify`：闭式梯度 + 乘子符号 + 探针 + 全局多起点） |
| `gd_alpha_sup_table.py` | **α_d 权威常数表（FOC sup 口径）**：逐 c 碎片 + 合并；取代 `gd_alpha_table.py` |

### 树求和闭式
`treesum_identity.py` — 引理 T′（下降阶乘形式的树求和闭式）暴力枚举钉死 + 度序列条件化机制探针。

### 定向重述 / 子图族不等式（第 743–756 轮，会话 V）
| 脚本 | 机制 |
| --- | --- |
| `orientation_identity.py` | **F16-A/F16-C 定向恒等式暴力钉死**（R744）：E₀ = min_σ #{outdeg_σ ≥ 2}、φ = 无环定向版；n≤5 全部 1099 图 × 全部定向 + n=6 随机 400 图零失配；落盘 `finiten/orientation_identity.json` |
| `subgraph_excess_lemma.py` | **F16-B 子图族超额不等式 + 顶点不交打包下界**（R747）：Σ_{v∈S∩U}(d_U(v)−1) ≥ exc(U)+comp(G[U∖S])，φ ≥ Σ_i f(U_i)；n≤5 全部 + n=6 抽样零违例；落盘 `finiten/subgraph_excess_lemma.json` |
| `verify_A17_forestpoly.py` | **A29 验证批 SYM-1：A17 森林多项式族符号 + 暴力双重验证**（sympy）——R866-B 单圈闭式与 Re(1/(e^{iθ}−1))=−1/2、R867-A θ 块容斥闭式、R868-A Cayley 坐标零方程、R869-A K_{2,n} 闭式（全部 0 失配）+ 零点读数（θ(2,2,2)=0.408688 等与 A17 表逐位一致）+ K_{2,n} 零点渐近 n|x_n|/ln n → 0.926；附 C₃ 的 d\* 口径待核记录；落盘 `finiten/verify_a17_forestpoly.json` |
| （内联）`orientation_identity` 的重数部分 | **定向重数引理**（R746）：M(A) = Π_{树分量} v_i × Π_{单环分量} 2（32767 例零失配）；**K₄ 反例**否定 Φ_min = m − ν_max；落盘 `finiten/orient_multiplicity.json` |

### 正则图一阶矩下界（M2 系综）
`regular_firstmoment.py` — d-正则图诱导森林一阶矩下界 b(d) 自算（引理 T′ 森林权重双变量递推 + 配置模型精确配对；复现 Feng-Zhou 2021 到 ~0.15%）；R350 修正：原引 "Feng–Zhou 2021" 系幽灵条目，正主 = Bau–Wormald–Zhou 2002）。
`pseudoforest_firstmoment.py` — **诱导伪森林一阶矩率函数与族顶定律裁决（R346-351）**：EGF 一维塌缩 N^PF_{k,e} = k![w^k](T̃^{k−e}/(k−e)!)exp(Ũ)（植树 EGF Lagrange 闭式）；三层验证（暴力 k≤6 / 森林还原复现 b(d) / ln k/k 收敛）；阈值 α₁(d)（d=3,4 精确钉边界、d≥5 严格低于）+ 边界闭式速率 **R_b(d)**（符号 +/+/−/− ⟹ 族顶定律有效域 = {3,4}、d≥5 失效、gap(G_{n,d})=Θ(n)）；落盘 `firstmoment/pseudoforest_alpha1_table.json`、`pseudoforest_alpha1_bigk.json`。
`forest_vs_pf_threshold.py` — **b(d) 锁定常数修正 + 率同一性审计（R406）**：同一台伪森林机器在 forest_only=True/False 两模式做 K 扫描（60–400）+ 双模型外推，得修正 b(d) 表（d=3/4 逐位命中 1/4、1/3）；**森林率 = 伪森林率在正则系综亦成立**（逐 d 差 ≤6e-5）；旧 R52 表作废（偏高 1.2e-3–3.8e-3）；落盘 `firstmoment/forest_vs_pf_threshold.json`。
`bf_highK.py` — **b(d) 高 K 二次精化（R427/R428）**：d=5/6/7 × K=400–2400 双模型外推，分辨 R406 的 d≥5 小 K 偏置（实测 d=5 的 1−α₁^F 单调降至 ≈0.3784 ≈ θ_RS(5)=0.37838，R406 的 0.37860 偏高 2e-4）；落盘 `firstmoment/bf_highK.json`。
`upper_fluid_pseudoforest.py` — **伪森林流体上界 u_pf 探针（R409，结论 = 空）**：定理 D\*\* 流体的"核全度-2 停机"版；结果 u_pf = u_∞ 逐 c 精确相等（流体极限下纯环相退化），确认 φ−E₀=o(n) 与流体 ODE 的临界停机自洽；4% 上界缺口定案为超额摧毁阶段调度非最优（硬伤③）；落盘 `analytic/upper_fluid_pseudoforest.json`。

---

## secondmoment/ — 二阶矩（F2，主线已排除）

| 脚本 | 机制 |
| --- | --- |
| `annealed_entry.py` | 退火二阶矩入口（薄封装，实现在 `decycling.secondmoment`） |
| `annealed_landscape.py` | 退火-退火地形扫描（纯闭式） |
| `annealed_r0_verify.py` | R₀ 装配的有限 n 精确验证 |
| `annealed_alpha2m.py` | 朴素二阶矩失效边界 α_2m⁰(c) 精确表 |
| `annealed_w_machine.py` | 修正版 W 机器验证（禁核-核边） |
| `t_identity.py` | 精确恒等式 Σ(d_C(s)−1) = r_C + t + e(S′)（已排除） |
| `quench_probe.py` | 淬火二阶矩探针（F2/P1b 方向的决定性实验） |
| `quench_exact.py` | 淬火二阶矩精确机器 R₂（F2 重启的地基） |
| `quench_factor_bound.py` | 因子化上界 + 引理 Q（B-中介商森林双类 EGF；ν 层比率实验） |
| `phifact_v1.py` | φ_fact 判决器 v1（三层组装 + 判据 sup_t φ ≤ 2g_d） |
| `phifact_hi.py` | φ_fact 精度压实版（top-3 候选 + 8 起点 + 邻域精修） |
| `phifact_bigc_scan.py` | F2 大 c 侧 α_P2 快扫（复活判据 α_P2 > α_u=1−u_∞） |
| `phifact_de.py` | φ_fact 判决器 DE 增强版（内层 4 参数 differential_evolution，抓边界解 w=0/wB=1） |
| `phifact_de_scan.py` | DE 版快扫（修正 c≥6 内层欠收敛） |

---

## statphys/ — 统计物理：模型 → 实例 BP → 稳定性 → 权威口径 → 1RSB

### 空腔模型（Zhou-2013 伪森林）
`cavity_rs_energy.py`（RS / 能量型 1RSB 复现 θ）、`cavity_rs_entropy_scan.py`
（有限温度 RS + 熵截断 → θ_RS）、`cavity_audit.py`（用定理 E 审计空腔支）。

### 实例 BP（真图 loopy BP）
`instance_bp_er.py`、`instance_bp_er_scan.py`（收敛性扫描 → β_d）、
`instance_bp_rr.py`（RR 图，对论文 β_d 的直接检验）、
`instance_bp_rr_dampcheck.py`（K=16 阻尼闭环检验）、
`instance_bp_minsum.py`（min-sum 在带环实例上对暴力枚举的验证）。

### 稳定性与 β_d
`stab_stationarity.py`（驻定性检验）、`stab_conv_probe.py`（收敛性探针）、
`stab_tworeplica.py`（双副本扰动协议）、`stab_rr_beta_d.py` 与
`stab_rr_beta_d_curve.py`（RR 系综 β_d(K) 全曲线，复现论文相图）。

> ⚠ `stab_tworeplica.py` 的 **ER 数值**受逐指标混合阻尼 bug 污染（作废，勿引用数值）；
> 其**协议形态**（事件判据 + 先验稳态）被 `rs_local_stability.py` 继承。

### 权威 RS 口径
| 脚本 | 作用 |
| --- | --- |
| `rs_audit.py` | 口径审计：种群动力学 vs 实例 BP vs min-sum 三方交叉 |
| `rs_branch.py` | 分布级阻尼下重建 RS 不动点支 |
| `theta_rs_table.py` | θ_RS(c) 定表早期版（熵危机 + 零温双口径）；权威值以 `theta_rs_authoritative` 为准 |
| `theta_rs_authoritative.py` | **权威 θ_RS(c) 定表**（自适应分布级阻尼 + 环验证 + 二分熵危机）；碎片模式 `--c` |
| `regular_theta_rs.py` | **正则图 θ_RS(d) 定表**（定理 E′ 移植 M2；碎片 `--d`，第 173 轮；R805 修补扫描域后补测 θ_RS(7)=0.46139/θ_RS(9)=0.52173） |
| `theta_rs_refine.py` | **R811：θ_RS 危机值精化**（细二分 + 多 seed 误差棒 + de/dβ 误差预算——恒等式残差 H1噪声/H2真间隙判决） |
| `identity_g_vs_s.py` | **R810：恒等式全曲线双机器交叉验证**——G(1−e(β))（EGF）vs s(β)（popdyn）；修正 k-偏置后 β→∞ 渐近闭合 ⟹ 扩展熵机制 + 命题 R810-A 候选 |
| `er_1rsb_energy.py` | **R812：ER 能量型 1RSB（SP(y) y-扫描）**——θ_1RSB(c) vs θ_RS(c) 判决；c=6 初扫 ESS/N≈0 全程种群退化（σ<0 不可判），np_mul 提升诊断排程；**非严格**（空腔口径） |
| `pf_cycle_length_profile.py` | **R813：ℓ-分辨单环分量剖面**（u_{m,ℓ} 分解 + fugacity 比）——E[υ_ℓ]~ρ^ℓ、ρ=0.906–0.919 跨 d=4/5/6 ⟹ ρ<√(d−1) 全 PASS，SSC 可和性判据满足；剖面跨 d 近不变（近临界标度） |
| `rs_local_stability.py` | β_l(c) 重测：双副本**同阻尼**探针（RS-vs-1RSB 判据）
`theta_rs_c3_tail.py`（**R1046：c=3 的 RS 低温尾部重测（二机互校）**——`popdyn_rs` 在 $\beta\in[12,90]$、$N=2^{17}$、3 seed 上取 $e(\beta)$，模型外推（$a+b/\beta$ / $a+b/\beta^2$ / $a+b/\beta+c/\beta^2$ / Richardson-2pt/3pt）⟹ $\theta_{RS}(3)=0.1347\pm0.0004$，**与 LP 值 $1-\lim LP^*/n=0.1330$ 的 $+0.0018$ 差在 $\approx3\sigma$ 上为真** ⟹ 判决 ownership-LP 在 $c=3$ 不精确、(U)-via-LP 排除；附带：$s(44)\approx0$ ⟹ $c=3$ 是**临界边缘**（"无熵危机"应改述为"危机在 $\beta\approx44$ 退化"）；落盘 `cavity/theta_rs_c3_tail.json`） |
| `minsum_semantics_audit.py` | R220：min-sum 语义仲裁 I——从 QZZ C_ij 推出真 (B,C) 递归 B′=min(1+Σmin(B,C),ΣB)、C′=ΣB−max(B−C)⁺，树精确 DP 逐位验证 |
| `strict_bethe_free_energy.py` | R221：min-sum 语义仲裁 II——对数域严格 BP + 规范不变 Bethe 自由能；Z_Bethe 对暴力 Z 7 树×4β 逐位一致 ⟹ 代码 ms_update=严格模型精确 min-sum 的重参数化；循环图不动点成族 |

### 1RSB
`onersb_spy.py` — 零温 1RSB（SP(y)）的种群退化诊断与修复。
`gw_boundary_insensitivity.py` — GW 树消息边界不敏感性（F11(ii)，客观方法候选）。

---

## finiten/ — 有限 n 与流体对照

`fluid_vs_finiten.py`（连续流体策略在显式有限 n 图上是否达到流体检算值）、
`fluid_finiten_verify.py`（有限 n 独立验证）、`c15_recheck.py`（c=1.5 大 n 多种子复核）、
`essential_vertices.py`（核内本质顶点 p_j=P(本质|核度=j) 全枚举验证）、
`essential_pairs.py`（本质对概率 τ̄(i,j) 全枚举验证）、
`pseudoforest_decycling.py`（伪森林去环数 E0(G) 的精确 ILP：功能定向=局部因子 CSP 判据 + 暴力枚举零失配验证；决定性实验核归一 ρ_core≈0.174 与 θ_RS/n₂=0.1745 吻合）、`pseudoforest_heuristic.py`（伪森林去环数大 n 构造上界：贪心剥叶+最大度删+局部搜索，n=1e5，独立并查集+环计数验证）、
`pseudoforest_multiplicity.py`（伪森林最小删除集多重性精确枚举：blocking 约束 + 子指数"少解"⟹无凝聚）、
`forest_fvs_multiplicity.py`（森林 FVS 最小删除集多重性：MTZ 势函数无环 ILP，区分"森林唯一"与"伪森林少解"）、
`bethe_upper_bound.py`（R131：零温 Shearer 熵界验证——loopy min-sum Bethe 能量 θ_Bethe=Σf̂_v−Σf̂_e ≤ 精确 E₀，支持"Bethe 上界给 E₀/n≥θ_RS 下界、不需负关联/无凝聚"路线）、`regular_secondmoment_probe.py`（R175：正则图诱导森林数二阶矩集中性探针——bitmask 枚举 X_k、跨图比值 E[X²]/E[X]²≈1 不发散，支持"无度涨落 ⟹ 一阶矩精确"）、
`regular_overlap_probe.py`（R177：正则图二阶矩重叠分解——P(both 无圈|a) 呈 U 形，贡献峰在超几何均值 a≈k²/n，澄清"自平均=图间无度涨落"非图内 ν*=0）、
`regular_secondmoment_crit.py`（R180：正则图二阶矩临界标度——n=22/24 组合枚举，比值 1.03–1.09 不发散，确认 O(1) 自平均）、
`min_sum_gap.py`（R185：min-sum 紧性 gap 量级裁决——E₀(ILP)−θ_Bethe(loopy min-sum) 的 gap=O(1)、gap/n→0，上界缺口可经"紧性"闭合的候选）。\n`theta_gap_scaling.py`（R190：theta 图标度实验——两 hub+三条长 L 路的 gap=1−θ_Bethe 不随 L 衰减〔恒 O(1)〕，排除 R189 的"环闭合误差 O(λ^l)→o(1)"机制；根因=非交换极限+loop series 零温发散）。
`theta_chain_gap.py`（R191：链式 k 个 K_{2,3}（桥串联）gap 随 k 线性增长=Θ(n)，与 ER 2-核重叠二环的 gap=O(1) 对照——"桥分离⟹优势可加 / 重叠⟹优势局部化"精确二分，定位 R75/R186 扩号器耦合机制）。
`kn_gap.py`（R192：K_n 最稠密 2-连通 gap=Θ(n)，推翻 R191"2-连通⟹O(1)"）。
`vchain_gap.py`（R267：**顶点割链 gap 探针**——k 个 K_{2,3} 块以割点串联，无桥 Δ≤6；E₀=⌈k/2⌉ 精确、θ/块≈0.33 可加 ⟹ gap ≥ 0.17/块 线性增长，证伪 R192"有界度+无桥⟹gap=O(1)"；落盘 `vchain_gap.json`/`vchain_gap_long.json`〔400 seeds〕）。
`k23_chain_family.py`（R291-R294：K_{2,3} 单块对称破缺族（残差 0、θ=1−x）+ 链平移不变族（残差 ~5e-17、θ=(2k−1)m、m≤1/5）的显式 (γ,ρ) 参数化）。
`chain_gap_rigorous.py`（R295/R296：**链与环 gap ≥ k/10 严格化四件套**——均匀不动点族代数（链 θ=(2k−1)m、环 θ=2km）+ E₀=⌈k/2⌉ 暴力独立验证 + 可达性（min-seed 消息逐位属族、族顶精确命中；环 k=6 有 2/40 族外不动点的诚实记录）+ Jacobian ρ-块泛函图结构（横向 |λ|≤1）；含 ring 构造/平衡 2-割核验/引理 R297-A 一般均匀族机器（uniform_family_msg/m_max_graph/two_core/sample_er_core）；落盘 `finiten/chain_gap_rigorous.json`）。
`loopy_vectorized.py`（R339：**向量化 loopy min-sum**——段式归约消息更新 + 能量公式、初始化顺序复刻标量版；验证门全过（链/环/ER 收敛能量逐位 <1e-8）、~10³-10⁴ 加速（d=6 n=150 单 seed 0.18s）——解锁多 seed×多实例扫描，R341 的 d678_selection_scan.json 即其产物）。
`ring_gap.py`（R268：环化 2-连通版 gap 仍累积至 2.78@k=14 ⟹ 2-连通不充分，判据须"无 O(1)-平衡顶点割"；落盘 `ring_gap.json`）。
`grid_gap.py`（R192：2D 网格 gap≈0，girth Θ(log n) 非必须——五例二分初稿 gap=o(n)⟺有界度+无桥，**R267/R268 修正**：判据实为有界度+无 O(1)-平衡顶点割）。
`bridge_additivity.py`（R194：桥连两 K_{2,3} gap 子可加〔0.516≪1.243〕，桥可加性证伪；"桥收紧/chord 放松"机制——gap 由 chord 圈空间驱动）。
`lp_gap.py`（R196：LP 松弛积分性间隙=E₀−LP=Θ(n)〔ER 间隙/n≈0.05、K_n 0.27-0.31〕，而 min-sum gap=o(n)——关闭"LP 渐近紧"路线，确认 min-sum 紧性系 Bethe 树结构特有）。
`regular_gap.py`（R199：d=4 正则图（大 girth）min-sum gap=0–0.667 多处精确为 0，对照 ER 2-核 O(1)——验证 Macris-Vuffray 大 girth ⟹ gap→0 机制，正则图 P2 证明路线）。
`regular_reconstruction.py`（R203/R205：正则图点质量 KS 重构特征值 (d−1)ρ(J)²，零温解析公式 ρ(J)=(d−3)/(d−1)、d_c=5——定理 E′ 对 d=4 无条件）。
`delta_popdyn_lyapunov.py`（R222：δ-规范零温形状动力学——min-sum 消息模平移=单标量 δ=B−C，1 维递归 δ′=max(δ_k)⁺−(Σδ_k⁺−1)⁺；扰动追踪 λ(∞,3)≈0.25–0.28≪1，零温局部稳定余量巨大）。
`delta_lyapunov_scan.py`（R223：λ(∞,c) 大 c 扫描——零温重构阈值 c*≈5 与正则图 d_c=5 吻合，统一两系综凝聚图景；tie 两极端约定稳健性）。
`tilde_census_probe.py`（R228：census 算子 T̃ 谱独立重建——冻结种群 + 分位箱 δ-可测投影 + 幂迭代；主特征向量近常数 + 弱调制；**去均值压低谱 ×4 的教训 D-33**；R229 对象裁决：带 J census（KS 重构）vs 无 J 分布线性化 T̃₀）。
`delta_structure_curve.py`/落盘 `delta_structure_curve.json`（R233/R235：平稳 μ_δ 结构曲线——低 c 两原子结构〔0 原子 + 帽原子 0.5，R257 修正旧"准帽带"误读〕、c≥3 光滑化）。
落盘：`tilde_rho_curve.json`/`tilde_rho_curve_clip.json`/`tilde_census_probe.json`/`tilde_operator_certified.json`（R227/R230/R234 **旧口径已作废**：ρ≈0.58/c*≈3.47 系 |E[ΣJ]| 伪象，见 D-37/R276；忠实权威值见 `census_faithful_scan.json`/`census_faithful_cert.json`）。
`census_c1_authoritative.json`（R260-264 **旧口径已作废**：幂迭代主代码 J=w−shift 全部槽位 + 逐粒子投影去相关 ⟹ ρ=|E[ΣJ]| 伪象，见 D-37/R276；忠实权威值改见 `census_faithful_cert.json`）。
`census_j_convention.py`（R260-263 + **R276/277 修正**：**J 约定审计脚本**——C1（双侧导数、数学正确）/C0（代码口径）/C2（仅正输入）三约定 **忠实口径**幂迭代测 ρ〔子代按冻结真值箱读取，D-37〕；用法 `python research/finiten/census_j_convention.py [c...]`，落盘 `finiten/census_j_convention.json`；权威忠实值见 `census_faithful_cert.json`：C1 ρ(3)≈0.93–0.95、C0 ρ(3)≈0.956、C0 穿越 c≈3.1）。
`tilde0_faithful_retest.py`（R316 子代理：**无 J 分布算子 T̃₀ 忠实重测**——ρ=1.23–3.87>1 全 c 且随 c 近似线性，旧值 0.17-0.20（R229）不可复现作废；叶状结构（天花板=ess sup 精确守恒量、θ>1/2 叶蒸发）；类内唯一性正确形态（叶内符号算子收缩+陷阱域）与 Lasota–Yorke 深工具路线；落盘 `finiten/tilde0_faithful_retest.json`）。
`census_eigfunc.py`（R555：**census 本征函数形状提取**——忠实口径幂迭代收敛后提取本征函数 g 随 δ 分位形状；c=3 结果 g(δ) 全负（除 δ≈0.34 窄正带）、帽原子(δ=0.5) g=0；落盘 `finiten/census_eigfunc.json`）。
`census_t2.py`（R559：**T̃² 正性检验 + 退火/淬火对象区分**——淬火 √ρ=0.972(c=3) ≠ 退火 ρ=0.945，确认对象差别（D-37/R226 同族）；落盘 `finiten/census_t2.json`）。
`planting_c3.py`（R569：**单 ℓ-环森林多项式精确验证**——poly(C_ℓ)=(1+t)^ℓ−t^ℓ（ℓ=3..10 逐位），环与树唯一差=全环项 t^ℓ；落盘 `finiten/planting_c3.json`）。
`census_spectrum.py`（R574：**census 算子完整谱**——显式离散化 M×M 矩阵对角化；c=3/M=300/N=65536 ρ=0.9126、顶 6 本征值 [0.9126,0.9017,0.8994,0.8867,0.8794,0.8722]、谱隙 0.0109；用法 `python research/finiten/census_spectrum.py [c] [M] [N]`；落盘 `finiten/census_spectrum.json`）。
`census_wA.py`（R575：**乘法部 w_A= P(S≤1|δ′=x) 测量**——sup w_A=1.0 @ δ′=0.5（帽原子，分支 B 不可达）；落盘 `finiten/census_wA.json`）。
`census_wA2.py`（R575b：**乘法部 w_A 连续部上界**——限 δ′<0.5：c=3 sup_cont_wA=0.9848、c=1.5/2/4 = 0.9494/0.8513/1.0000；判定乘法部支配假设部分否定；落盘 `finiten/census_wA2.json`）。
`census_absrho.py`（R576：**符号相消严格度量**——同 seed 同口径建 T̃ 与 T̃_abs（|J_k| 权重非负算子）双矩阵对角化；c=3 ρ(T̃)=0.9126 < 1 < ρ(T̃_abs)=1.3564、相消增益 0.4438 ⟹ 正算子族形式化排除（定理 R576-A）；用法 `python research/finiten/census_absrho.py [c] [M] [N] [iters]`；落盘 `finiten/census_absrho.json`）。
`census_threshold.py`（R579：**census 重构阈值 c\* 定位**——矩阵法扫大 c 的 ρ(C1) 曲线；c\*≈7.0（ρ 穿越 1，c=7 种子双峰=相变签名，c≥7.1 一致超临界）；与有限 β β_l<β\* 失稳交叉验证；用法 `python research/finiten/census_threshold.py [M] [N] [iters] [seeds]`；落盘 `finiten/census_threshold.json`）。
`census_phasediagram.py`（R581：**census 完整相图**——ρ(C1)/天花板 θ_max/序参量 P(d>0) 三曲线 c∈[1.5,10]；两阶段结构：天花板坍缩 c_ceiling≈4.2–4.5（光滑）+ 重构相变 c\*≈7.0（一阶）；用法 `python research/finiten/census_phasediagram.py [N] [M] [burn] [seeds]`；落盘 `finiten/census_phasediagram.json`）。
`skeleton_girth.py`（R586/R587：**MV tropical L3 骨架 Moore 界验证**——ER c=3 2-核建分支骨架（压缩度-2 顶点，每核心边无向处理一次），测骨架 girth=min 环上分支顶点数；实测 girth=2.00 恒（80 实例全 2，无纯环/无单分支环）、|B|≈n/2（Θ(n)）、远优于 Moore 界 2log₂|B|+3≈14.5–20.5 ⟹ min δ(C)=2 常数，相位自由下 gap≤2=O(1)；R587 修正两处 bug（骨架边双计数伪影、度-2 路径误判纯环），结论不变；用法 `python research/finiten/skeleton_girth.py`；落盘 `finiten/skeleton_girth.json`）。
`mindelta_dichotomy.py`（R588：**min-δ 二分实验**——K_{2,3}/链/环/网格/K_n 的骨架 girth 对照；min δ=2 于链/环〔gap=Θ(n)〕与网格〔gap=O(1)〕不区分两区制，判别量是相位 s(F)（链/环短环被割点相位锁定、ER/网格自由）；K_n min δ=3 为稠密第三通道；修第三处 bug〔parallel-edge 检测按顶点重数〕；用法 `python research/finiten/mindelta_dichotomy.py`；落盘 `finiten/mindelta_dichotomy.json`）。
`theta_sensitivity.py`（R594：**theta K_{2,q} 重构敏感度闭式 + 饱和定理**——闭式 K_theta=[2α²f²+α⁴g'(α²)]/p²（f=≥2 spoke 概率、p=P(S 森林)、g' 显式），4-state 蛮力枚举独立验证（q=2..5 差 <1e-6，与 R591 实测 0.545/1.349/2.03/2.48 吻合）；**饱和定理 R594-B**：q→∞ 时 K_theta→2α²/(1−α²)² 有界（=单坏边敏感度），naive C(q,2)·K_single→∞、抑制因子~q²α⁴/(1+α²)²→∞；首版漏 (1,1) 交叉项被蛮力抓出修正（D-16）；用法 `python research/finiten/theta_sensitivity.py`；落盘 `finiten/theta_sensitivity.json`）。
`cluster_sensitivity.py`（R595：**一般环簇 K_H 通用计算 + 骨架归约**——森林对剖面 N[s][t][o] 精确 Fraction 算术算 K_H=(1/p²)∂Z/∂ν；验证 naive「分支顶点计数」K≤|B|·α²/(1−α²)² 被饱和骨架证伪（饱和 triangle K_sat=8.82>4.32），正确界=骨架归约 K_H≤K_sat(skel(H))（骨架独立集敏感度，theta/triangle/square 骨架各 2.88/8.82/7.97）；K_sat 有界 ⟺ 骨架有界度（连接 MV 条件）；用法 `python research/finiten/cluster_sensitivity.py`）。
`skeleton_ksat.py`（R598：**K_sat(骨架) 闭式定理 + 精确验证**——K_sat(G)=Σ_v[(α−q_v)/(α(1−α))]²（q_v=硬核边际占有），三行因式分解证明（g(σ_v)=h(x_v)h(y_v)，h(0)=1/(1−α)、h(1)=−1/α）；13 图 Fraction 精确枚举（蛮力独立集对剖面 vs 闭式）全匹配且与 R596 逐位一致；用法 `python research/finiten/skeleton_ksat.py`；落盘 `finiten/skeleton_ksat.json`）。
`tree_bp_ksat.py`（R599：**树硬核 BP + 有界度 q_v 下界 + K_sat 上界**——硬核 BP 递推 m_{u→v}=αΠ(1−m_k)/[(1−α)+αΠ(1−m_k)]（树上精确，4 树逐位 0 差）；q_v≥α(1−α)^{Δ−1}/(1+α(1−α)^{Δ−1})（Weitz 树，星中心 tight）；K_sat≤|V|/[(1−α)²(1+α(1−α)^{Δ−1})²]；用法 `python research/finiten/tree_bp_ksat.py`；落盘 `finiten/tree_bp_ksat.json`）。
`forest_ksat.py`（R602：**K_H 一般闭式（R598 推广）**——对任意森林模型 K_H=Σ_v[(α−q_v)/(α(1−α))]²，q_v=森林边际；5 例与 cluster_sensitivity 蛮力逐位一致；骨架归约 R595-A ⟺ 单调性 q_forest≥q_skel（数值验证）；用法 `python research/finiten/forest_ksat.py`；落盘 `finiten/forest_ksat.json`）。
`monotone_ksat.py`（R603：**骨架归约三步证明链 + q_extra≥q_indep 数值坐实**——{indep}⊆{forest}（contrapositive）+ 凸组合代数 ⟹ 单调性 ⟺ q_extra≥q_indep；6 簇验证 q_extra 大幅 ≥（theta q_extra=1.0 vs q_indep=0.4、triangle 0.697 vs 0.286、square 0.648 vs 0.353）；用法 `python research/finiten/monotone_ksat.py`；落盘 `finiten/monotone_ksat.json`）。
`l1_tropical_check.py`（R604：**L1 tropical 恒等式 gap≤C·min δ 小图验证**——命名图算 gap=E₀−θ_B 与 min δ=骨架 girth；gap≤0.38·δ 全例成立（C≈0.4）；纯环 δ=0/gap=0、theta δ=2/gap=0.62、bowtie δ=2/gap=0.76、K4 δ=3/gap=0.14；配合 L3 min δ=2 ⟹ gap=O(1)；用法 `python research/finiten/l1_tropical_check.py`；落盘 `finiten/l1_tropical_check.json`）。
`census_t2_positive.py`（R606：**T̃² 正性检验 + Collatz–Wielandt 排除**——T̃² 负条目 26.5%（min −0.139）⟹ 任何 k 次幂非正（(−w_B N)^k 奇次恒负）⟹ 正算子证书路线排除；ρ(T̃²)=0.8328=0.9126²；用法 `python research/finiten/census_t2_positive.py [c] [M] [N] [iters]`；落盘 `finiten/census_t2_positive.json`）。
`skeleton_reduction_verify.py`（R608：**骨架归约 R595-A 扩展验证（7 簇）**——直接比较 K_H vs K_sat(skel)，含非均匀 triple_theta；7 簇全过（theta_q2..5 ≤ 2.880、triangle ≤ 8.816、square ≤ 7.972、triple ≤ 8.816）；用法 `python research/finiten/skeleton_reduction_verify.py`；落盘 `finiten/skeleton_reduction_verify.json`）。
`pf_relax_gap.py`（R405：**E₀/φ/u 精确 ILP 联合测量**——同一图上伪森林去环 E₀（成对因子 ILP）+ 森林 FVS φ（MTZ，复用 forest_fvs_multiplicity）+ 最优伪森林的单环分量数 u（分量分解）；**2-核归约**加速 + 核归一密度 ρ_core=E₀/n_core（D-28 消泊松边数涨落）；ER c=3 测得 ρ_core=0.1730/0.1752 @ n=200/400 vs 预言 0.1745 ⟹ E₀/n→θ_RS(3)=0.1348；落盘 `finiten/e0_er_c3_core.json`/`pfphi_er_c3.json`/`pfphi_reg_d5.json`/`pfphi_reg_d6.json`）。
`er_minsum_gap.py`（R415：**ER min-sum 紧性 gap=E₀−θ_B 的更大 n 测量**——E₀ 精确 ILP + θ_B 向量化 loopy min-sum（20 seeds 取 min，D-35）；n=150–400 实测 gap ≈0.5–0.67 = O(1)、gap/n→0.0024–0.0036，把 F13"ER 2-核 gap=O(1)"证据从 n≤40 推到 n=250+；落盘 `finiten/er_minsum_gap.json`）。
`gapnu_exhaustive.py`（R419：**conj:gapnu（E₀−θ_B ≤ ν）穷举验证**——精确 E₀ + θ_B + ν（小 n 子集枚举精确最大不交环）；n≤5 全图 760 + n=6/7 随机 280 = **1040 例零违例**；落盘 `finiten/gapnu_exhaustive.json`）。
`census_blockverify.py`（R715：**census 块上三角独立复现**——正区/负区分块后核验 T̃=[[0,B_np],[0,A_pp]]（|T[pos,neg]|≈0、|T[neg,neg]|=0、ρ(A_pp)=ρ(T̃)=0.9031 精确相等），并核验 A_pp 的 Z-矩阵性（非对角≤0、对角=p_A）；用法 `python research/finiten/census_blockverify.py [c] [M] [N]`；落盘 `finiten/census_blockverify.json`）。
`census_m1.py`（R715：**正算子 M₁=(1−p_A)⁻¹N_pos 的谱**——λ=1 是 A_pp 本征值 ⟺ −1∈σ(M₁)；实测 ρ(M₁)=349、min real eig=−8.37、dist(−1,σ(M₁))=0.074 ⟹ −1∉σ(M₁)（与 λ*=0.906<1 一致），但 ρ(M₁)≫1 ⟹ "谱回避 −1"是 generic 弱条件非捷径；用法 `python research/finiten/census_m1.py [c] [M] [N]`；落盘 `finiten/census_m1.json`）。
`census_density.py`（R719：**平稳分布 μ 的密度正性核验**——正区 (0,ceiling) 50 箱直方图零空隙（c=3/4 全过、最小箱占比 7.1e-3/6.3e-3）⟹ f 全正、无原子 ⟹ sup_ess p_A<1 的 minorization 前置闭合；用法 `python research/finiten/census_density.py [c] [N]`；落盘 `finiten/census_density.json`）。
`census_copyrate.py`（R725：**拷贝繁殖率 R(x)=f_A(x)/f(x) + 密度上界结构**——measure map 分解 T=T_A(拷贝)+T_B(耗尽) ⟹ 精确方程 f=R·f+f_B ⟹ f=f_B/(1−R)；正确公式 R(x)=(1/p)Σ_k P(K=k)k·F⁺(x)^{k−1}·Q_k(x)；实测密度奇异指数 α≈0（平坦有界、无幂律奇异）+ sup R(x)=0.912<1（均匀拷贝次临界，余量 ~0.09）；密度上界 ⟺ sup R<1 + f_B 有界（卷积），R275 区间认证的"μ 密度上界"前置数值坐实；用法 `python research/finiten/census_copyrate.py [c] [N] [seeds]`；落盘 `finiten/census_copyrate.json`）。

---
`census_power_norm.py`（R731：**census 算子幂范数证书探针**——T̃=T_A−T_B 分解（T_A 选择支次马尔可夫 ‖·‖_∞=0.9978、T_B 耗尽支 ρ=1.2469、ρ(T̃)=0.9085）+ ‖T̃ⁿ‖_∞ 曲线（6.19→0.916@n=8→0.171@n=25）；结论：幂范数证书原理可行但被浮点天花板原子污染，须先无原子化；用法 `python research/finiten/census_power_norm.py [c] [M] [N] [iters] [nmax]`；落盘 `finiten/census_power_norm.json`）。
`census_init_check.py`（R732：**census 不变域审计脚本**——比较 init∈{U(−1,1), U(−1,1/2)} × clip∈{off,on} 的 ρ；证明 `popdyn_delta` 默认 init U(−1,1) 含越域粒子（δ>1/2）且**永久保留 13.6%**（burn 250→4000 不衰减），使 ρ 在 c ≥ 7 处定性错误（c=8: 1.83 vs 0.96）；**撤销 R579-R582 的"重构阈值 c\*≈7.0"**；落盘 `finiten/census_init_check.json`/`census_init_M_sweep.json`/`census_init_cscan.json`/`census_init_maxmember.json`/`census_init_confirm.json`）。
`ceiling_collapse.json`/`ceiling_copyrate.json`/`f14_truncation.json`（R731/R733：天花板坍缩曲线 θ_max(c) 细表（c_ceiling≈4.1–4.2）、天花板复制率判据 R(θ)、Poisson 截断度误差预算（F14 用））。
`corehd_minimize_boost.py`（R740：**F15 探针——CoreHD 删除集 + 局部反删 boost**：从零实现 CoreHD（逐点删当前核最大度 + 剥叶级联）与贪心反删最小化，**独立并查集验证补集为森林**并与严格下界 ℓ 做相容性检查（首版三处静默 bug 即由此抓出，见 D-47）；结论：反删增益 o(1)（0–3 顶点，密度 ≤1.5e-4 且随 n 衰减）⟹ 局部反删不能闭合 u_∞−θ_RS=0.006；副产品 = u_∞ 流体极限的独立交叉验证（差 ≤0.6%）；用法 `python research/finiten/corehd_minimize_boost.py [c] [n1,n2,...] [seeds]`；落盘 `finiten/corehd_minimize_boost.json`）。
`ceiling_copyrate_half.json`（R739：**天花板坍缩判据** R(1/2)=Σ_k P(K=k)kQ_k(1/2) 随 c 的穿越 ⟹ c_ceiling≈4.25）。

`orient_anneal.py`（R749/R750：**CoreHD 自实现 + 定向 1-翻退火**——heap 陈旧项回推 + `isdeleted` 显式计数；u_∞ 第三条独立复现（n=1e5，c=3/4/6 差 ≤0.1%）；Φ 差分 ΔΦ=−1[o_t=2]+1[o_h=1]，从 CoreHD 定向出发 **#(Δ=−1)=0**（严格局部最优）、2000 万步退火零改进、随机初值只到 0.147；用法 `python research/finiten/orient_anneal.py [n] [c] [seeds] [steps]`；落盘 `finiten/orient_anneal.json`）。
`orient_local_search.py`（R749：**定向 1-翻确定性局部搜索**（本弧先导版，结论与 orient_anneal 一致：静态"高度数作尾"初始化下收敛到 0.234 ≫ 0.1411，说明初始化与邻域同等重要）；落盘 `finiten/orient_local_search.json`）。
`unboost_pf.py`（R751：**伪森林规则的集合级反删 boost**——推广 R740 的森林规则：t 可加回 ⟺ **k ≤ #tree + 1**（k=deg_A(t)、#tree = 邻居所落不同分量中的树分量数，cyclomatic = k − #tree）；n=1e5 增益 3/1/13/8/18/7 顶点（c=3/4/6）⟹ o(1)，G−S 逐分量 cyclomatic ≤1 独立并查集核验；用法 `python research/finiten/unboost_pf.py [n] [c] [seeds]`；落盘 `finiten/unboost_pf.json`/`unboost_pf_scan.json`）。

`score_greedy.py`（R760：**2-跳"损伤感知"贪心评分族**——score(v)=d_v−γ·#{u~v 存活 : d_u ≥ J}，堆式 lookahead（候选池 8、未选中者含终止哨兵一律回推，D-51）；c=3 最优变体仅增益 13–18 顶点且 n 增 4 倍不增 ⟹ o(1)；用法 `python research/finiten/score_greedy.py [n] [c] [seeds]`；落盘 `finiten/score_greedy.json`）。
`e0_vs_corehd_scaling.py`（R761：**同图精确 E₀（ILP）vs CoreHD 的标度对照**——同种子同图同时算两者，核归一消涨落；75 例（n=200/300/500）给 E₀/n_core = 0.1765/0.1736/0.1745 ≈ θ_RS/n₂ = 0.1745，同图 CoreHD = 0.1892/0.1854/0.1848 ⟹ 算法缺口 0.006（n 单位）；用法 `python research/finiten/e0_vs_corehd_scaling.py [n列表] [seeds] [ilp时限]`；落盘 `finiten/e0_vs_corehd_scaling.json`）。

`census_kernel.py`（R772：**核平滑（NW）在线口径 census 谱**——把分位箱投影换成核平滑；**判据级不可用**：在线幂迭代每步重抽输入 ⟹ 单步范数比值方差主导（c=3 越域 0.928 / 不变域 0.994；c≥8 噪声 0.89–6.17），已由 D-54 注销；用法 `python research/finiten/census_kernel.py [cs] [N] [seeds]`；落盘 `finiten/census_kernel.json`）。
`census_kernel_crn.py`（R772 前哨：**冻结输入结构（CRN）版**——IQR 仍 2–3%，仍未达判据级；落盘 `finiten/census_kernel_crn.json`）。
`census_matrix_audit.py`（R774：**census 矩阵口径的 2×2 审计**（初始化{不变域/越域} × 输出箱{硬/软窗}）——不变域+软窗 **ρ(3)=0.8874（余量 11.3%）**、不变域+硬箱 0.9049、越域+硬箱 0.9123（逐位复现 R574 的 0.9126 ⟹ R574 值应记为被污染）；用法 `python research/finiten/census_matrix_audit.py [c] [M] [N] [W]`；落盘 `finiten/census_matrix_audit.json`）。
`census_soft_cscan.py`（R775：**软窗+不变域口径的 ρ(c) 全扫描与余量曲线**；落盘 `finiten/census_soft_cscan.json`）。
`e0_reg_scaling.py`（R773：**M2 系综精确 ILP 规模化**——随机 d-正则图同图精确 E₀（成对因子 ILP）+ 精确 φ（MTZ）；d=5,n=80：E₀/n=0.3875 且 gap≡0（3/3）；try/except 单点包裹（D-52）；落盘 `finiten/e0_reg_scaling.json`）。

---

`census_density_op.py`（R789：**无原子密度口径 census**——状态 =（0 原子质量 a，(0,X] 上分段常数密度），迭代 ν↦T(ν) 时 **max 从 kF^{k−1}f 精确重抽**（非逐位拷贝已有粒子）⟹ 不制造"浮点天花板原子"；含四初值唯一性检验（两两 TV）；用法 `python research/finiten/census_density_op.py [c] [M] [nsamp] [iters] [seed]`；落盘 `finiten/census_density_op.json`）。
`census_lin_definitional.py`（R789：**census 的"定义级"线性化（前向导数算子）**——A[b,j]=dΦ(b)/dε_j，由"被标记槽位取值 x 时输出"的显式公式 ψ(x;D_o,S_o)=max(0, max(x,D_o)−(S_o+x−1)⁺) 精确给出；在 4 原子测度上与**全枚举**逐位吻合（MC/暴力 = 1.00/1.00/1.04）；**归一化必须除以样本数**（除槽位数会引入 1/c 因子，见 D-55）；同时报告 ρ(A)、ρ(|A|)、‖A‖_∞、‖A‖_2；用法 `python research/finiten/census_lin_definitional.py [c（逗号分隔）] [M] [nsamp] [iters] [reps] [seed]`；落盘 `finiten/census_lin_definitional.json`）。
`census_crn.py`（R789：**共同随机数(CRN)验证器**——与测度无关的随机数抽取顺序（先 K，再 ua/u1/u2），用于有限差分与输运衰减比；用法 `python research/finiten/census_crn.py [c] [M] [nsamp] [iters] [eps] [T] [seed]`；落盘 `finiten/census_crn.json`）。
`census_threshold_pin.py`（R791/R793：**阈值 c\* 钉死网格**——阻尼密度迭代 + 定义级前向算子，主网格 × 4 seeds 误差棒 + 6 轴稳健性 + Markov 核 P=L/c 双对象交叉验证（ρ(A)=c·ρ₂(P) 逐位，引理 R792-A）；`--refine` 加密 5.55–5.7 与 M-偏置映射；结论 **c\*(M100)=5.52±0.03、连续 5.5±0.1**；用法 `python research/finiten/census_threshold_pin.py [--quick|--refine] [--workers 8]`；落盘 `finiten/census_threshold_pin.json`）。
`census_mode_diag.py`（R794：**顶模诊断**——线性响应 corr(x₀,x₁) vs 分块 lumping（{0 原子}/band(0.40–0.47)/其余 2×2/3×3/4×4 主特征值）对 ρ(A) 的解释力判决，引理 R792-A 的解析化下一步；用法 `python research/finiten/census_mode_diag.py [cs] [M] [nsamp] [iters] [reps]`；落盘 `finiten/census_mode_diag.json`）。
`census_eig_profile.py`（R796：**顶本征向量 M-收敛性**——c × M ∈ {100,200,400} 的 A 顶本征向量（符号固定、L2 归一）插值到公共网格算两两 L1 距离：偏差 O(1/M) 收敛 ⟹ 连续本征函数存在、Fredholm 方程 Pφ=φ/c 谱方法可行；用法 `python research/finiten/census_eig_profile.py [cs] [seed]`；落盘 `finiten/census_eig_profile.json`）。
`census_killed_chain.py`（R797：**killed 链再生结构判决**——0 为再生原子，Q = 内部→内部 killed 核；测 ρ(Q)、QSD 与顶本征向量内部部分的形状对照、重启分布 β；判决 ρ(Q)=0.50–0.62 ≫ ρ₂(P)=0.18–0.24 ⟹ QSD 路线排除、λ 位于 Q 谱内部、特征方程 λ=b₀+⟨p,(λ−Q)⁻¹β⟩ 须 Cauchy 变换意义（符号相消 = resolvent 变号）；用法 `python research/finiten/census_killed_chain.py [cs] [M] [nsamp] [iters] [reps]`；落盘 `finiten/census_killed_chain.json`）。
`census_fminus_curve.py`（R809：**F₋(c) 逐 c 曲线——flip 分岔的标量化判决**——renewal 特征方程 μ = b₀+⟨p,(μI−Q)⁻¹β⟩ 的负根 vs 直接对角化 λ_atom/c 逐位对照 + F₋(c)=1/c+b₀−⟨p,(Q+I/c)⁻¹β⟩ 零点与 c\*=5.52 重合精度；S1 证明骨架的数值面；用法 `python research/finiten/census_fminus_curve.py [cs] [M] [nsamp] [reps]`；落盘 `finiten/census_fminus_curve.json`）。
`ms_guided_corehd.py`（R804：**min-sum 消息引导 CoreHD——conj:algogap 判决性实验**——分数 f̂_v 的静态/动态 decimation 三变体对照；dynW 较 CoreHD 改进 0.004–0.005 核单位、闭合缺口一半以上、消息信息须动态刷新；用法 `python research/finiten/ms_guided_corehd.py [c] [n] [seeds] [batch_frac]`；落盘 `finiten/ms_guided_corehd.json`）。
`regular_secondmoment_pf.py`（R807/R808：**正则图诱导伪森林二阶矩探针 + 塌缩对照**——子集级森林/伪森林双计数（并查集暴力验证），d=4/5/6 的 ratio_pf 随 n 收敛到 1（d=6: 1.60→1.036 @n=18→26）⟹ R806-A 归约链无阻碍信号；用法 `python research/finiten/regular_secondmoment_pf.py [n1,n2] [seeds] [d]`；落盘 `finiten/regular_secondmoment_pf.json`/`_d56.json`）。
`census_blockid_diag.py`（R800：**分块恒等式失败诊断 → flip 结构发现**——顶 8 本征值复部/g₀/Σg 检查 + μ\* 与 spec(P11) 距离 + 条件数 + F 剖面 + 谱关系验证；发现超临界区顶模为**负**本征值（flip 分岔）、内部模族 c≤8 全程 <1；用法 `python research/finiten/census_blockid_diag.py [cs] [M] [nsamp] [iters] [reps]`；落盘 `finiten/census_blockid_diag.json`）。
`census_flip_track.py`（R801：**带号 atom 模追踪**——按 max|g₀| 识别 atom 模，追踪其带号本征值 λ_atom 与内部族顶 λ_int；−1 穿越 = 阈值 c\* 的干净估计器（绕开模次序洗牌）；λ_atom = −0.969(5.4)→−1.003(5.55)→−1.479(8)→−1.776(10) = −ρ(c) 全程；用法 `python research/finiten/census_flip_track.py [cs] [seeds] [M] [nsamp] [iters] [reps]`；落盘 `finiten/census_flip_track.json`）。
`e0_reg_d6swap.py`（R795：**M2 精确 ILP 规模化（swap 采样器版）**——d=6 n=100 / d=7 n=60,80 精确 E₀（成对因子 ILP）+ φ（MTZ），补 e0_reg_scaling.py 的拒绝采样在高 d 失效（D-20）；逐实例落盘、断点续跑、φ 时限封顶 300 s；用法 `python research/finiten/e0_reg_d6swap.py [d] [ns] [seed] [tlim] [tag]`；落盘 `finiten/e0_reg_<tag>.json`）。
`verify_decomp_R962.py`（A29 验证批 EXH-1：**R962 可行性结构分解定理全枚举验证**——A 可行 ⟺ A=C⊔F，(S1) G[C] 为圈的并、(S2) G[F] 森林、(S3) G[F] 每分量 ≤1 条挂边入 C，且 C=2-核(G[A])；全部 n≤5 的图 + ER(n=6..12) 抽样共 **1521 图 / 157258 组 (G,A) 零失配**；同批验证 R959(i) 提取不等式（0 违例）、拟阵交换公理（n≤4 全 75 图满足 ⟹ 最小反例 n≥5）、**R961(ii) 填充表示勘误**（等式形态 1275 失配、诱导完备修正后 0 失配、上界形态 0 违例）；落盘 `finiten/verify_decomp_R962.json`）。
`verify_entropy_R960.py`（A29 验证批 EXH-2：**R960 等价链的有限精确核验**——ER(n=12/14/16) 14 实例的精确 N_k：(a) Laplace 有限形态 gap ≤ log(n+1)/n 全过；(b) R942(C) 确定性倾斜不等式全过；(c) **k↦log N_k 严格凹（14/14 零违例）**；(d) 退火/淬火率的分叉读数；落盘 `finiten/verify_entropy_R960.json`）。
`verify_logconcavity.py`（A29 验证批 EXH-3：**对数凹性压力测试 ⟹ 新猜想 conj:ULC-pf**——全部 n=6 的 32768 图全枚举 + n=7 抽 4000 + n=8 抽 800 共 **37568 图零违例**，且最小值由空图取到、恰等于二项式比 [(k+1)(n−k+1)]/[k(n−k)]（n=6,k=3 → 16/9）⟹ 与"$N_k/\binom{n}{k}$ 超对数凹"最强形态相容；落盘 `finiten/verify_logconcavity.json`）。
`verify_conj_pfsmallgap.py`（A29 验证批 NUM-1：**conj:pfsmallgap 扩展 + R404-A 机制对照**——ER c=3/4 的 n=250/400 与 reg(5) 的 n=80/120 各 3 seed，E₀（成对因子 ILP）与 φ（MTZ）精确对照，报逐规模分布（D-50）并核对 φ ≤ E₀+u；逐点 try/except（D-52）；落盘 `finiten/verify_pfsmallgap.json`）。
`verify_nu_dual.py`（R1025/R1026/R1029/R1031：**ownership-LP 的 (λ,ν) 对偶形态与盒式证书的判定**。四模式：`small c n列表` = primal LP/完整双/约化双三量互校 + 随机 ν 的 Φ≤E₀ 抽查（$E_0$ 由 2-核判据全子集暴力算，$n\le14$）；`e0 c n列表` = 同图 `LP*` 与 **ownership ILP**（$x,y$ 全整，逐字等价于伪森林）对照，核验 $LP^*\ge n-E_0$；`profile c列表 K` = Poisson 剖面上盒式泛函的**度常数/int 型最优值**；`big c列表 n列表` = 图级 $\nu$-LP 的 $\max_\nu\Phi/n$ 与常值 ansatz 对照（大 $n$）；`struct c n` = 约化双最优解形态（$\nu$ 按度、$\lambda$ 与 $\max(\nu_u,\nu_v)$/$\min$ 的关系）。结论：L-U/L-U′/L-U″/L-U‴ 与"盒式不充分"（见 §2.9/§2.10）。**纪律**：改 LP 必先跑 `small` 三量互校（逐边约束符号本会话已错 3 次）。
`lp_load_field.py`（**R1044：负荷形式的精确 epigraph-LP 机器**——`min sum_e s_e + sum_v p_v` s.t. `M_v>=s_e`、`p_v>=1+M_v-A_v`，变量 m+2n，HiGHS 精确到 1e-16；模式 `validate`（20/20 与原始 ownership LP 逐位一致 + 利润恒等式 `cost=n+sum g_v` + 地板 `sum_{d>=2} d/(2(d-1))+#{d<=1}` 零违例）与 `scale c n列表 seeds tag`（LP*/n、tax、sat 分数随 n 标度）；落盘 `finiten/lp_load_field_*.json`；**取代** `verify_loadform_duality.py` 的 L-BFGS-B 口径，后者 L1/L2 失败系优化器在非光滑 max 处停滞）。**R1179-A：`scale` 模式的 $1-\mathrm{LP}^*/n$ 已升入 P3 下界表（$\ell_{\rm LP}$；逐图严格 $E_0\ge n-\mathrm{LP}^*$，c=3: 0.1324、c=4: 0.2125）**）。
`lp_load_field_struct.py`（**R1044-E：LP 最优负荷场的信息粗粒化剖面**——`E[s*|d_u,d_v]` / `+core_deg` / `+kernel` / `+nbr_max` 逐级细化，测每级 cost 损失 ⟹ 度对型证书不充分（损失 +0.0232n）；落盘 `finiten/lp_load_field_struct_c{30,40}.json`）。
`loadfield_ansatz.py`（**R1044-E 前半：显式 ansatz 族代价扫描**——6 族（`a/(hi-1)`、two-zone、`a/(lo-1)`、`sum_inv`、`a/(sumdeg-2)`、kernel_thresh）在 n=2e5 上的精确 cost；模式 `table c n seed`（LP 最优的 `E[s|min,max]` 表）与 `scan c n seeds`；落盘 `finiten/loadfield_ansatz*.json`）。
`lp_vs_e0_gap.py`（**R1045：同图 LP* vs n−E0 的加性间隙 + 正则图对照**——逐点 try/except + ILP 时限入盘（D-68）；正则侧核验 L-U‴（LP* = nd/(2(d−1)) 逐位）；落盘 `finiten/lp_vs_e0_gap.json`）。

`degree_constraint_bound.py`（R1112/R1114：**精确记账恒等式与度约束定量标定**——$A$ 伪森林、$S=V\setminus A$、$\tau(A)=$ 树分量数时 $e(S)+e(S,A)=(m-n)+|S|+\tau(A)$；模式 `profile c`（$C_2$ 的 $\mathrm{Pois}(\lambda)|_{\ge2}$ 剖面常数、顶部量词 $\Sigma_{\rm top}$、slack）与 `count c`（$|S|=\theta_{RS}n_2$ 与 $\Sigma\ge r_2+|S|$ 双约束下的最大熵候选数）；$c=3$ 结论：$N_{k_{\max}}\le e^{0.31551n_2}=e^{0.24374n}$（基线 $C(n_2,|S|)=e^{0.35764n}$）、$e(S)+\tau(A)\le0.08925n$；用法 `python research/finiten/degree_constraint_bound.py profile|count 3`）。
`pf_entropy_exact.py`（R1048：**精确全谱机器**——子集格 zeta（sum-zeta 得 e(B)、max-zeta 判伪森林/森林）以 `O(n·2^n)` 纯 NumPy 精确算 N_k 全谱，`n≤26` 约 30 s；验证门 `n≤6` 与并查集暴力逐位一致（**方向 bug 由门抓出** ⟹ D-74）；用法 `python research/finiten/pf_entropy_exact.py c=3 ns=18,20 seeds=30`；落盘 `finiten/pf_entropy_exact_n*_c*_*.json`，共 221 例）。
`pf_spectrum_contact.py`（R1050：**接触结构统计**——从落盘 JSON 汇总 N_pf 全谱、k_max、rate@κ_q、N_top/N_top-1 比值；用法 `python research/finiten/pf_spectrum_contact.py c=3`）。
`pf_topcontact_test.py`（R1050-B：**顶端接触零假设检验**——ratio(k)=N_k/C(n,k) 剖面 + k_max 与 m 的相关性；发现 k_max/n 与 m/n 相关系数 **−0.89** ⟹ 非 κ_q 接触）。
`pf_contact_vs_cutoff.py`（R1052：**接触 vs 截断四判据**——(a) k_max/n 稳定性、(b) log N_kmax 的 n-标度、(c) k_max/n vs κ_q、(d) N_kmax/N_kmax−1；判据 (d)=0.036 ⟹ 非接触形态；本脚本产出 §0.3 R1062 的核心数据）。
`pf_rate_function.py`（R1051：**F26 解析面第一步**——数据驱动 H_q^data(κ) 分箱 + Poisson 权 EGF ansatz 骨架）。
`pf_rate_er.py`（R1053：**ER 版 EGF 机器**——正则版 `pf_unicyclic_profile.py` 的 Poisson 度权改写（`plant_coeffs_weighted`）；**退化门 G1**：点质量度分布下逐位复现正则版，`max|t_reg−t_ER|=3e-12`（抓出 D-77 的鞍点错误）；用法 `python research/finiten/pf_rate_er.py degate`）。
`pf_topwindow.py`（R1054：**顶端窗口与 h(n) 标度**——h(n)=log(N_{kmax−1}/N_{kmax}) 的 n 依赖，`h~2log n`@c=3 ⟹ 多项式分离）。
`pf_tangent_test.py`（R1056：**规范形态不等式直接检验**——κ_q=1−θ_RS 恒等式、H_q(κ)≤β*(κ_q−κ) 的有限 n 版、H_q(κ_q n) 的 n-标度；发现 `κ_q^{ident}` 与机器输入逐位一致、切线在 κ>κ_q 处 slack 全负）。
`pf_slope_global.py`（R1057：**全局切线检验 + 线性零点斜率标定**——N_k/C(n,k) 的 n-标度、局部斜率 a≈2.2–2.5 与 β* 对照）。
`pf_first_moment_exact.py`（R1059：**精确一阶矩公式验证（F26 核心）**——直接枚举 k≤7 的 N_0^pf(k,e)（伪森林图数），验证 `E[N_k]=C(n,k)Σ_e N_0^pf(k,e)p^e(1−p)^{C(k,2)−e}`，残差 <3.1e-5；**精确恒等式** N_0^pf(k,1)=C(k,2)、N_0^pf(k,2)=C(C(k,2),2)）。
`pf_saddle.py`（R1061：**小 k 区 H_q 直接计算**——用精确 N_0^pf 表复现 (1/n)log N_k，验证公式到 1e-5）。
`pf_n0_rate.py`（R1060：**N_0^pf(k,e) 率函数提取**——k≤7 的 g(ξ) 表，e=1 的 0.44、e=2 的 0.77 等；F26 的遗留 = 大 k 的 g(ξ) EGF 机器）。
`pf_n0_egf.py` / `pf_n0_rate_large.py`（R1063/R1064：**$N_0^{\rm pf}(k,e)$ 的 EGF 机器**（F26 遗留项的兑现）——$u_m=\frac12\sum_{l=3}^m\binom ml(l-1)!\,l\,m^{m-l-1}$（$m\le8$ 与暴力一致）＋ $N_0^{\rm pf}(k,e)=k!\,[z^k](T^{\tau}/\tau!\,e^{U})$，$\tau=k-e$；**判定门** $k\le7$ 全 33 值相对误差 $\le$1e-15（曾抓出 $u_3$ 被守卫误删致 $N_0^{\rm pf}(7,5)=19047$ 而非 20139 的真 bug）；用法 `python research/finiten/pf_n0_egf.py --K 20` / `pf_n0_rate_large.py --K 400`）。
`pf_anneal_saddle.py` / `pf_anneal_saddle2.py`（R1065/R1068：**annealed 全局鞍点**——正确解为**内点** $\xi^*=1-\frac1{2\lambda}$（$\lambda=c\kappa$）、共轭泛函 $M(\lambda)=\log\lambda+\frac1{2\lambda}$，独立复算定理 B 且给出 $\tau^*=n/(2c)$ 新预言；`saddle.py` 的 "$e=O(1)$" 旧猜与其 docstring 已被修正，$1$ 版因 $\tau\le40$ 截断 FAIL（见 D-80）；用法 `python research/finiten/pf_anneal_saddle2.py`）。
`pf_rate_psi.py`（R1070：**$\psi$-恒等式**——$-\frac1k\log P(G(k,\lambda/k)$ 为伪森林$)\to\psi(\lambda)=\frac\lambda2-\log\lambda-\frac1{2\lambda}$（$\lambda\ge1$），sympy 精确展开 $\psi=(\lambda-1)^3/6-(\lambda-1)^4/4+\dots$ ⟹ 三次临界零点，坐实 $+\frac1{2c}$ 的临界归一化作用）。
`pf_quench_normalform.py`（R1066：**$(U)$ 的有限 $n$ 规范形**——从 221 个精确 zeta 谱统计：$E_0=n-k_{\max}$（221/221）、$k\mapsto\log N_k$ 凹性违例（0/3573）、secant 松弛斜率 $sec_n$）。
`pf_contact_slope.py`（R1069：**接触斜率 $a$ 的 $J$-窗诊断**——$a_{J=3}$/$a_{J=5}$/$a_{J=8}$ 三分对照，$n\le26$ 判"不可判定"（GAP-15））。
`pf_anneal_exact.py`（R1071：**不做 saddle 近似的 exact-$\tau$ 求和核验**——直接对 $e=k-\tau$ 全谱 logsumexp 得 $F_{\rm ann}$ 与 $A(\kappa)$ 对表、`argmax tau` 与 $n/(2c)$ 对表、并报截断残差（D-80）；用法 `python research/finiten/pf_anneal_exact.py 800 420 200,400,800`）。
`verify_hqconcave_exhaustive.py`（R1072：**弱凹性 $N_k^2\ge N_{k-1}N_{k+1}$ 的穷举证伪机**——全批量向量化（`G_batch@C` + 批量 max-zeta + `okpf@MEMBER`），可穷举 $n\le8$ 的全部 $2^{28}$ 图；$n\le7$ 零违例、$n=8$ 得 **3920 违例**（GAP-13′ 一般形态 **FALSE**）；用法 `python research/finiten/verify_hqconcave_exhaustive.py exh 8`）。
`verify_concavity_counterexample.py`（R1074：**凹性反例的三路独立核验**——并查集逐分量 / 逐子集 max-excess / 与批量机器互校，附 $sec_n$ 切线诊断；用法 `python research/finiten/verify_concavity_counterexample.py 8 48381950`）。
`verify_concavity_cut.py`（R1075：**失效机制的割结构分层检验**——$K_{2,q}$／叶环／三角并集／ER 各规模对照，含 `networkx.node_connectivity` 读数）。
`verify_concavity_family.py`（R1076：**反例族 $H_t$ 参数化**——2 hub $+$ $t$ 片叶三角（$n=2+3t$），$t\ge2$ 全失效且 margin 随 $t$ 逼近 1；对照族 $H'_t$ 仅 $t=2$ 失效）。
`../bounds/b12_one.py`（R1067b：**逐 $(d,K)$ 独立后台的 $b(d)$ 一阶矩阈值探针**——每次只算一个 $(d,K)$ 并写独立 JSON，避免并行写冲突（D-69c）；用法 `python research/bounds/b12_one.py 12 1200`）。
## 运行约定

- 脚本路径引导为三级 `dirname`（项目根 = `research/<子包>/<脚本>.py` 的上两级），
  从任意 cwd 可运行；跨子目录互导用完整包路径。
- 全部输出经 `decycling.paths.out(<环节>, <文件名>)` 落盘到
  `decycling_results/` 的对应子目录，不在脚本内重复拼路径。
- 数值计算须用系统 Python（numpy 2.4 + scipy 1.17；符号 = sympy，高精度 = mpmath，精确组合 = python-flint/gmpy2）：
  `C:\Users\15272\AppData\Local\Programs\Python\Python313\python.exe`
- 可运行性自检：`python tools/verify_r18.py`（语法 + 导入 + 产物三层）。
- `finiten/pf_ext_lemma.py`（R1087）：**扩展判据引理 F16-F 与 (U) 的逐步扩展比规范形**——穷举 $n\le6$ 校判据/恒等式（`exh N`）、逐步比 $R_n$ 与 $\kappa$-剖面读数（`ratio`）；用法 `python research/finiten/pf_ext_lemma.py all 6`。
- `finiten/r1170_checks.py` / `finiten/r1170b_instance_check.py`（R1170）：**$(L)$ 的集合级边缘恒等式与度型 cap 的数据反例**——前者做锁定常数/积分/sympy 2-核记账，后者在 $n{=}26$ 四 seed 上精确枚举 $k\in[21,26]$ 谱、对读基础上限（日志 `logs/r1170b.log`）。
- `finiten/r1171_swap_lemma.py`（R1171）：**单交换引理的全枚举门**——灼举 $n\le6$ 全图 × 全最大拟森林 × 全外部顶点（同分量-圈上邻居分支 30822 例零违例）；异分量分支需显式构造补测（脚本内注释给出 $n{=}11$ 构造）。
- `finiten/r1172_gap38_fringe.py`（R1172，GAP-38 判决）：**$C_2$ 归约枚举全部最大拟森林**（R1160-A 双射），量 $TV/n$?$\alpha$ 与 free/ha/hb 三分解，并对 $m$ 涨落做线性校正（D-28）；用法 `python research/finiten/r1172_gap38_fringe.py 22,24,26,28 8`。
- `finiten/r1177_composite_swap.py`（R1177）：**复合单交换定理的构造性判决实验**（GAP-40）——枚举全部最大拟森林，统计 \$\#\{u://deg_A(u)=2//}/$ 与贪心分离子集的规模，并逐例验证 \$2^{|U|}\$ 个复合交换合法且互异；用法 `python research/finiten/r1177_composite_swap.py 16,18,20,22 3`。
- `finiten/r1178_gap40_verdict.py`（R1178）：**GAP-40 判决**——枚举全部最大拟森林，统计 \$\mathrm{cnt}_2=\#\{u\in V\setminus A://deg_A(u)=2//}/$ 的均值/中位数/零比例随 \$n\$ 的趋势；用法 `python research/finiten/r1178_gap40_verdict.py 24,28,32,36 8`。
- `na_compensation.py`（R1191）：**补偿不等式的五类恒等式与删除-收缩递推**——精确枚举五类森林权和（$XY/Xo/Yo/D/\mathrm{BAD}$），逐位核验 $N\equiv Z_{\neg X}Z_{\neg Y}-Z_{\mathrm{BAD}}Z$ 与 $N(H)=N(H-e)+tM+t^2N(H/e)$，并对环／$\theta$／$3$-连通核族做符号判定；用法 `python research/na_compensation.py cycle|theta|3conn`。
- `na_compensation_uniform.py`（R1191）：**uniform 口径（R1190 钉死）下的核族判决**——全部 $171$ 个核族 pattern 的 $N(t)$ 系数非负（$=$ 一行级严格判决）；另含 `layers`（逐层不等式，已证伪）与 `counter` 模式；用法 `python research/na_compensation_uniform.py kernels`。
- `na_compensation_fast.py`（R1191）：**分层连通位掩码直方图判定器**——一次 $2^m$ 枚举 $+$ 全终端查表，整数卷积给 $[t^M]N$；atlas $n\le7$ 全部 $998$ 图 $\times$ $150$ 终端零负系数；用法 `python research/na_compensation_fast.py atlas 150`。
- `na_compensation_rnd.py`（R1191）：$n=8..14$ 随机图（$m\le13$，含平行边）的精确判决——零负系数。
- `na_compensation_dc.py`（R1191）：**交叉项 $M$ 的系数判定（no-go，GAP-44）**——$M$ 自带负系数（$C_4$ 交错 $t+t^2-2t^3$；$K_{33}$ $[0,0,2,16,42,28,-48,-72]$）$\Longrightarrow$ 逐边归纳原理上不闭合。
- `na_compensation_indep.py`（R1191）：独立逐边权重下的数值判决（$171/171$ 非负，未发现反例）。
- `na_compensation_domain.py` / `na_compensation_exact.py` / `na_compensation_scan.py`（R1191，历史）：早先的浮点／分类扫描器（结论已被精确判定器取代，见 D-95 的浮点伪反例教训）。
- `na_compensation_sos.py`（R1192）：**结构分解判决 $N=(Z_{D_1}-Z_{D_2})^2+R$**——逐核族 pattern 检查 $R$ 的数值非负与 uniform 系数非负（$171/171$ 通过）；用法 `python research/na_compensation_sos.py kernels`。
- `na_compensation_sosfast.py`（R1192）：**残差 $R$ 的精确整数判定器**（atlas 全图 $\times$ 任意终端）——同时报 $N$ 与 $R$ 的系数最小值（$25\,740$ 配置零违例）；用法 `python research/na_compensation_sosfast.py atlas 30`。
- `na_compensation_cone.py`（R1192）：**可达锥实测**——归一化五类权重上的候选约束违例统计（6 类简单约束违例 $6\,600$–$13\,200$）与关键比值扫描。
- `na_compensation_glue.py`（R1206）：**胶合归约的门**——$H_1\cup H_2$ 于唯一割点 $c$ 的三式精确核验：$4+0$ 给 $N(H)=Z(H_2)^2N(H_1)$、$2+2$ 给 $N(H)=q_1q_2Z_1Z_2\ge0$、$3+1$ 给 $N(H)=Z(H_2)z_{c\sim b}(H_2)N(H_1;u,v,a,c)$（终端集被割点扩充、归纳闭合）。
- `na_compensation_reduction.py`（R1206）：**块归约与类向量递推的门**——(A) 四终端同块的 $N(H)=Z(\text{rest})^2N(B)$；(B) $Z_C(H+e)=Z_C(H)+t\Gamma_C(H)$（$\Gamma_C=$ "$x\nsim y$ 且合并后落 $C$"的森林权，保留类信息）；(C) $2+2$ 分裂恒真。
- `na_compensation_allterm.py` / `_allterm2.py`（R1206）：**终端位置全枚举**——atlas $n\le7$ **全部** $4$-子集（此前各扫描均抽样终端）$40\,111$ 配置零违例；前者 `itertools` 朴素版（易 12 h 不收敛）、后者 **DFS $+$ 并查集回滚 $+$ 墙钟预算版**（工作量纪律 D-99：同范围 12 h $\to$ 90 s）；含新回归门 $[t^1]N\equiv0$（D-98）。
- `na_compensation_sparse2c.py`（R1206）：**归约所指域（稀疏 $2$-连通）的域测试**——环 $+\le2$ 弦（$n=8..14$）与 $\theta$ 图（三腿长至 $7$）随机终端 $2250$ 配置零违例（21 s）。
- `r1244_c1_branch_exact.py`（R1244）：**(C1) 分支精确判决器**——划分空间 DP（Bell(n) 态，整数/Fraction 精确）计算 $\Delta_\pi(w)=\Delta_0+wB+w^2\Delta_1$ 并判 [(C1) 判据]；三扫描（n=5 全 34 类 / n=6 连通抽样 150 / n=7 抽样 40）合计 $1\,317\,300$ 判决：违例 $0$、$B<0$ 常见；六门（含 G6 划分索引口径）；用法 `python -m research.r1244_c1_branch_exact`。
- `r1244_arbitrate.py`（R1244）：**(C1) 争议实例的 sympy 逐森林仲裁器**——独立于划分 DP 的第二实现（G1–G6 全对表）；用于抓出 R1233(a)/R1234(b)/R1235(b1)(b2) 的手算勘误。
- `r1244_ctp_instance.py`（R1244）：**(CTP) 最小实例层分解复算**——R1232(c) 实例四层量：$\sum x/\sum y/\sum z/\sum w$ 四门全部等于 $C_6$ 直接量，$CT=t^3(1+t)^2(2t^3+6t^2+4t+1)\ge0$（系数级）。
- `r1245_fluctuation_probe.py`（R1245）：**方法 B（家族 235 三段式）可判定探针**——既有精确谱（`pf_lean_n{26,28,30}_c30_*`，各 20 seed）上直测封顶中心涨落、$\max|\log N_k-\bar{\log N_k}|$ 与 GAP-48 预算使用率（12.5%–19%）；用法 `python -m research.r1245_fluctuation_probe`。
- `r1279_f2_audit.py`（R1279）：**$(f2)$ 记录的可执行性审计**——sympy 系数级核验两条插值恒等式（(I1) 正确分母 $=p(1-p)$；记录 $/p$ 版残差非零）；$\int_0^1M=\log\mathbb E Z-\mathbb E\log Z$ 恒等（$p{=}1/2$ 实例 12 位核验）；$K_3$ 两行 no-go（记录无先验形式无法表示 arboreal gas，差 $-\lambda^3$）；$M(p)$ 非退化实例变号读数。用法 `python research/r1279_f2_audit.py`。
- `r1280_gap48_f26_table.py`（R1280）：**GAP-48 $\times$ F26 判决性对表（解析一阶矩参照）**——F26/EGF 机器扩至 $k\le33$（门 G1：$k\le7$ 精确表 $1.6$e$-15$；门 G2：$N_0^{\rm pf}(k,2)=\binom{\binom k2}2$ 全 $k$，$2$e$-14$）；双参数点对表（c=3：`pf_lean_n{26,28,30}_c30_*`，$\max_k|\log N_k-\log\mathbb E_G[N_k]|\le10.34$、使用率 $\le25.3\%$；c=4：`pf_entropy_exact_n{22,24}_c40_*`，$\le7.88$、$\le39.0\%$，余量随 $c$ 压缩）。用法 `python research/r1280_gap48_f26_table.py`。
- `r1282_local_representability.py`（R1282）：**先验增强形式的局部可表示性**——$K_3$ 4 原子、$C_4$ 8 原子（奇乘积号）显式构造，全部 $8/16$ 个子集矩精确命中（sympy，符号 $\lambda$）⟹ R1279(b) 的 no-go 严格限于无先验形式。用法 `python research/r1282_local_representability.py`。
- `r1284_mp_p2_specialization.py`（R1284）：**MP 机制结构分解**——凸性余项普遍平方因子化（$x^p-pxy^{p-1}+(p-1)y^p=(x-y)^2\sum_{k=0}^{p-2}(k+1)x^{p-2-k}y^k$，$p\le10$ 符号钉死）$+$ $\log Z(\theta)$ 凸性数值门（C4/K4）。用法 `python research/r1284_mp_p2_specialization.py`。
- `r1292_digon_gate.py`（R1292）：**e-digon 消解恒等式 $X(N,e)\cdot w_h=X(R+h,h)\cdot w_e$ 的三层验证门**（sympy 符号 $7/7$；$n\le4$ 全标号多重图精确穷举 $35\,316/35\,316$、含 $w$-无关性与比例不变性各 $8\,829$；判别性结构含 $R$ 中 $x\!\sim\!y$ 连通的非桥情形）；用法 `python research/r1292_digon_gate.py`；落盘 `finiten/r1292_digon_gate.json`。
- `r1292b_digon_repair.py`（R1292）：**复合消解端到端 $+$ R1270(b)(ii) 断点修复演示**——400 随机多重图化简（非-$e$ digon 合并 $+$ 含-$e$ 消解）逐位保持 $X$；含-digon 原图 $C$ 全正（复现 R1270）与消解后简单图的好 $g$ 检验；收缩后终端重映射门（D-119 续记）；用法 `python research/r1292b_digon_repair.py`；落盘 `finiten/r1292b_digon_repair.json`。
- `r1292c_scan6.py`（R1292）：**"无好 $g$"全域扫描器**——$n$ 连通图 $\times$ 全 $(a,b,e)$ $\times$ 多权重组，找 $\min_gC>0$ 配置（判定归纳链修订的例外分类；$n{=}6$ 全 $112$ 图 $\times2$ 组权重 $9$ s）；用法 `python research/r1292c_scan6.py [n] [nsets]`；落盘 `finiten/r1292c_scan{n}*.json`。
- `r1292d_k42_cert.py`（R1292）：**$K_{4,2}$ 例外证书结构探索**——$\Delta_{K_{4,2}+02+13}(13,02)$ 的 $81$ 项展开（$65$ 正 / $16$ 负 / min $-2$）、对称切片正因子化 $4rst^4(2t+1)^2$、$\Delta=-w_{13}X$ 数值核验、随机扫描零负；用法 `python research/r1292d_k42_cert.py`；落盘 `finiten/r1292d_k42_cert.json`。
- `r1292e_cert_factor.py`（R1292）：**例外证书的因式分解固化**——$K_{4,2}$：$\Delta=w_{02}w_{13}F_1F_2$ 完全分解（各 $F$ $=$ R1212-B 型 $K_4$ 对边 AM–GM 因子，严格正，**第一个例外结构完整证书**）；$K_{4,3}$：$\Delta=w_{12}w_{13}H$（$H$ 不可约 $\sim1.7$e$5$ 字符）；用法 `python research/r1292e_cert_factor.py`；落盘 `finiten/r1292e_cert_factor.json`。
- `r1293_k4m_transfer.py`（R1293）：**$K_{4,m}+e_0$ 例外族的 hub 转移系统**——30 态（$\pi\times\varepsilon$）转移 + 四桶提取 $\tilde X$；门 G1（转移 $==$ 暴力，$m\le4$）、G2（$m{=}2$ 符号 $\tilde X=-F_1F_2$）、G3a（hub 序无关）、G3b（对称切片 $m\le7$ 系数全负）、G4（加终端边恒等式 $X(N+(a,b),e)=X(N,e)$）；用法 `python research/r1293_k4m_transfer.py`；落盘 `finiten/r1293_k4m_transfer.json`。
- `r1294_absorption.py` / `r1294b_pairscan.py` / `r1294c_rho.py`（R1294）：**单侧 hub 吸收双引理**（终端双星吸收 + $e$-端双星吸收，各乘 $(1+x+y)^2$，PROVED-三行）**与交叉 hub 符号律**（猜想，170 点零反例）——门 T1/T2（$60/60$ 精确）、T3 口径修正、split 组合一致性（$12/12+80/80$）、pair-scan 边界（仅 $\{$e-对$\}$/$\{$终端对$\}$ 结构性成立）、merge/split 比 $\rho>0$ 扫描（$\min\rho=0.052$）；用法 `python research/r1294_absorption.py`、`python research/r1294b_pairscan.py`、`python research/r1294c_rho.py`；落盘 `finiten/r1294_absorption.json`、`finiten/r1294b_pairscan.json`、`finiten/r1294c_rho.json`。
- `r1295_star_sign.py`（R1295）：**悬挂星符号律**（猜想，1110 检查零反例，蕴含 R1294-D）＋**星-横贯组合引理**（PROVED，门 10416 零失配：合法 $=$ $\pi_T$-横贯、$a\sim b$ 双端击中公式）＋**$X$ 的显示化四块分解**（对角块 $D$ 为唯一残余；$\rho$ 分子 36 项最简实例）；用法 `python research/r1295_star_sign.py`；落盘 `finiten/r1295_star_sign.json`。
- `r1296_hub_step.py` / `r1296b_m5.py`（R1296）：**六标量显示式 + 全 1 权重链 $\rho_m>0$ 严格证明**——$X(N{+}\mathrm{star})=\hat a(b{+}c)-\hat c(a{+}d)$（门 6/6）；$K_{4,2}$ 基准 $N_{36}$ 的 14 项非负压缩（$\ge18$）；链步 $m{=}2..6$ 全 PASS（14 项同支持集、零奇次、系数全非负；$c_m=18/22/78/6/34$）；用法 `python research/r1296_hub_step.py`；落盘 `finiten/r1296_hub_step.json`、`finiten/r1296b_m5.json`，$m{=}6$ `finiten/r1296c_m6.json`。
- `r1297_ray_coef.py`（R1297）：**射线 $t$-展开的系数级结构**——一次系数公式 $C_1=2X(N)\sum x_v$（PROVED，$58/58$）；纯对三项闭合（PROVED，R1294-A/B 推论）；四点全取 $T=\{u,v,a,b\}$ 系数级非正（猜想，$54$ 案例零违例；若证之则 $m\ge3$ 证书一般权重闭合）；含交叉对真子集的 $T$ 出现正系数（$13/84$，边界判决）；用法 `python research/r1297_ray_coef.py`；落盘 `finiten/r1297_ray_coef.json`。
- `r1298_c2_cross.py`（R1298）：**$C_2$ 显式结构**——$C_2=X(N)[(x_u{+}x_v)^2+(x_a{+}x_b)^2]+\mathrm{cross}$，$\mathrm{cross}$ 四系数全 $\le0$（$18/18$ 零违例）$\Longrightarrow$ $C_2\le0$ 归约为子目标 R1298-A（跨对系数非负）；含 R1297-C 复核（$18/18$）；用法 `python research/r1298_c2_cross.py`；落盘 `finiten/r1298_c2_cross.json`。
- `r1300_c2_formula.py`（R1300）：**$C_{ij}$ 完整显式公式**（多线性 Leibniz $+$ 双点横贯指示和；$4$ 实例 $\times$ $4$ 对门 $0/16$）；R1298-A 化为显式不等式 $U_0T^1{+}U_{10}S^0\le U_1T^0{+}U_{00}S^1{+}2X(N)$；用法 `python research/r1300_c2_formula.py`；落盘 `finiten/r1300_c2_formula.json`。
- `r1301_rho_scale.py`（R1301）：**$\rho$ 符号大规模测试**——g0（转移==暴力）PASS；g1 merge 比 $8000$ 点零 flips、min-ratio $4.26$e$-8$（精确正）；g2 partial-hub（$m{=}2..8$）$2880$ 点零 flips；用法 `python research/r1301_rho_scale.py`；落盘 `finiten/r1301_rho_scale.json`。
- `r1301b_ray_ladder.py`（R1301b）：**射线系数阶梯压力测试**——完备 $T$（$66$ 案例）正系数 $0$、deg 全 $4$；用法 `python research/r1301b_ray_ladder.py`；落盘 `finiten/r1301b_ray_ladder.json`。
- `r1301c_psector.py`（R1301c）：**P/Q-sector 因式分解判死**——$\tilde X=-F_P F_Q$ 于 $m\ge3$ 失败 $180/210$；用法 `python research/r1301c_psector.py`；落盘 `finiten/r1301c_psector.json`。
- `r1302_s1_bounds.py`（R1302）：**S1 的 Z-/M-matrix 探针（负结果）**——$F_-(5.4)>0$ 但 $Q$ 非 Z、$A_c$ 非逆正、B1/B2 界不闭合；用法 `python research/r1302_s1_bounds.py`；落盘 `finiten/r1302_s1_bounds.json`。
- `r1303a_ab_split.py` / `r1303b_tight.py` / `r1303c_layers.py` / `r1303d_classdecomp.py` / `r1303f_cross.py`（R1303）：**星律六标量机器深化**——恒等式 A（$X'=A_1E_0-A_0E_1$）与 B（六标量对角式重推）；30-类分解（万能 $P$ 表；$m\ge7$ 逐对恒零、$m{=}5/6$ 反号配对、$m{=}1..4$ 逐对可取正）；$c_{ij}$ 四类逐对分解（$c_{ij}=2\tau+P_1-P_2'+S_{00}$，最坏负载比 $0.214$）；概率形式（S1/S2/S5 断连单调性 $\sim1500$ 检查全过）；用法 `python research/r1303a_ab_split.py` 等；落盘 `finiten/r1303a_ab_split.json`、`r1303b_tight.json`、`r1303c_layers.json`、`r1303d_classdecomp.json`、`r1303f_cross.json`。
- `r1304_c3_scan.py`（R1304）：**R1297-A′ 的判决性否证**——对抗方向族（含 $t^{w}$ 幂型）扫描：$m{=}3$ 得 $398$ 正例（最小反例 $C_3=+129600$）、$m{=}1,2,4$ 零正例；值级 $X'$ 在 $>3150$ 极端方向点零正 ⟹ 系数级判假、值级保持；用法 `python research/r1304_c3_scan.py`；落盘 `finiten/r1304_c3_scan.json`。
- `r1305a_decay_scan.py`（R1305）：**层零结构 $+$ 大扫描**——$d_1^{(3)}\equiv0$ 等层零（全类）；$m{=}5..8$ 于 $980$ evals 全零、$m{=}4$ 零正例、$m{=}3$ 正例 $7$；值级零正；用法 `python research/r1305a_decay_scan.py`；落盘 `finiten/r1305a_decay_scan.json`。
- `r1305b_k5kill.py`（R1305）：**$C_5$ 残余的 8 个可激活对**——$S(x)=\sum W\!\cdot\!P\equiv0$ 恒等（6 图）；$m{=}6$ 非零对全不可激活（独立复核）；用法 `python research/r1305b_k5kill.py`；落盘 `finiten/r1305b_k5kill.json`。
- `r1305c_wident.py`（R1305）：**三条 W-恒等式（I/II/III）的 47 图验证**（零失败）；用法 `python research/r1305c_wident.py`；落盘 `finiten/r1305c_wident.json`。
- `r1305d_bij_gate.py`（R1305）：**$\pm e$ 双射引理门**（$675/675$ 全类检查）$+$ $C_{5..8}$ 于 $1440$ evals 全零；用法 `python research/r1305d_bij_gate.py`；落盘 `finiten/r1305d_bij_gate.json`。
- `r1306a_pairG.py`（R1306）：**星律值级的 $(F_1,F_2)$-逐对分解**——分解定理 R1306-A 门过；$G$ 的 150 类对逐对同号**否证**（pos $7346$/neg $12422$/zero $5432$，$25\,200$ 检查）；用法 `python research/r1306a_pairG.py`；落盘 `finiten/r1306a_pairG.json`。
- `r1307_star_kahn_equiv.py`（R1307）：**星律的等价定位门**——G1 基核（$\le4$ 顶点全部指定 $\times$ 4 权向量 $=9512$ 检查零违例、$\min X=-5808$）、G2 见证（$X$: $0\to-16$）、G3 弱形一致性（$n\le6$ 全 $T$，$2520$ 零反例）、G4 重装（$0/30$）；用法 `python research/r1307_star_kahn_equiv.py`；落盘 `finiten/r1307_star_equiv.json`。
- `r1307b_sym_base.py`（R1307）：**基核引理的符号级验证**——$60$ 个 $\le4$ 顶点等价类，$58$ 类系数级（$-X$ 全非负）$+$ $2$ 类 K$_4$ 族 AM–GM 严格证书；用法 `python research/r1307b_sym_base.py`；落盘 `finiten/r1307b_sym_base.json`。
- `r1308_gap48_budget_audit.py`（R1308）：**GAP-48 预算勘误与重评**——振荡形与校正使用率、$u_3\equiv0$ 锚、斜率直接松弛（$c=3/4$、$n\le31$）；用法 `python research/r1308_gap48_budget_audit.py`；落盘 `finiten/r1308_gap48_budget_audit.json`。
- `r1309_spectrum_extension.py`（R1309）：**（L）侧谱延拓分析**——读全部落盘精确谱（含新 $n=31/32$），报 $\log N_{k_{\max}}$ 斜率回归、$\Sigma\Lambda^{\rm qu}/n$ 剖面与尾部统计（等种子数 D-75）；用法 `python research/r1309_spectrum_extension.py [maxseeds]`；落盘 `finiten/r1309_spectrum_extension.json`。
- `r1310_disc_refine.py`（R1310）：**(DISC) 最坏比的载体定位与精化**——浮点扫描的 $-0.9375$ 系域假象；精化至 $-1.000000$，载体 $=K_5\setminus\{(3,4)\}$、$(e,f,g)=(01,23,03)$；用法 `python research/r1310_disc_refine.py`；落盘 `finiten/r1310_disc_refine.json`。
- `r1310b_disc_precision.py`（R1310）：**(DISC) 极限的高精度核验（D-121）**——mpmath dps$=60$、沿退化方向 $\tau\le120$：相对松弛单调趋 $0$（$2.5$e$-52$）且恒正；落盘 `finiten/r1310b_disc_precision.json`。
- `r1311_leadlayer.py`（R1311）：**大权渐近的领头层分类（$n_v\le5$ 全类）**——$1689$ 构型 $\to$ A（$278$）/B 饱和（$1345$，$L(\Psi)^2=4L(\Delta_0)L(\Delta_1)$）/C 内部（$66$，显式代数极限 $\sqrt3/2$、$3\sqrt{39}/26$）；用法 `python research/r1311_leadlayer.py`；落盘 `finiten/r1311_leadlayer.json`。
- `r1312_asym_cross.py`（R1312）：**大权端 (DISC) 穿越搜索（Kahn 反例猎杀，$n_v\le5$ 全类）**——松弛 $S=4\Delta_0\Delta_1-\Psi^2$：$1513$ 个 $L(\Psi)\ge0$ 无约束、$176$ 个 $L(\Psi)<0$ 全部 $L(S)>0$ 且 gap$\equiv1$（相对松弛 $\sim C/x$）、**零穿越候选**；用法 `python research/r1312_asym_cross.py`；落盘 `finiten/r1312_asym_cross.json`。
- `r1309b_seed16.py`（R1309）：**$16$-seed 稳健性复核**——半分检验（sd $0$–$7$ vs $8$–$15$ 两独立 $8$-seed 估计）、$16$-seed 合并均值/sem、端点漂移 $\mathrm{rate}(32)-\mathrm{rate}(31)$、等 $8$-seed 主斜率 vs 端点换成 $16$-seed 的敏感性斜率；用法 `python research/r1309b_seed16.py`；落盘 `finiten/r1309b_seed16_robust.json`。
- `r1309c_rate_models.py`（R1313）：**有限-$n$ 增长形态的判别检验**——并拟合 M1（$\log N=b+sn$）／M2（$b+a\log n$）／M3（联合），报 $\Delta\mathrm{AIC}$、渐近速率 $s$ 的 $2\sigma$ 上界，以及"两模型差 $\ge3\,$sem"的首个可分辨 $n$（判别预算：$c{=}4$ 为 $66$／$51$／$43$ 于 $S{=}16$／$64$／$256$）；用法 `python research/r1309c_rate_models.py`；落盘 `finiten/r1309c_rate_models.json`。
- `r1320_star_cone.py`（R1320）：**4-辐星转移的复验门与锥测试**——转移==暴力（G1）、$T=\{a,b\}/\{u,v\}$ 因子化（G2/G3，含 $E_1/E_2$ 归零）、一般态/家族对抗搜索（G4/G5）；落盘 `finiten/r1320_star_cone.json`。
- `r1321_star_cone_exact.py`（R1321）：**精确（Fraction）对抗搜索**——家族 $m\le3$ 0 违例；一般态 $60/120$ 真实违例；phantom 审计（假违例 $2\times10^8$ 精确归零）；用法 `python research/r1321_star_cone_exact.py`；落盘 `finiten/r1321_star_cone_exact.json`。
- `r1322_refined_identity_audit.py`（R1322-A）：**精化桶恒等式审计**（逐森林 tally vs 状态双路径）——$G^0=B^1/w_{e_0}$、$A^1=w_{e_0}a3^0$；落盘 `finiten/r1322_refined_identity_audit.json`。
- `r1322b_star_probes.py`（R1322b）：**星插入结构探测**——可实现态 $\deg=4$、交叉对星 0 违例、最小违例态枚举；落盘 `finiten/r1322b_star_probes.json`。
- `r1322c_quarticity.py`（R1322c）：**四次性探针（目标划分桶版）**——可实现 $\deg\le4$（$22/22$）、一般态 $\deg=5$（6 个 5 次单项）；落盘 `finiten/r1322c_quarticity.json`。
- `r1322d_deg5_forms_v2.py`（R1322d）：**六条 5 次系数的显式 $30\times30$ 二次型（修正桶方向版）**——含"形式==符号系数"对撞门；落盘 `finiten/r1322d_deg5_forms_v2.json`。（首版 `r1322d_deg5_forms.py` 桶方向 bug，见 D-141，已由 v2 取代。）
- `r1323_validation.py`（R1323）：**汇总门 C1–C6**——转移/因子化/merge 恒等式/四次性/家族精确对抗/一般态对比；用法 `python research/r1323_validation.py`；落盘 `finiten/r1323_validation.json`。
- `r1325_mine.py`（R1325）：**可实现-15 锥的二次型挖掘**——可实现 vs 违例功能量分离（无 A-zero 恒等式；$426$ 条符号确定候选）；用法 `python research/r1325_mine.py`；落盘 `finiten/r1325_mine.json`。
- `r1325b_cover.py`（R1325）：**最小覆盖与覆盖后违例判决**——$4$ 条覆盖全部已采违例，但覆盖约束下仍有 $6/40$ 违例；落盘 `finiten/r1325b_cover.json`。
- `r1326_starmerge.py`（R1326）：**星-合并不等式的数值判决（假）**——次数失配导致大 $x$ 端爆表；落盘 `finiten/r1326_starmerge.json`。
- `r1327_ramp.py`（R1327）：**$t$-斜坡单调性的对抗搜索**——可实现/家族 $0$ 上升，一般态失败；正浮点全为相消伪象（精确复核 $0$）；落盘 `finiten/r1327_ramp.json`。
- `r1328_ramp_witness.py`（R1328）：**$a_3>0$ 关键见证的精确单调性判决**——$t\in[0,4]$ 精确网格仍严格单调；落盘 `finiten/r1328_ramp_witness.json`。
- `r1329_cubic.py`（R1329）：**$t$-斜坡导数结构**——分解 $f'=\sum c_{ST}b_{ST}$（$c_{ST}\ge0$）；全符号表判假（$94/256$）、$f'$ 无正根（$48/48$）；落盘 `finiten/r1329_ramp_deriv.json`。
- `r1330_quarticity_proof.py`（R1330）：**merge-锥四次性的符号级证明包**——全部 $425$ 个 $5$–$8$ 次单项代入 $v=E(u,w)$ 恒零；$\mathcal N_{02}$ 与星映射交换性基枚举；用法 `python research/r1330_quarticity_proof.py`；落盘 `finiten/r1330_quarticity_proof.json`。
- `r1331_ccub.py`（R1331）：**(C-cub) 系数支配条件的对抗判决**——六对响应界 $T_{ij}\le0$（worst $0$）与 $a_4\le0$ 全过、朴素三次支配 $3/25$ 判假（$a_2$ 救助、$f'$ 仍负）；用法 `python research/r1331_ccub.py`；落盘 `finiten/r1331_ccub.json`。
- `r1332_active_set.py`（R1332）：**S4 活跃约束挖掘**——最近违例比 $\approx-1.02$、等号仅在 $x{=}0$ 退化边界；落盘 `finiten/r1332_active_set.json`。
- `r1333_crosspair.py`（R1333）：**交叉对归约证明包**——$\mathrm M_T^{\mathsf T}R_s\mathrm M_T=\mathbf 0$ 整数精确（区分对/三元/四元）、交叉对谱与全锥/可实现判决、部分-hub $88$ 组门；用法 `python research/r1333_crosspair.py`；落盘 `finiten/r1333_crosspair.json`。
- `r1334_level3.py`（R1334）：**Level-3 归约证据包**——$P_5=S(J-P)-(T_1+P)(T_2+P)$ 恒等；$D$ 全 $63$ 个四顶点图系数级非负；值级对抗（C5/K5/K23/Petersen/梯/随机）全过；用法 `python research/r1334_level3.py`；落盘 `finiten/r1334_level3.json`。
- `r1335_level3_cov.py`（R1335）：**Level-3 协方差形式的等价链与普适界差距**——$9$ 模式：`gates`（$D$ 三形态恒等 $+$ 差距恒等式，sympy）、`matrix`（$R_s|_{5}=2K_{\rm sym}$、$\varphi$-谱 $\{\!-(1+\sqrt5),-1,0,1,\sqrt5-1\!\}$、交叉对 $\{-1\pm\sqrt{10},\pm2\}$、纤维恒等）、`sweep`（$237$ 例 Fraction 全过 $+$ 普适界充分性统计）、`triangle`（$U/$所需 $\to2$ 精确表）、`coeff5`（$1024$ 五顶点图系数级全非负）、`coeff6`（$163$ 图抽样）、`adv`（$178$ 网络对抗，$n\le10$）、`sep`（割点等号族 $75/75$）、`rec`（边递推 $w^0/w^1/w^2$ 三段符号 $312/312$）、`gate2`（sympy 独立复核）；用法 `python research/r1335_level3_cov.py <mode>`；落盘 `finiten/r1335_*.json`。
- `r1336_adjacent_kahn.py`（R1336）：**Level-3 $=$ 相邻对 Kahn**——`identity`（$D\equiv rs^{-1}\Delta_{ga,gb}$，$105/105$）、`dichotomy`（相邻/不相交轨道系数二分；$Q_3$ 三轨道、$K_6/K_7$ 代表对）、`adjhunt`（$n\le8$ 相邻轨道 $120$ 图零负）、`injgate`（终端边转移部分注入：$463$ 图 / $294\,911$ 对零失败、覆盖 $76.3\%$）；用法 `python research/r1336_adjacent_kahn.py <mode>`；落盘 `finiten/r1336_*.json`。

### R1341/R1342 系列（Level-3 共顶点机器；2026-10-11）
- `r1341_level3_deg2.py`（R1341）：**度-2 共顶点闭式**——`sym`（六例符号门）/`exh`/`exh_w`（穷举）/`k4`（对照，$D_{K_4}=44$）。
- `r1341b_level3_lowerbound.py`（R1341）：**下界 $D_g\ge Z^cZ$ 判定器**——`poly`/`val`；`D_poly`/`build` 为本系列公共引擎（正确实现）。
- `r1341c_level3_struct.py`（R1341）：结构探针 `p1`（幽灵权无关）/`p2`（系数非负）/`p3`（下界采样）。
- `r1341d_monotone.py`（R1341-D）：**逐边单调性探针**——$D$ 对每个 $w(gy)$ 二次的 $c_1,c_2\ge0$；`mon`/`adv`；$n\le8$ 验证 $745{+}693$ 探针零违例（若成立则逐边加边给 Level-3，见脚本 docstring）。
- `r1341e_zeta_ineq.py`（R1341-E）：$\Omega=I\cdot II+A_1B_1-I\cdot V\ge0$ 系数级穷举（$559\,125$ 零负）。
- `r1341f_a1b1.py` / `r1341g_omega_closed.py`：两条否证记录（$A_1B_1\ge IV$ 假；$\Omega=Z^c(H{-}x)Z(H{-}x)$ 假，$7\,865$ 失配）。
- `r1341j_duality.py`（R1342-a）：**对偶恒等式 $\Omega(H;a,b,x)=D_x(H)$** 机器门（$22\,185$ 零失配）；`r1341h_omega_split.py` 为分情形探针（情形 A 闭式 $B_0Z(K)^2Z(H_0)$，$2\,703/2\,703$）。
- `r1341o_transport_k3.py`（R1342-b）：**K-3 收缩双射符号验证**——$C_{2e_y}=D_y(H^{[y]})$，$8/8$（含 K4；平行边须权重相加，D-149）。
- `r1341s_k3_batch.py`（R1342-b）：**K-3/C00 批量验证**——$n\le5$ 全枚举 $1\,884/1\,884$ 全对（投影槽对齐见脚本 `proj`）。
- `r1341t_linear_transport.py`（R1342-d）：**线性系数 $C_{10}$ 四搬运法则筛选**——T1–T4 均非普适（$870/824/810/810$）。
- `r1341l_second_coeff.py`（R1342-d，**修复版**）：**六系数系数级符号测试**——$|M|{=}2$、$n\le5$ 全枚举 $1\,866$ 零负（首版共享 dict bug 见 D-148）；`exh 6` 可后台跑。
- `r1342a_bij_verify.py`（R1342-b）：**K-3 收缩双射的直接验证**——B1–B4（良定义/单射/满射/类保持）$n\le5$ 全枚举 $1\,758/1\,758$ 全过。
- `r1342b_c1_monotone.py`（R1342-d）：**c1-单调枢纽**——$c_1(\mathrm N;y)\ge c_1(\mathrm N\ \text{删其它}\ g\text{-边};y)$ 数值 $1\,878/1\,878$（$|M|$-归纳到 $|M|=1$ base 的枢纽）。
- `r1343a_pairwise.py`（R1343-b）：**c1 双图形式与逐对/分层非负测试**——对撞门（C4 例 $30\,240$）；逐对非负判假（$65/225$ 负对）；固定 $F_H$/$F_H'$ 分层非负判假。
- `r1343d_swap.py`（R1343-b）：**交换映射落靶统计**——$\Phi:(F_J,F_S)\mapsto(F_J{-}gy_1,\,F_S{+}gy_1)$，$60\,954$ 对中越界组合 $8\,407$（$(J,\cdot)$）等 ⟹ 落靶不足（判否）。
- `r1343e_three_extra.py`（R1343-a）：**$|M|{=}3$ 一般性验证**——$n{=}6$、$14\,710$ 配置逐变量二次 $+$ 全键无负系数（零违例）。
- `r1343f_xcheck_c11.py`（R1343-c）：**$C_{11}$ 双中心翻译式的对撞门**——系数基（搬运边权取 $1$）：C4 $420=420$、iso $120=120$（首版值基/系数基混用假失配，修正后全过）。
- `r1343g_cleanH.py`（R1343-c）：**$C_{11}$ 的纯 $H$ 化简**——边插入双射消去 $H^+$：$C_{11}=A_1^{(y_1)}A_2^{(y_2)}+A_1^{(y_2)}A_2^{(y_1)}+Z_H[\tilde S+2\tilde P+\tilde T_a+\tilde T_b]-Z_H(S^{(y_1)}+S^{(y_2)})-\tilde ZZ^d_H$；对撞 C4/iso/A/D/K4e $5/5$。
- `r1344a_c11_pairwise.py`（R1344-a）：**$C_{11}$ 逐对分解**——对撞 C4 $420=420$；逐对非负判假（$32/225$ 等）。
- `r1344b_across.py`（R1344-d）：**候选引理 $\mathsf A\ge0$ 批量**——$n\le5$（$1\,866$）$+$ $n{=}6$（$138\,666$）零违例；候选 1（$\frac12(A_1^{y_1}{+}A_1^{y_2})(A_2^{y_1}{+}A_2^{y_2})\ge Z_H(S_1{+}S_2)$）$1\,872$ 零违例。
- `r1341k_general_decomp.py` / `r1341m_c11_probe.py` / `r1341q_full_factor.py`（R1342）：sympy 侧工具（$D_g$ 的 $d$-次数结构、系数提取、完整因式分解；sympy 引擎为三路仲裁的独立实现之一）。

### R1345–R1348 系列（系数级与因子化；2026-10-11）
- `r1345a_spectrum.py`（R1345-a）：**紧构型谱**——$\mathsf A/Z^2$ 概率形式（$a,b,c,d,s_1,s_2$）、$\delta$-积分布、硬情形（$\delta:=(a-b)(d-c)<0$）最小 $\mathsf A$ 构型列表；$n\le5$ 全枚举 $1\,878$（$\delta<0$ 占 $51.5\%$；$\min\mathsf A/Z^2=0$ 等号族非空）。
- `r1347a_shells.py`（R1347-c）：**$D_g$ 均匀化逐壳系数 vs 电学表**——顶壳 $c_{2n-4}=\tau^2\mathrm{TI}(e_1,e_2)^2$ 验证（C4 $36$）；第二壳 $c_{2n-5}$ 电学池闭式搜索。
- `r1347b_fit.py`（R1347-c）：**第二壳 $c_5$ 对电学池的拟合判决**——系数组不整 ⟹ 无线性闭式（须 2-森林/transfer-current 级推导）。
- `r1347c_factor.py`（R1347-b；**修正版 2026-10-11**）：**因子化定理 R1347-B 验证**——星边权 $=1$ 系数基校准、两侧一致求值；$n\le6$ 全枚举 **$26\,292$ 零失败**（落盘 `finiten/r1347c_factor.json`）；`exh 5` 快档 $300$ 零失败。
- `r1348a_adjacent_coeff.py`（R1348-b）：**$D_g$ 全多项式系数级非负外延**——逐单项式检验全部系数；结构族（`struct K5,K33,W4,W5,Q3`：K5 $120$/K33 $420$/W4 $120$/W5 $420$）$+$ 随机（`rand 7 8 30`）共 $1\,140$ 配置零负。
- `r1348b_c11_coeff.py`（R1348-c）：**$C_{11}$ 系数解剖**——$\mathsf A$ 系数全非负（$1\,872/1\,872$）、$\mathsf B$ 负系数 $822/1\,872$、$C_{11}=\mathsf A+\mathsf B$ 零负系数（与引擎对撞 $1\,872/1\,872$ 全过）。
- `r1348c_layer_anatomy.py`（R1348-d）：**两层吸收塔分层**——$P_2=D_1+D_2$ 系数全非负（$1\,872/1\,872$）、$P_1=\Delta_1\Delta_2$ 混号（$1\,302/1\,872$）、$\mathsf A=P_1+P_2$ 逐位置全非负（$1\,872/1\,872$）；$n{=}6$ 复跑 $142\,542$ 配置 $A$/$P_2$ 全非负（落盘 `finiten/r1348c_layer_n6.json`）。

### R1349 系列（键阶梯与交叉 D 量；2026-10-12）
- `r1349a_keyforms.py`（R1349-a）：**K10/K01 恒等式探测**——$C_{10}=2Z_HP^{(y_1)}$、$C_{01}=2Z_HP^{(y_2)}$ 多项式恒等（$400/400$）；附带 $\mathrm{cand1}=\frac12R_1R_2-Z(S_1+S_2)$ 系数级检验（$400/400$ 零负）。
- `r1349b_keyladder.py`（R1349-b）：**$d_2$-阶梯恒等式**——$[d_1^2d_2^j]D_g=[w^j]D_{y_1}(H+\{y_1y_2;w\})$（$j=0,1,2$，双侧）$6$ 断言 $\times$ $3\,972$ 配置（$n\le6$）零失配；把 (2,1)/(1,2)/(2,2) 键归约到 $D$-插入边系数。
- `r1349c_crossD.py`（R1349-c）：**交叉 D 量系数检验**——$E_{12},E_{21}$（$A=E_{12}+E_{21}$）各自系数级**判否**（$149/300$、$146/300$ 含负，最小 $-1$）；$A$ 与 $\mathrm{cand1}$ 全过（各 $300/300$）。
- `r1349d_transitivity.py`（R1349-d/l）：**传递性工具族 + 载体互补**——T1–T5 sanity 零错；$[e]\mathsf B<0\Rightarrow[e]\mathsf A>0$（$512/512$）；$\mathsf B$ 负载体统计。
- `r1349e_scalarbudget.py`（R1349-e）：**标量预算否证**——$S_1$ 失败 $238/400$、$S_2$ 失败 $90/400$（$\Longrightarrow$ $T_d/T_f$ 系数级必否）。
- `r1349f_budget2.py`（R1349-i）：**五项分工**——$s_1=\mathrm{PosB}-\mathrm{NegA}$、$s_2=\mathrm{PosA}-\mathrm{NegB}$ 各自常负（$201/300$、$300/300$），$s_1+s_2\equiv C_{11}\ge0$；导出 `build_parts` 供 r1349g 复用。
- `r1349g_quadrant.py`（R1349-j）：**象限与单边救援**——$19\,329$ 点：$\mathrm{both\_neg}=\mathbf 0$、$R_1=3\,160$、$R_2=5\,331$、$\mathrm{ok}=1\,995$、$\mathrm{tight}=8\,843$（$45.7\%$ 等号）⟹ 猜想 R1349-H。

### R1350–R1354 系列（归约、闭式与双递归；2026-10-12）
- `r1350a_tight.py`（R1350-b）：**紧例统计**——supp$(e)$ 森林性 × $C_{11}(e)$ 符号：acyc-零 $5\,454$/acyc-正 $1\,178$；cyc-零 $819$/cyc-正 $87$（零为常态 $\approx82\%$）。
- `r1350b_sympair.py`（R1350-c）：**对称化逐对核**——$\Omega(F,G)=\omega(F,G)+\omega(G,F)$ 判否（$30/1\,098$ 负对、min $-1$；第九族否证）；首版 $\tilde M$ 权重漏 $2\tilde P$（D-155）。
- `r1351a_c11_closed.py`（R1351）：**标准构型闭式打印**——P4 完全因子化、C4 因子化、star/P4b 等号、K4/K23 全正；$w_{ab}\mid C_{11}$ 判否（K4 显式项）。
- `r1351b_forest_closed.py`（R1351）：**森林族闭式**——P5/星/树全因子（全正因子积）；$K_{2,2}$-only $=2\prod_e w_e$。
- `r1352a_2cut_multiplicative.py`（R1352-a）：**2-点割乘性**——$C_{11}(N)=(Z_M^{\rm d})^2C_{11}(N')$（$30/30$）。
- `r1352b_cutvertex.py`（R1352-b）：**1-点割乘性**——$C_{11}(N)=Z(N_2)^2C_{11}(N_1)$（$30/30$）；兼打 C5/W4 闭式。
- `r1353a_ear_multiplicative.py`（R1354-e）：**耳乘性判否**（$m=1,2,3$ 全败）。
- `r1353b_edge_three.py`（R1354-a）：**加边三段式首验**——C0/C2 段恒等 + B 全正（单例）。
- `r1354a_b_lemma.py`（R1354-a/b）：**B-引理广验**——三段式两段恒等 $800/800$、$B\ge_{\rm coeff}0$ $800/800$（$n\le6$ 全位置）。
- `r1354b_b_formula.py`（R1354-c）：**B 公式初版**（含未修正的口径坑，D-157 记录）。
- `r1354c_b_verify.py`（R1354-c）：**B 公式定稿验证器**——S1–S4 四步对撞全绿（S2 $343/343$、S4 $121/121$）；导出 `classes_star/strip/mul/add/mul3`。
- `r1354d_b_case1.py`（R1354-g）：**情形 ① 定稿验证**——四条类恒等式（$a_1=A_1[u\nsim v]$ 等）$198/294/78$ 全过；$B=2(T_1-T_2)$ $384/384$；残余比较 $\mathrm{(Res)}$ 逐项成立。
- `r1354e_channels.py`（R1354-h）：**残余比较的四星边通道分解**——$(01,10)$、$(00,11)$ 通道逐项全过；$(10,01)$、$(11,00)$ 判否（跨通道相消）；导出 `class_shards/mulP`。
- `r1355_dg_edge_recursion.py`（R1355）：**$D_g$ 层边三段式与九键一次系数扫描**——模式 `exh n mmax nrot`（对 $H$ 全枚举、逐类型代表 $e$）与 `rand trials nmax seed`；门 = $C_0==D_g(N)$、$C_2==D_g(N/e)$（$13\,338$ 例零失败）、输出九键（星边指数 $(i,j)$）一次系数的最小系数与负例计数（全零负）；含墙钟预算与逐 $50$ trial 进度。
- `r1356_b10_fourkernels.py`（R1356）：**$B_{10}$ 四核分解与分组形式对撞**——四核（$K_1..K_4$，连通指示形式）数值对撞 $30/30$ $+$ final-form 对撞（$Z_{00}(A_+-N_1')+\Pi Z_{00}(B_+-N_2')+P_{00}\Pi Z_{10}+M_{00}Z_{10}$）$15/15$ $+$ $B_{00}$ 复用校验 $15/15$；精确整数。
- `r1357_yslice.py`（R1357）：**K-3 与 $e$-系数交换性 + $w$-切片非负**——C1：$[w_e^1d_1^2d_2^0]D_g(N+e)=[w_e^1]D_{y_1}(H+e)$（对撞 $60/60$，修正 r1349a 的坏 ok20 门：跨图多项式坐标空间不同禁直接比较）；C2：$[w_e^1]D_{y_1}(H+\{y_1y_2;w\}+e)$ 的 $w$-切片逐片非负（$0$ 负切片，min $=1/2/1$）。
- `r1358_double_coeff.py`（R1358）：**双重一次系数非负**（$32/32$ 非空例）——路线 Y 非闭合点定位的机器。
- `r1369_res_match.py`（R1369；**已被 R1370/R1371 取代**）：(Res) 逐对核 $K=A_1^{uv}Q-RS$ 的匹配探测——依赖已判假的类恒等式，G1 复跑 $3/8$、$4/8$；保留为历史留档。
- `r1370_case1_identity.py`（R1370）：**类恒等式反例猎手 $+$ 交叉修正**——$a_1/a_2/s_1$ 对 $A^{uv}/S^{uv}$ 的失配统计（$22/28/37$ 于 $60$ 例）与修正公式 $\mathrm{Cr}$ 的零失配门（`crossing_counts`）。
- `r1371_case1_kernel.py`（R1371）：**$B_{11}$ 统一核定稿机器**——`trials seed n mode(plain|all)`；门 $=$ 系数级精确（全桶和 $=$ 引擎）、值域 $[-1,0,1,2]$、桶和 $\ge0$、双面转移 Kuhn 完美匹配、$6\times5$ 值表单值；JSON 落盘 `finiten/r1371_kernel_*`；导出 `build_case1/etype/ftype_of/gtype_of/kuhn2`。
- `r1371b_bucket_analyze.py`（R1371 辅助）：**失配桶解剖器**——打印 deficit 桶条目与未匹配负项。
- `r1371c_pairformula.py`（R1371 辅助）：**逐对公式与六计数恒等式调试器**——验证 $V=-(\Delta p)(\Delta q)+\mathrm{ab}_f+\mathrm{ab}_G$（零失配）与 $\Sigma V=A+A'+S_3-(S_1+S_2)$。
- `r1372_renorm.py`（R1372）：**重整化探针**——$B$ vs $C_{11}(N)/C_{11}(N/e)$ 的权 $1$ 求和对照（负结果）。
- `r1373_exhaustive.py`（R1373）：**$n=6$ 穷举门**（参数 $=$ 最大 $|H|$；$|H|\le5$ 共 $7\,010$ 配置全过、$891\,742$ 需求全匹配、六计数探针、含逐 $128$ 进度）。
- `r1373c_patterndump.py`（R1373 辅助）：**小模式桶类别列表导出**（$S_1/S_2/S_3/A/A'$ 逐对掩码，供显式双射分析）。
- `r1373d_splitprobe.py`（R1373 辅助）：**六计数精细拆分探针**——$S_{1x}\to A$、$S_{2x}\to A'$ 两条 swap 注入零违例（$748\,485$ 桶）；$S_{1y}+S_{2y}\le S_3$ 单条为假（残余需 $A/A'$ 剩余共同覆盖）。
- `r1374_support.py`（R1374）：**单森林全型 $(\Gamma,F)$ 支撑分析**——$16$ 组合（$F$ 为 $\Gamma$ 的至多一次合并粗化）、$16\times16$ 对胞全出现（零约束违例）。
- `r1375_splitpos.py`（R1375）：**split-格逐 split 非负测试**——$Z(A)=V(A)+V(A^c)$ 值域 $\{-2,\dots,4\}$、$412\,582$ 违例；桶和分布（全非负偶、零占 $88.5\%$）。
- `r1375b_togglerescue.py`（R1375 辅助）：**单/双 toggle 救援统计**——$399\,172$/$410\,766$ 可救援，残余 $1\,816$（全 $Z=-2$）。
- `r1376_monotone.py`（R1376）：**剖面重整化单调性测试**——$U\to B$/$U\to 0$ 两向均否（$12.8$万/$7.8$万违例）⟹ 无链式归纳。
- `r1407c_supports.py` / `r1407d_buckets.py` / `r1407f_pairinvolution.py` / `r1407g_tight.py` / `r1407h_gpath.py` / `r1407i_match.py` / `r1407j_tightcensus.py`（R1407）：**(II) 全 split 引理与桶比较弧**——支撑全枚举（maxH$=3/4$）、桶 vs 全 split 比较、补集对合否证、紧支撑 census、g-路径搬运匹配（99.67%）、路径对齐修正。
- `r1408c_contract.py` / `r1408d_machine7.py` / `r1409b_kernelfamily.py`（R1408–R1409）：**(II) 归约定理组**——叶 $\times2$、度2 收缩递推 $\delta=2S_0(R)$（纸面）、度≥3 删点（原 (N5)，数值）、核族枚举（$22\,350$ 实例）；n=7 机器。
- `r1410_verify_reduction.py`（R1410）：**独立归约验证器**——from-scratch type/S0 实现 $+$ n=10 机器 $+$ 逐步不等式直接验证（三 seed $2\,400$ 支撑零 FAIL）。
- `r1411_verify_2to1.py`（R1411）：**「2→1」的 n=10 独立验证**——全胞桶枚举（星互补）$+$ 前像聚合：$2\,400$ 支撑、$1\,150\,786$ 对零违例。
- `r1412_n5_dissect.py`（R1412）：**(N5) 负纤维解剖**——复现 $52$ 负纤维（首次运行含掩码序 bug，修正后一致）；输出每纤维 $(A_1,\bar A_1)$ 型对与 $8$ 染色明细。
- `r1413_deg3_elimination.py`（R1413）：**度≥3 消去搜索**——星→邻点路径替换、$(\star)$ 组合、固定系数非负组合的判决（皆为否证记录；含 (K3) 素材）。
- `r1414_star_resolution.py`（R1414，**当前权威复核门**）：**(II) 度≥3 消去**——`n7census`（全机器：R1414-A 恒等式 $5\,660/5\,660$、K3 $5\,660/5\,660$、推论 cor2）与 `n10rand`（随机机器：d3-K3、d4-D2、d5-X1、单边删除）；引入 (K3) 适用域 $z\notin\{u,v\}$。
- `r1417_bucket_demotion.py`（R1417）：**「2→1」的逐 $\mu$ 解剖**——四类胞和 $(A_{00},A_{01},A_{10},A_{11})$（$j$-边不用/单用 $\times2$/双用）；$\Delta=A_{01}{+}A_{10}{-}A_{11}\ge0$（n=6 穷举 $42\,530$ 检查零违例、全偶）、近恒等式 $\Delta=A_{00}$ 于 $96.64\%$、$\Delta\ge A_{00}$ 于 $97.4\%$（偏差 $\pm2/\pm4/\pm6/\pm8$）；含 D-163 口径（分类空间）说明。
- `r1418_bucket_bijections.py`（R1418）：**「2→1」的三双射骨架**——$A_{10}=\sum_{A_{00}^{f}}V^f$、$A_{01}=\sum_{A_{00}^{G}}V^G$、$A_{11}=\sum_{A_{00}^{f\cap G}}V^{fG}$（值级零失配：n=6 $42\,530$ $+$ n=7 $233\,400$）；$\eta$-恒等式 $\Delta=\sum_{A_{00}}\eta$（$\eta\in\{-1,0,1,2\}$）；三条对合（$\sigma$、$\sigma_\star$、$\sigma\circ\sigma_\star$）no-go。
- `r1420_bucket_fill_reduction.py`（R1420，**归约修复弧**）：**桶非负性的填充链新证骨架**——`fill`（$c_\nu\ge c_{\nu^{\rm fill}}$：n=6 maxH$=3$ $44\,100/44\,100$、maxH$=4$ $221\,145/221\,145$）与 `base`（全填基例 $=$ 4 星分配胞之和，公式与桶逐位吻合 $11\,444/11\,444$、基例 $\ge0$ $11\,444/11\,444$；配对结构 $v_3{+}v_4$、$v_2{+}v_4$ 全真）；$\Longrightarrow$ 「桶和 $\ge0$」$=$ 填充链 $+$ 基例，(II) 非必要；含 R1380 方向审计修正。
- `r1486_level3_polarization.py`（R1486，**B-引理的极化结构弧**）：五类 $(S,T_1,T_2,P,J)$ 坐标下 —— 模式 `ident`（sympy 符号级：恒等式 I 五类展开 $D=T_1T_2+P(Z-J)-SJ$、恒等式 II 逐类线性 $Z_X(N+e)=Z_X(N)+wZ_X(N/e)$、**恒等式 III 极化式 $B_e=T_1T_2'+T_1'T_2+P(Z'-J')+P'(Z-J)-SJ'-S'J=\mathcal F(x+x')-\mathcal F(x)-\mathcal F(x')$**；五命名图 $\times$ 全 $(u,v)$ 残差 $\equiv0$）／`deg2`（$\deg g=2\wedge N(g)=\{a,b\}$ 闭式 $D=U\cdot Z_H$，$39/39$）／`hform`（$N\!-\!g$ 显式载体双森林求和，Fraction $56/56$）／`scan n [wmode]`（$n\le5$ 全标号图 $\times$ 全有序 $(g,a,b)$ $\times$ 全 $(u,v)$：$613\,800$ 判决，$D\ge0$、$B_e\ge0$、极化式零违例；并报两条 split 条件违例）／`halves`（半边与 AM–GM 极化界判决：$T_1T_2\ge SJ$ 违例 $69.0\%$、$P(Z-J)\ge SJ$ 违例 $30.6\%$、AM–GM 极化界违例 $37.0\%$）／`pairing`（交叉配对分解 $(C1')$ $T_1T_2'+P'(Z-J)\ge SJ'$ 违例 $33.0\%$、$(C2')$ $T_1'T_2+P(Z'-J')\ge S'J$ 违例 $1.23\%$（非真空 $2.22\%$）；两式之和恰为 $B_e\ge0$）；落盘 `logs/r1486_scan_n5.log`、`logs/r1486_sample_n6.log`
／`halves`（半边与 AM–GM 极化界判决：$T_1T_2\ge SJ$ 违例 $69.0\%$、$P(Z-J)\ge SJ$ 违例 $30.6\%$、AM–GM 极化界违例 $37.0\%$）
- `r1487_sj_injection.py`（R1487，**$D\ge0$ 的 $S\times J$ 保权注入弧**）：把 $D=T_1T_2+P(Z-J)-SJ\ge0$ 化为保权计数不等式 $S\cdot J\le T_1T_2+P(Z-J)$；模式 `cover`（单侧臂移入覆盖率，$n{=}4$ 达 $100\%$ 但**靶为双朝向、无内容**）／`coll`（碰撞统计）／`match [n] [ngraphs] [max_out] [cap] [mmax]`（严格单朝向靶 $(T_1\times T_2)\uplus(P\times(Z-J))$ 下逐 $(N,g,a,b)$ 跑 Kuhn 最大匹配：双臂/六路移入 $R\subseteq G\setminus F$ $+$ 双侧移出 $A\subseteq F\setminus G$ 保 $\nu$）。关键读数：$n{=}4$ 全枚举 $12\,864$ 对、$n{=}5$ 采样 $234\,330$ 对**未匹配 $0$**；$n{=}6$ 采样 $603\,708$ 对未匹配 $18$–$36$（$|A|\le3$），部分臂族（另一样本）$745\,278$ 对未匹配 $30$；单侧族在严格靶下未匹配 $288/12\,864$（$2.24\%$）$\Longrightarrow$ 双侧交换本质、且 $|A|$ 与臂粒度两种扩展均不收敛；落盘 `logs/r1487_match_n6*.log`、`logs/r1487_partialarm.log`
- `r1488_residual_diag.py`（R1488-B，**残差类型判决**）：对未匹配的 $(F,G)$ 区分「无像型（$\mathrm{cand}=\varnothing$）」与「容量型（有像但被抢占）」；$n{=}6$（$840$ 实例、$603\,708$ 对、$|A|\le3$）给 **无像型 $0$／容量型 $18$** ⟹ 反证「缺口在移动类型」，正确诊断 $=$ Hall 容量不足
- `r1488_nu_bucket.py`（R1488-A/C，**逐 $\nu$ 桶系数级判决**）：按逐边重数向量 $\nu$（$=$ 单项式边重数）分层，比较 $\#(S\times J)_\nu$ 与 $\#\big((T_1\times T_2)\uplus(P\times(Z-J))\big)_\nu$；$n{=}6$（$804$ 实例／源 $1.09$M 对）与 $n{=}7$（$450$ 实例／源 $1.41$M 对）**违例桶 $0$** ⟹ $D\ge_{\rm coeff}0$ 的系数级证据；用法 `python research/r1488_nu_bucket.py [n] [ngraphs] [mmax] [seed]`
- `r1422_base_fingerprints.py`（R1422）：**基例 4-胞引理有限指纹**——(L1) $v_3<0/v_4<0\Rightarrow(\mathrm{gab},\mathrm{sep})$ 对 $+$ 互补四模式（全 $+1$）；(L2) 精确互补 $(v_1{+}v_2,v_3{+}v_4)\in\{(-1,+1),(-2,+2)\}$；n=6 $11\,444$ $+$ n=7 $64\,637$ 零违例。
- `r1490_unicyclic_probe.py`（R1490-B，**纯 split 桶和探针**）：$S(U)=\sum_{A:A,\bar A\ \text{皆森林}}\eta(A)$ 的暴力精确求解（$C_k$ 全弧长、环$+$悬挂路径、$K_{2,3}$），并给出五类型判据 `ctype`/`eta` 供其余脚本复用。
- `r1490b_general_probe.py`（R1490-F）：**随机多重图普查**——$3\,433$ 实例零违例（legit 和 $\le0$），同时报告"全子集和"（不施加双森林约束）有 $1\,232$ 例为正 ⟹ **森林约束是本质的**。
- `r1490e2_big_probe.py`（R1490-F，**权威精确求解器**）：DFS $+$ 回滚并查集，只枚举双森林染色；`solve(n,edges,g,a,b) -> (S, #legit)`；用于全部大域判决。
- `r1490c_cycle_arcs.py` / `r1490h_cycle_closed.py`（R1490-B）：**环闭式**——前者按弧长三元组列暴力读数（$k\le10$），后者用 sympy 做 $27$ 项符号和，得 $\Sigma=1-(2^p-2)(2^r-2)$ 并指出两单色态（$AAA$ 给 $0$、$BBB$ 给 $+1$）须剔除。
- `r1490g_reductions.py`（R1490-C/D）：**归约门**——(L1) 非终端叶 $S(U)=2S(U-e)$（$106/106$）；(L2) 非终端 $2$ 价 $S(U)=S(U^*)+2S(U-v)$（$250/250$，首版漏因子 $2$，见 D-167）。
- `r1490i_split_SI.py`（R1490-F）：**(S,I) 配置的 a-b 臂翻转合法性解剖**——给出 `flip_legal/flip_illegal/no_ab_path` 三类计数；反例图（triangle-chord，$S=0$）给 $4$ 合法 $/9$ 非法 ⟹ 翻转注入只覆盖一部分，残余需 (GE)。
- `r1490k_final_gates.py`（R1490 收尾三闸）：(a) $n\le5$ **全图穷举** $10\,504$ 判决零违例；(b) 平行对归约 $S(U)=2S(U/uv)$（$62/62$）；(c) 环闭式 $k\le9$ 全弧长零失配。
- `r1490l_delcon.py`（R1490-G，**删-缩判决**）：`S`（终端可重合、环丢弃）、`delete_edge`、`contract_edge`；判据 $S(U)\le S(U-e)+S(U/e)$——非孤立终端实例 $322/322$ 存在该边（逐边全成立仅 $205/322$）。
- `r1490m_contraction_gate.py`（R1490-A，**收缩归约机器门**）：$\nu=2\mathbf1_B+1\mathbf1_U$ 下逐 $(\pi,\sigma)$ 对表 $\#\{(F,G)\}=\#$ 商图双森林染色；$453$ 可行 $\nu$ 零失配、$39$ 个"$U$-边为 $B$-内部边"的不可行 $\nu$ 左侧恒空。
