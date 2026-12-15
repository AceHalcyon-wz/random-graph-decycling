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
`r2220_core_layer.py`（R2220-A：**最大伪森林层指数的 2-核边界恒等式**——$t_G(A)=t_{C_2}(A_c)+\kappa_B+i_F$、$e_G(A)=e_{C_2}(A_c)+\nu+\sum_{a\in A_c}m_a$，层多项式为 $C_2$ 的顶点加权形态 $F_K^{(G)}=\lambda^{\nu}\sum_{A_c}\lambda^{e(A_c)}\prod_{a\in A_c}\lambda^{m_a}$；$n\le34$、$c\in\{3,4\}$ 共 $15$ 例双穷举零失配；另含 $\eta/n$、$i(G)/n$ 的大 $n$ 标度模式 `bulk`；落盘 `finiten/r2220_core_layer.json`、`finiten/r2220_eta_scaling.json`）
`r2230_lipschitz.py`（R2230-A：**层指数对交换距离的 Lipschitz 律加单交换图连通性普查**——$\vert t(A)-t(A')\vert\le\partial(A\triangle A')\le2D\,\mathrm{dist}$，$30$ 例 $\binom N2$ 全对零违例、比值实测 $\le0.25$；同时给出单交换图不连通的两枚反例；落盘 `finiten/r2230_lipschitz.json`）
`r2230b_jswap.py`（R2230-A(ii)：**$j$-交换 token 图的连通阈值**——两枚反例的阈值分别为 $j=2$ 与 $j=3$，供 R2240-A 的 Hamming 形态对照）
`r2240_hamming.py`（R2240-A：**最大伪森林族的 Hamming 直径** $\Delta=\max\vert A\setminus A'\vert$——判据 $N_K\le\sum_{i\le\Delta}\binom Ki\binom{n-K}{i}$，故 $(L)\Leftarrow\Delta=o(n/\log n)$ 且无需连通性；$30$ 例 $\Delta\le6$、$10/30$ 例 $\Delta\le1$；落盘 `finiten/r2240_hamming.json`）
`r2250_ceiling.py`（R2250-A：**伪森林微正则熵与计入极大性的一阶矩天花板**——精确整数 DP $P(n,j)=\sum_k\binom{n-1}{k-1}[k^{k-2}P(n-k,j-k+1)+U_kP(n-k,j-k)]$（$P(4,4)=15$、$P(6,6)=3\,670$）；$\Sigma(w')=-(1-w')\log(1-w')+(1-w')(1-\log2)$；天花板 $c=3/4/6/8/10$ 给 $0.1937/0.2380/0.2611/0.2466/0.2288$（原锚 $0.24374$）；落盘 `finiten/r2250_ceiling.json`）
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
`r2200_teprofile.py`（R2193-A：**层剖面与单点夹逼**——zeta-max 位掩码精确算 $(k,e)$ 全谱，得 $c_t$、$t_{\max}$、$e_{\min}$、$\Delta(\lambda)$ 与 $J(B)=r+t$ 恒等式；$n\le28$）。
`r2200b_brute.py`（R2193-A 门：**逐子集 DSU 暴搜的独立实现对撞**，$18/18$ 全 $(k,e)$ 直方图相等；并给纯度数下界 $q^\ast_c$）。
`r2200c_sweep.py`（R2193-A 门：$n=26,28$ 的 $t_{\max}$ 扫描，$36$ 图共 $1\,358$ 个最大伪森林）。
`r2194_components.py`（R2193-A(vii)：最大伪森林的分量结构、连通计数 $M^{\rm conn}_k$ 与一步熵崖 $N_{K-1}/N_K$）。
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
- `r1500_split_sym.py`（R1500-A，**split 桶对称化机器**）：输出 $(S;g,a,b)$ 的完整 $5\times5$ 桶矩阵并核验对称化恒等式；用于稠密定理与桶结构普查。
- `r1500b_bucket_identity.py` / `r1500c_bi_scan.py`（R1500-B/C，**桶恒等式判决**）：检验 $c_{SI}=c_{P,T1}+c_{P,T2}+c_{T1T2}$（普遍为假：$82/1886$ 失败，$n\le5$ 的 $1032/31467$ 失败例**全为 SP**）；非 SP 上亦非普遍（采样 $1/8$ 失败）⟹ 正确形式必须含 $c_{PS}+c_{PP}$（$=$ GAP-59）。
- `r1500_paths.py` / `r1500e_absorb_match.py`（R1500-D，**路径吸收 + 商树分类 + 匹配判决**）：`absorb_path_safe`（受限贪心，拒绝使三终端同分量的边）、`all_negative_images`（三路径 × 两方向 × 全停止时刻）、二部匹配（Kuhn）；读数 $3846/4190$（$91.8\%$），失败 $344$ 例 ⟹ 单射/Hall 仍开。
- `r1500d_dc_scan.py`（R1500-E，**(DC) 逐边判决**）：3-连通简单图上 (DC) 非逐边成立（$18/402$ 边级失败，全部 $S_0=0$）；$S_0<0$ 时"存在 DC 边"零反例。
- `r1501a_bucket_reduction.py`（R1501-A，**桶级归约判决**）：L1 $\mathbf c(U)=2\mathbf c(U-e)$（$140/140$）、L2 $\mathbf c(U)=\mathbf c(U^*)+2\mathbf c(U-v)$（$295/295$），逐桶精确 ⟹ 归约到"最小度 $\ge3$"核。
- `r1501c_m2n4_injection.py`（R1501-C，**$m=2n-4$ 商图二分**）：路径商图显式单射（规则 A/B）；三角形商图单边移动全给 $\eta=0$（GAP-60）；$Q_3$/$C_4$ 全部落三角形型。
- `r1509a_pp_engine.py`（R1509-A，**划分对引擎**）：枚举合法二染并输出划分对分布 $\pi(P,Q)$ 与任意三元组的 $5\times5$ 类型矩阵；`stats()` 给 $S,\Delta,c_{PS},c_{PP}$；自检 = $C_4/K_4/K_4-e/K_{3,3}$。
- `r1509b_scan.py`（R1509-F，**(CS) 全域普查**）：atlas $n\le7$、$m\le2n-4$ 的 $13597$ 个 $(\text{图},\text{三元组})$ 上 $S>0$ 与 $\Delta<0$ 均零例；每 $(n,m)$ 类 $S_{\max}=0$（紧性）。落盘 `r1509b_scan.json`。
- `r1509c_m2n4_matching.py` / `r1509d_goodedge.py`（R1509-C，**匹配与好边普查**）：Kuhn 匹配 + 逐染色好边度数分布（注意：目标类必须用有序版，见 D-171）。
- `r1509e_kernel.py`（R1509-B，**类型矩阵守恒律搜索**）：固定 $(n,m)$ 遍历连通图收集 $25$ 维类型向量，Q 上求核；$n=6,m=8$ 得秩 $10/25$ 与恒等式 $c_{SI}=c_{T1T2}+c_{T1P}+c_{T2P}$。
- `r1509b2_m2n4_ext.py`（R1509-B′，**恒等式定义域扩展**）：$n=8,9$（$m=12,14$）各 $60$ 图（$40\%$ 多重图）× $20$ 三元组，$\Delta\equiv0$、$S_{\max}=0$。落盘 `r1509b2_m2n4_ext.json`。
- `r1509f_target_fix.py` / `r1509g_rules.py`（R1509-C/D，**有序目标类 + 规范选边碰撞率**）：单调邻域在 $K_{3,3}-e$ 上 $8/12$ 无邻居；$P_{ab}$ 负翻转对首/末/近-a/近-b 四规则 nosel$=0$、碰撞 $4$–$188$。
- `r1509h_nosel_scan.py`（R1509-D，**$P_{ab}$ 负翻转引理全域门**）：atlas $n\le7$ 全三元组；nosel$=0$ **当且仅当** $m=2n-4$（$5119$ 三元组），$m\le2n-5$ 起失败。落盘 `r1509h_nosel.json`。
- `r1509e_climb.py`（R1509-E，**爬升引理判决**）：$8478$ 例零违例；"非终端边"版 $114$ 例失败、"非边平均"版 $1230$ 例失败。落盘 `r1509e_climb.json`。
- `r1509e2_climb_n8.py`（R1509-E 补充，**$n=8$ 随机抽样**）：$40$ 图 × $8$ 三元组 $=320$ 例零违例。落盘 `r1509e2_climb_n8.json`。
- `r1509g_core_scan.py`（R1509-F，**核残余区判决**）：$n=10,12$ 立方图各 $20$ 图 × 全三元组（$2400/4400$）$\max S=0$、$\min\Delta=0$。落盘 `r1509g_core.json`。

### R1511–R1514（Δ 侧：终端边恒等式 / GPL / 归约定理 / (CS-R) 扫描）

- `r1511a_split_lab.py`（R1511，**独立暴力引擎**）：按类型桶输出 $S$ 与 $5\times5$ 矩阵；`S_buckets(n,E,g,a,b)` 供 R1512–R1514 复用。
- `r1511b_probe.py` / `r1511c_m2n4_flip.py` / `r1511d_climb_edge.py` / `r1511e_mono.py`（R1511，**结构探针**）：单边翻转像统计、$m=2n-4$ 翻转结构、爬升边统计、单调邻域判决（皆为否证/结构记录）。
- `r1511f_ttable.py`（R1511-F，**$T$-表**）：加边 $ga$ 的逐类 $\Delta$ 系数表与数值对撞（$0$ 失配）。
- `r1511verify_engine.py`（R1511，**独立审计门**）：从零重写（DP $+$ DFS $+$ networkx），$147816$ 判决零失配、$13$ 个手算锚点、$5$ 类破坏自测；落盘 `r1511_verify.json`、`r1511_verify_notes.md`。
- `r1512a_orderings.py`（R1512-A，**三有序口径**）：$V_g/V_a/V_b$ 桶公式、vanish 规则、和式符号读数。
- `r1513a_tree_ext.py`（R1513-A）：终端叶/2-路径/树附着扩展读数（终端叶加倍律 FALSE）。
- `r1513b_trim.py`（R1513-C）：非终端叶 trim（$S=2S(U-x)$，$60/60$）与终端叶对照。
- `r1513c_pathlaw.py`（R1513-B，**$GPL$ 门**）：路径附着 $S(U\cup P_h(x,y))=(2^h-2)S(U)+S(U+xy)$ 的因子/修正项读数。
- `r1510c_engine.py`（R1510-A，**前推划分对 DP 引擎**）：`pi_dp(n,E)`、`eval_all_triples(n,pl,tb,triples)`；自检 $+$ bench（$n=10..16$）。
- `r1514a_residual.py`（R1514-A，**(CS-R) 扫描**）：残余类（互异终端、两两不邻、非终端度 $\ge3$）判决；落盘 `r1514a_residual.json`。
- `r1514b_ttable_proof.py`（R1514-B，**$T$-表机器证明**）：$25$ 类扩展的精确代数核验（模色交换对称）+ 反事实检查。
- `r1515a_cuts.py`（R1515-A，**死枝乘法引理门**）：割点粘贴、终端单侧附着块读数（$S(U)=S(U_2)F(U_1)$ 门 $200/200$）；含跨侧读数（$120$ 例 $S\le0$）。落盘 `r1515a_cuts.json`。
- `r1515d_csprime.py`（R1515-B/C，**(CS′) 判决**）：全简单图 $n\le5$ + $n=6$ 抽样、全有序三元组；$\Delta\ge0$、$\Delta\le c_{PS}$、桶恒等式核对；落盘 `r1515c_csprime.json`。
- `r1512b_scan.py`（R1512-B，**(CS)/GAP-60 大域扫描**）：$657$ 图 / $365901$ 三元组判决 + $102555$ 行 GAP-60 复核；落盘 `r1512b_cs_scan.json`、`r1512b_notes.md`。
- `r1516a_delta_injection.py`、`r1516b_singleflip.py`、`r1516c_cs_matching.py`（R1516-A，**单边翻转注入 no-go**）：bad$\to$SI 与 SI$\to$负类五元组的单边翻转/匹配判决。
- `r1516d_rank.py`（R1516-B，**桶泛函秩**）：$15$ 个对称桶计数 $1207$ 实例秩 $15$、零空间 $0$（线性证书唯一性）；落盘 `r1516d_rank.json`。
- `r1517a_median.py` / `r1517b_matching.py` / `r1517c_structured.py` / `r1517d_simple.py` / `r1517e_branches.py`（R1517-A/B，**分支边分类引理 $+$ 单边翻转匹配 no-go**）：$m=2n-4$ 极值层单边翻转像分类（$334004$ 门）与 $(S,I)\leftrightarrow$ 负类完美匹配判决（$240$ 实例，$102$ 失败）。
- `r1517f_components.py` / `r1517g_comp_all.py` / `r1517h_comp_S.py` / `r1517i_component_anatomy.py` / `r1517j_split_anatomy.py` / `r1517k_fixed_flex.py`（R1517-C，**分量级 $\Delta/S$ 律**）：翻转图连通分量分解与逐分量 $25$ 桶计数（$2272$ 分量零违例）。
- `r1518a_deg2.py`（R1518-A，**度 $2$ 消去门**，$290/290$）、`r1518b_core_census.py`（核类普查）、`r1518c_degcheck.py`（翻转度数）、`r1518e_types.py`（类型转移矩阵）、`r1518f_census.py`（分量结构律普查：$\tau$-不变 / $\#L_3=\#L_1$ / $L_2=2L_3$ 否证）。

**R1519（$\Delta$ 侧整族判死）**：`r1519b_rules.py`（有序目标规则：负类$\to$SI 目标型全错、SI$\to$负类覆盖 $0/36$）、`r1519c_injection.py`（$60$ 实例 $12$ 条规范选边失效 $9$–$24$）、`r1519d_injection.py`（$72$ 实例：完美匹配 $32/72$ 失败、规则失效 $13$–$26$，`bad`$=0$）、`r1519e_good.py`（无好边 SI 占 $15.2\%$；规则碰撞 $572$–$688$）、`r1519f_divergence.py` / `r1519h_divergence2.py`（$\eta$ 散度表示：$PP$ 吸收后恒可行，无信息量）、`r1519a_si_bijection.py`（截面映射普查）。结论：单边注入/匹配/守恒律族**原理上不可能**（R1519-A/B）。

**R1520（分量结构与孤立染色）**：`r1520a_tau.py`（真 $\tau$-不变性判决：$79/7915$ 假；类型多重集对称 $7915/7915$）、`r1520b_isolated.py`（孤立染色结构定理：无合法翻转 $\iff$ 分块双生成树；$(S,I)\to$ 负类翻转距离 $\le3$）、`r1520b_doc_update.py` / `r1520c_doc_update.py`（入档脚本）。结论：R1518-C 的「$\tau$-不变」表述已撤销（R1520-A）。

**R1521（翻转图分层）**：`r1521a_middle.py`（分层引理 PROVED：翻转改 $c_A$ 恰 $\pm1$；"中点块/跨界边恒 2"猜想否证 $2800/2992$；$m=2n-4$ 上 $\Delta=0$ $42/42$；负类染色 $(S,I)$ 前驱分布）、`r1521b_doc_update.py`（入档脚本）。

**R1522（自同构二分与 no-go 族）**：`r1522a_symmetry.py`（独立复核：类型多重集 $\tau$-对称 $318/318$；$\tau$-闭 $30/318$ 与 $\tau$-自由 $288$，验证 $\tau$ 为翻转图自同构导出的分量二分）、`r1522b_twostep.py`（二步配对二部图最大匹配：失败 $218/292$ 分量，二步注入判死）、`r1522c_threefold.py`（桶计数 $S_3$ 对称否证：$c_{T1T2}=c_{T1P}=c_{PT2}$ 违反 $30/72$ 等）、`r1522d_layers.py`（$(c_A,c_B)$ 分层局部化否证：$D_{\rm cell}<0$ $87$ 次、$E_{\rm cell}>0$ $82$ 次）、`r1522e_delcon.py`/`r1522e2_delcon.py`（非终端边删除-收缩：$S=S(U-e)+S(U/e)$ 仅 $30/40$）、`r1522g_doc_update.py`（本批入档脚本）。结论：R1522-A PROVED；其余为 `COMPUTATIONALLY_VERIFIED` 的 no-go，用于封死层内/两步证明路线。

**R1523（距离阶梯注入）**：`r1523a_distmatch.py`（首版三档 $K$ 扫描）、`r1523b_distmatch.py`（固定实例集 $27$ 图 / $1962$ 个 $(S,I)$：到负类距离直方图 $\{1{:}1815,2{:}68,3{:}75,4{:}4\}$；$\le K$ 步饱和匹配 $K=1/2/3$ 失败 $9/7/1$，$K=4$ 全饱和）、`r1523c_doc_update.py`（入档脚本）。结论：多步注入须全局计数，非常数窗口局部匹配。

**R1524（$\Delta$ 端点谱与最小代价双射）**：`r1524a_delta_inv.py`（$\Delta$ 与 $\tau,c_{PS},c_{PP}$ 关系：$\Delta\ne0$ 的 $7$ 例均端点值 $\Delta=c_{PS}$ 且 $S=0$）、`r1524b_delta_ps.py`（端点律 $\Delta\in\{0,c_{PS}\}$ 否证：$88$ 实例中 $1$ 个中间值反例 $n=9,m=10$，$\Delta=12,c_{PS}=20$）、`r1524c_matching.py`（scipy 最小 Hamming 代价完美匹配：代价谱 $\{1,3,5\}$）、`r1524d_doc_update.py`（入档脚本）。

**R1525（局部化证明路线否证）**：`r1525a_local_eta.py`（$\eta$ 与层度数的精确分数拟合：最优系数仍 $400/3028$ 失配）、`r1525b_flow.py`（$\eta+[PP]$ 作按特征类常权散度：非平凡实例精确高斯消元全不可行）、`r1525c_doc_update.py`（入档脚本）。结论：$S=-\#PP$ 的层握手/按类散度路线判死。

**R1526（补偿侧 $(CL)$/CL-a 的 $t$-量词缺失与大 $t$ 反例）**：`r1526a_cl_a.py`（CL-a 系数级检验：$707$ 三元组中 $8$ 例负系数）、`r1526b_cl_a_check.py`（负例多项式展开）、`r1526c_cl_t.py`（$t=1$ vs $t=100$ 的 $(CL)$ 例外搜索：$t=100$ 出 $3$ 例非 $K_4$ 异常对）、`r1526d_cl_verify.py`（独立实现：直接枚举森林 + 导数直接求和，复现 K4 锚点 $t+t^2-2t^3$，核验反例）、`r1526e_doc_update.py`（本批入档脚本）。结论：$(CL)$ 与 CL-a 缺 $t$ 量词、大 $t$ 假；$Q\ge0$ 本身不受影响。

**R1527（$(CL)$ 有限族分类否证）**：`r1527a_cl_family.py`（初版族检验）、`r1527b_cl_family_fast.py`（快速引擎：同一森林枚举求 $Q_G,Q_{G-g},Q_{G/g}$；$t\in\{10,100,1000\}$、$7908$ 对：异常对 $10$ 例中 $7$ 例在有限族外）、`r1526d_cl_verify.py`（独立收缩图引擎复核：删除-收缩恒等式 gap $=0$；K4 锚点复现）。结论：$(CL)$ 有限族分类在 $n=6$、$t\ge6$ 被显式反例否证；$Q\ge0$ 本身不受影响。

**R1528/R1529（3-连通「存在好边」与 $t$ 边界）**：`r1528a_3conn.py`（3-连通族初测：$K_4$ 对边 3 例外、其余零）、`r1528b_conn.py`（numpy 向量化引擎，DFS 回滚 DSU 枚举森林）、`r1528c_clpp.py`（$(CL″)$：$\kappa\ge3$ 零例外 $720$ 对、$\kappa=2$ 对照零例外）、`r1529a_3conn_t.py`（$t$ 大边界：$n=8,m=16$ 在 $t\ge1000$、$n=9,m=17$ 在 $t\ge3000$ 出现 3-连通例外，$Q$ 系数全非负）。结论：$(CL″)$ 仅在 $t\le t_c$ 成立；§4.5 删-缩归纳对一般 $t$ 失效。

**R1531/R1532（$R$-残差的删-缩归纳蓝图）**：`r1531a_Rrec.py`（四终端图 $N,X,R$ 的精确多项式引擎；锚点 $N(C_4)=2t^2+4t^3$）、`r1531b_Rdeep.py`（$M_R=M_N-2X(H-e)X(H/e)$ 复现 $150/150$；$M_R$ 符号统计 $92/94$ 非负）、`r1532a_verifier.py`（递归归纳验证器：$258/260$ 闭环、基例 $619/619$）、`r1532b_badedges.py`（坏边特征）、`r1532c_stalldiag.py`（停滞诊断：最小停滞图 $n=7,m=8$）、`r1532d_doc_update.py`（入档脚本）。结论：$(L)$ 核心的 $R$-残差归纳蓝图（缺坏边/停滞族纸面刻画）。

**R1590（GAP-60 关闭：终端叶引理 + 形状定理全量）**：`r1590a_leaflemma.py`（确定性 xorshift 种子 20261023）——G1 终端叶引理 $u=C(G'),v=-C(G')$ 于 $G'=G-\ell$（水平 3）$360/360$ 含三角色中间恒等式；G2 孤立终端 $23/23$、G3 非终端叶 $65/65$ 均零；G4 度 2 律（含平行邻）$470/470$；G5 度 3 律（异邻三光滑图和 / 重复邻 $\{x,x,y\}$ 的 $2S((G-z)+xy)$ / 三重平行鸽笼零）$539/539$；G6 全归约管线 $=$ 直接枚举（$n=5$ 全 $210$ + $n=6..9$ 随机 $240$，简单+多重）零失配且 $u+v=0$；G7 判别性（错计数 $226/300$ 误配）；G8 双引擎 $150/150$；另与 r1580a_shape 引擎对撞 $120/120$（logs/r1590b_crosscheck.log）。结论：$S_{\rm both}=c_Gx^2y(x-y)$ 对一切水平 4 多重图成立 ⟹ $\Delta\equiv0$（GAP-60）PROVED。落盘 `r1590a_leaflemma.json`、`logs/r1590a_leaflemma.log`。

**R1591（爬升引理 GAP-61 瓶颈刻画）**：`r1591b_sfix_probe.py`（六项 S 口径与 r1490e2 权威求解器对撞 120/120；level 5–7 300 图：S≤0 零正例、Δ≥0 零反例、爬升存在性零 NOGOOD、R_TN/R_minterm 300/300）；`r1591c_peredge.py`（逐边普适 H1–H4 全假：226/3085、312/3966、327/3239、111/1701）；`r1591d_rules2.py`（规范选边全败：距离 24/501、度数 7–30/501；lex 504/504 系循环伪象）；`r1591e_ttpairs.py`（TT_ga/TT_gb 0/400 为循环（R1511-A(I1) S(U+ga)=0 ⟺ (CS)）；TT_ab 63/198 假）。落盘 `r1591b_sfix_probe.json` 等 4 个 JSON。

**R1592（叶情形 (CS)：三角色恒等式 + 开关构造与单取证伪）**：`r1592b_leaffix.py`（三角色叶恒等式任意水平 275/275；正项 N₂ 统一）；`r1592c_inject.py`/`r1592d_coll.py`/`r1592e_minu.py`/`r1592f_stress.py`（贪心吸收开关：negmiss=0；小样零碰撞）；`r1592i_bigstress.py`（种植叶大样 177/4075 碰撞，稠密核）；`r1592j_rules.py`（八决胜规则 33708 元素全有碰撞 2218–4846 ⟹ 吸收式单射架构证伪，negmiss 恒 0）；`r1592h_roundtrip.py`（逆规则 35/63）；`r1592a_leafD5.py`（终端度 2 无二项拟合 24/244）；logs/r1592g_par.log（平行对 2S 一般水平假 52/786 → 勘误 41）。落盘 r1592*.json。

**R1593（S 的色对分解）**：`r1593b_pairdec.py`（S_q = N_SI − K − A_q − 2B_q，N_SI/K 标号无关；384 图 × 3 标号零失配；(CS) ⟺ N_SI ≤ K + min_q(A_q+2B_q)）；`r1593a_exact.py`（τ-部分交换对合 no-go：τ(pos)∩M₁=∅）；logs/r1593c_strong.log（强猜想 N_SI ≤ K 假 13/384，最小例 K_{1,3}）。落盘 r1593b_pairdec.json。

**R1594（(CS) 交换型注入族判死）**：`r1594a_deg3_2flip.py`（六项 S 度 3 分裂一般水平假 13/363；≤2 翻 Hall 一般域 7/305 全在已闭域）；logs/r1594b/c（真残余域含环无终端边终端度≥2：12/39 失败、亏量 250，R>L 仍缺配 ⟹ 固定 k 交换邻接无望）。结论：吸收/τ-部分交换/有界翻转三族全灭，转全局计数或 M2-P1a。落盘 r1594a_deg3_2flip.json。

**R1595（(A4) 开工：精确双对二阶矩引擎）**：`r1595a_overlap.py`（d-正则图上逐 (A₁,A₂) 双伪森林对精确枚举 + 位掩码重叠直方图；d4 阈值 ratio 1.005–1.039 无发散；重叠峰位随 n 移动（n12=R900 下界、n18=超几何均值）⟹ Laplace 中心非常数）。落盘 `r1595a_overlap.json`。

**R1596（(A4) ρ(r) 剖面）**：`r1596a_rho.py`（可交换性分解 E[X²]=Σ c(r)p(r)，对角门与计数门全过；d4/k=2n/3、n=12..21、30 图/点：ρ 三区制——中部 0.55–0.8 负相关、近分离端 ~0.21n 增长但权重 e^{−0.174n}、对角 1/p₀；ratio 1.062→1.031 缓降）。落盘 `r1596a_rho.json`。

**R1597（ρ(r) 的 d 依赖）**：d5/d6 扩测（d6 用环面初始化 C(n;1,2,3)+swap，避开 D-20 拒绝采样伪影——首测单图 ratio≡1 已拦截）。中部 ρ≈0.55–0.8 与 d 无关（普适 0.6）；翼增长 d4 线性 0.21n、d6 二次 ≈0.15n² 但权重指数压制；d5 ratio 1.014–1.062、d6 1.008–1.022。落盘 r1597a_rho56.json、r1597b_d6fix.json、r1597c_d6circ.json。

**R1598（(A4) 预算耦合核判决）**：`r1598a_budget.py`（固定 (n,d,k,r) CM 配对采样测 corr(e₁,e₂)；闭式 E[e₁]=dk(dk−1)/(2(dn−1)) 门全过；核 U 形：中间 ≈0、r_min 翼 0.23/0.37/0.56 随 d 增 ⟹ 中部 ρ≈0.6 抑制 = 分量级结构相关，翼 = 预算耦合）。落盘 `r1598a_budget.json`。

**R1599（(A4) 率重合推论）**：`r1599a_analysis.py`（中心 ρ 表 n=12..21 单调升 0.535→0.618、1/n 外推 ≈0.70；推论 Φ₂=2Φ₁+O(1/n) ⟹ (A4) = 翼区率占优 + 中区 O(1) Hessian 控制；下一动作 = n∼30 成对 MC 采样器）。

**R1600（(A4) 混合 ansatz 否证）**：`r1600a_mixture.py`（N_RR-混合模型预测 ρ_center≈1.0–1.05 vs 实测 0.54–0.62；Jensen 一般性 ⟹ 密度混合只能正相关 ⟹ 中部抑制 = 分量拓扑级条件负依赖；下一诊断 = R-块森林结构条件化）。

**R1601（(A4) 固定对诊断）**：`r1601b_cond2.py`（修正 |A₂| 与 pf 判据双 bug 后：ρ_fixedpair=0.174、P[A₂|A₁]=0.25%≪1.42%；e(R) 分桶桶内仍 0.17–0.35、eR≥3 桶联合≡0 ⟹ 负依赖载体 = R-块环结构约束，(A4) 分解变量应取 e(R)；首版 bug 记录 logs/r1601a）。

**R1602（e(R)-分层独立性否证 + CI 声明）**：`r1602a_phi2.py`（ρ_model≈3.2>1 vs 实测 0.174 的 95% CI [0.04,0.5]（联合仅 3 事件，已声明不得作定量常数）；载体收窄到 R-块边位置（环路由）共享交互；下一动作 = 2×10⁶ 样本 + τ(G[R]) 分桶）。

**R1603（2×10⁶ 固定对诊断）**：`r1603a_big.py`（11 联合事件，ρ=0.133 CI [0.066,0.237] 钉死；(eR,cR) 指纹桶内 ρ_b=0.05–0.11 比总体更深 ⟹ 交互在指纹残余自由度（R-边位置环路由）；六连判 R1598–R1603 收官）。落盘见 logs/r1603a_big.log。

**R1604（全 E_R 条件化 + 消元定载体）**：`r1604a_erfull.py`（1020 个 E_R 哈希、top-400 覆盖 73%；混合模型 ρ_model=2.19 vs 实测 0.121 ⟹ 七连判收官：负依赖唯一可能载体 = R-stub 的 S/T/U 定向分配；Φ₂ 交互项定型为共享分裂参数 γ 的变分式）。落盘见 logs/r1604a_erfull.log。

**R1605（γ-分裂分层）**：`r1605a_gamma.py`（1.2e6 样本按 (n_RS,n_RT) 分层：ρ=0.079；4/4 联合事件在平衡分裂 n_RS=n_RT∈{5,6,7}；层内正相关（预测 0 vs 实测 4）、跨层反相关主导 ⟹ Φ₂=inf_γ[·] 鞍点在平衡分裂、抑制来自 γ 竞争重排；收官条件 = 平衡分裂鞍点存在性）。

**R1606（平衡分裂鞍点对称化引理）**：`r1606a_saddle.py`（F 凸 + 熵凹 + S↔T 可交换 ⟹ Φ₂ 下确界在对角线 γ_S=γ_T；二次族门 200/200 PASS ⟹ (A4) 化为单变量不等式 inf_x[Ent+2F(x)] ≥ 2Φ₁；诚实项 = F（ψ-重路由率）的凸性未纸面）。

**R1607（F 显式 + 强化凸性）**：`r1607a_F.py`（F(x)=kψ(μ₀+2x/k)；ψ″=(λ−1)/λ³>0 ∀λ>1 ⟹ F 全超临界域严格凸（无 √3 阈，脚本注释误式被 sympy 纠正）⟹ R1606 对称化引理前提全部无条件成立；(A4) 剩 O(1) 前因子记账 + S–S 边一阶修正）。

**R1608（鞍点 O(1) 记账）**：`r1608a_o1.py`（均场核变分：鞍点在平衡分裂（n=12..96）；Δ=−0.38→+41.8 随 n 增长 ⟹ 中区率级压制 ρ<1；(A4) 率级组件全就位，剩 S–S 边一阶修正 + Δ 增长阶 + Laplace 前因子换元）。

**R1609（勘误 R1608 + 修正 F）**：`r1609a_growth.py`（S–S 预算一阶修正并入 F：μ 仿射、凸性保持；发现 R1608 变分对象符号错误（应为 Φ₂=min_γ[F₁+F₂−Ent]），原 Δ 表作废、(A4) 率级状态回退至 R1606+R1607；D-272 固化：变分对象符号须由概率–指数对应逐项核验）。

**R1610（正确对象评估 + 双重计费识别）**：`r1610a_correct.py`（Φ₂=min[F₁+F₂−Ent] 对角化简评估：logρ_rate/n→−1.70 与实测 Θ(1) 矛盾 ⟹ 核模型把共享 R-环率计了两次；修正结构 Φ₂=Φ₁(RS)+Φ₁(RT)−Φ₁(R)（容斥，下轮对撞）。

**R1611（容斥不足 + 条件超额分解识别）**：`r1611a_inex.py`（容斥版 logρ/n→−1.688 与未修正同 ⟹ 双重计费假说否证；正确分解 = 共享结构率 + 两侧条件超额率（O(√n)/O(1) 级，自然给 ρ=Θ(1)）；整集 ψ-率组合原理上不适配精确共享事件；下动作 = 引擎测条件超额率剖面）。

**R1612（条件超额剖面：预算守恒定量闭合）**：`r1612a_excess.py`（600k 样本：P[pf₂|exc₁] 单调升 0.0017→0.021；pf₁⟺exc₁=1；P[pf₂|exc₁=1]=0.123·P₂ ≈ ρ⁻¹ 量级吻合；exc₁+exc₂ 近守恒 ⟹ 负依赖 = 预算守恒下的超额反相关，机制链 R1598–R1612 定量闭合于固定对层面）。落盘见 logs/r1612a_excess.log。

**R1613（n-标度设计 no-go）**：`r1613a_nscale.py`（固定连续区间对 P₁ 指数饥饿 0.0029→1.3e-5、exc₁=1 事件 838→2，条件无分辨率 ⟹ 设计不适用；正确设计 = 引擎内随机对 (exc₁,exc₂) 分桶，未跑）。

**R1614（随机对 exc 律 + 带结构）**：`r1614a_randpairs.py`（随机 k-子集对按 exc₁ 分桶：n=21 联合质量全部集中于 exc₁=6、七个邻桶全零、低超额桶恒零（与固定对符号相反）⟹ ρ<1 由带宽窄度决定；Φ₂ 剖面式定型 = 带概率 × 条件带概率 / 单点²；警示：n=21 仅 ~4 联合事件，带宽定量需 10²× 样本）。

**R1615（40× 带宽测量推翻窄带）**：`r1615a_band.py`（1.2–2.4e5 对/点：rel(e) 光滑单调升曲线 0.47→1.84，R1614 窄带系 4 事件伪象；rel(1)=0.471 ≈ ρ_center=0.535（n=12）⟹ ρ=rel(1)、(A4) 化为「联合超额剖面 1-平移占优 rel(1)≤1+O(1/n)」；n≥15 端点桶仍噪声级）。

**R1616（锚定增强 rel(1) 三点闭合）**：`r1616a_bigrun.py`（拒绝式锚定 exc₁=1、每锚 400 条件 A₂：rel(1)=0.537/0.442 @ n=15/18 与 ρ_center=0.549/0.568 吻合 ⟹ ρ=rel(1) 三点全立、(A4) 数值面闭合；剩余 = 剖面平移比解析式 + 系综校正）。

**R1617（独立对阴性对照）**：`r1617a_excprof.py`（独立 k-子集对：P(exc₂|exc₁=1)≈P(exc₂) 逐桶成立（比值 0.95–1.02、平移 ≈0）vs 重叠对 rel(1)≈0.5 ⟹ 压制全部重叠中介、与图级涨落无关；(A4) 解析载体定型 = R-块条件接线律（Θ(r) 规模））。

**R1717（爬升引理等价性 no-go；非边平均恒等式）**：`r1717_sigma.py`（δ-演算逐染色恒等式 $\Sigma=\sum_\chi[\eta(N_A+N_B-N)+\sum a\delta_A+\sum b\delta_B]$，$800$ 例零失配；同脚本并列 $S$ 与 25 桶引擎，另含 `S_of`/`Sigma_direct`/`Sigma_identity` 三实现互校）；`r1717_gate2.py`（加权版 $+$ $n=8,9$ 稠密域，$60$ 例正有理权零失配）；`r1717_main.py`（合并门：C1 恒等式 $500/500$、C3 终端边归零 $213/213$、C5 平凡归零 $500/500$、$S>0$ 零例、爬升零失败、$\Sigma<0$ $224/500$；落盘 `decycling_results/finiten/r1717_round.json`）；`r1717_weights.py`（十族结构权重的加权平均：全部仍失败，$46$–$221/400$ ⟹ 权重族无法救活平均路线）；`r1717_ge_dc.py`（(GE)/(DC) 与齐次版对撞：$S<0$ 域零失败、齐次版失败 $36$–$44/278$ ⟹ (GE*)/(DC*) 是真归纳步）。

**R1720（Kahn $k{=}2$ 的 2×2 行列式形态）**：`r1720a_plucker.py`（恒等式 $\mathrm{Cov}=\frac{t^2}{Z^2}(z_{00}z_{11}-z_{10}z_{01})$，`Fraction` 精确、$23$ 例 $\times4$ 个 $t$ 与暴力协方差零失配；含 `zS`/`pmul`/`psub`/`is_forest` 工具）；`r1720b_plucker_stress.py`（圈上闭式 $\Delta=[t(1+t)]^{L-2}$，$L\le8$；$220$ 随机多重图系数级零违例）；`r1720c_plucker_wide.py`（$K_4/K_{3,3}/W_4/Q_3/C_L+$弦/$\theta$ 图全对 $+140$ 随机，$461$ 对零违例）；`r1720d_plucker_large.py`（掩码全枚举版：三次图 $n=10,12$ 全对，$330$ 对零违例；无缩并簿记）。落盘 `decycling_results/cavity/r1720*.json`。
**方法学读本**：`reference/openai_math/METHOD_TRANSFER.md`（local smoothing 2026-10-25 六动作 $+$ Wang–Zahl 三动作 $+$ 与 $(U)/(L)$ 对表）。

**R1722（ND-立方：Kahn 的 minor-闭强化；混合引理判死）**：`r1722a_lattice_lsm.py`（立方 $\{0,1\}^F$ 上的对数次模检验；`z_S` 用原顶点并查集构造 minor，含"$S$ 成圈 $\Rightarrow0$"守卫；$k\le6$、$14$ 图零违例）；`r1722b_cube_high.py`（$2$-面形式，$k\le6$；$k{=}7,8$ 另见命令行核查，$256/512$ 状态零违例）；混合/倾斜引理的反例扫描在同一轮命令行中完成（$14/300$、$67/300$、$96/200$、$183/200$）。
**R1725（不相交对 Kahn 的二点割分解与 $3$-连通归约）**：`r1725a_twocut.py`（二和恒等式 $Z(N)=Z_d(M)Z(H)+Z_c(M)Z_d(H)$ 与同侧坍缩 $\Delta_{ef}(N)=Z_d(M)^2\Delta_{ef}(H+st^w)$ 的首版门，$40/40$；含 `RDSU`/`enum_forests`/`connected_pred`/多项式工具）；`r1725b_2sumfactor.py`（跨侧因子化 $\Delta_{ef}=A_HA_M$ 与 $C(e;s,t)$ 符号普查的首版，6 族 $288$ 个非零 $A$ 系数级零负）；`r1725_twocut_kahn.py`（结构化族 $+$ 随机图 $+$ $K_4$ 二和树的合并普查）；`r1725_final.py`（定稿四定理门：同侧 $60/60$、跨侧 $49/49$、一点割 $19/19$、$A\ge_{\rm coeff}0$ 七族 $396$ 例零负 $+$ 值级 $1116$ 正$/\ 342$ 零$/\ 0$ 负、$K_4$ 二和树 $n{=}10$、$m{=}21$ 的 $30$ 对 $\times3$ 个 $t$ 零负值；落盘 `decycling_results/cavity/r1725_2cut_kahn.json`）；`r1726_threecut.py`（$3$-割跨侧 $40$ 例逐系数非负、$K_5/K_{3,3}/$Petersen 全对系数级零违例）；`r1727_kcut.py`（任意点割的 $2\times2$ 余子式展开 $\Delta=\sum_{\{\pi,\sigma\}}(A_\pi a_\sigma-A_\sigma a_\pi)(w_\pi u_\sigma-u_\pi w_\sigma)$，$k{=}3$ 的 $24/24$ 零失配 $+$ $Z$ 的五模式分解 $24/24$）；`r1728_coeff_stress.py`（$3$-连通族系数级压力测试：三次 $n{=}10,12$、$4$-正则 $n{=}9$、$W_5,W_6,K_{4,4}$，共 $187$ 对零负系数）；`r1729_reduce.py`（端到端归约算法：找割 $\to$ 跨侧判 FREE / 否则坍缩成有效边，$48/48$ 精确，状态 CORE $6$ / FREE $42$）；`r1730_k3signs.py`（$k{=}3$ 的 $10$ 项符号普查：正 $60$ / 负 $22$ / 零 $218$，$\Delta$ 本身 $0/30$ 负 $\Longrightarrow$ 割方法在 $k{=}2$ 结构性终止）；`r1731_indep.py`（R1725-B 的第二实现：全 $2^m$ 位掩码 $+$ BFS 森林/连通判据，无并查集无递归，$20/20$ 零失配）；`r1732_multivar.py`（多变量（逐边权）$A$ 的系数普查，显式反例 $n{=}6$：$6$ 个 $-2$ 单项式 $\Longrightarrow$ 多变量形态为假，且与单变量引擎按总次数聚合逐位相同）；`r1733_chain_entropy.py`（核 $+$ 一条链的顶层剖面：$K_4$ 加链 $N_{k_{\max}}\equiv2$、$K_{3,3}$ 加链 $\equiv12$，链长 $2..12$ 不变）；`r1734_chain_invariance.py`（$7$ 个核 $\times$ 单/双链 $132$ 例：$k_{\max}$ 加性 $132/132$，$N_{k_{\max}}$ 均不增）；`r1735_chain_factor.py`（链因子精确式 $Z^{pf}=\sum_{A_K}t^{\vert A_K\vert}F(A_K)$、$F=(1+t)^m$ 或 $(1+t)^m-t^m$，$30/30$）；`r1736_multichain.py`（多链顶层过滤公式 $99/99$；$K_4+\{(0,3),(1,2)\}$ 是加性失效反例）；`r1737_er_chains.py`（ER 2-核链/核统计：$c{=}3$ 给 $n_2/n{=}0.7726$、$m_2/n{=}1.3270$、分支点 $0.5372$、$d_2{=}0.2354$、链数 $0.1931$、平均链长 $1.219$）；`r1738_lagrange.py`（**Lagrange 塌缩**：$k$ 割的 $\binom{\vert\Pi\vert}2$ 项 $=\langle A,w\rangle\langle a,u\rangle-\langle A,u\rangle\langle a,w\rangle=-(\sum_\pi A_\pi u_\pi)^2\operatorname{Cov}_m(\partial_f\log Z^\pi_M,\partial_e\log Z^{\lnot\pi}_H)$，$k{=}3$ 的 $24/24$ 零失配；协方差负 $18$/正 $0$；另给「全对反向」判决 $172/190$ $\Longrightarrow$ 需加权重排）；`r1739_k5_shape.py`（$k{=}5$ 首版分级普查 $n\le10$：$30/30$ 给 $b\le0$、$a>0$、$S\le0$）；`r1740_k5_layers.py`（$k{=}5$ 三层分解 $S=A+B+C$：层 $(4,1)$ 只正、$(2,3)$ 只负、$(1,4)$ 恒零；完整残余域 $n{=}10,11,12$ 共 $144$ 例，$c_{SI}^{(3,2)}\le c_{\mathrm{neg}}^{(3,2)}$ 与 $S\le0$ 均 $144/144$；$A\in[612,836]$、$\vert B\vert\in[276,450]$、$\vert C\vert\in[608,866]$、$S\in[-500,-132]$，无一为零）；`r1741_k5_carrier.py`（层 $(3,2)$ 的载体普查 $334$ 例：$c_{SI}^{(3,2)}\le c_{\rm neg}^{(3,2)}$ 的单项/双项候选命中率 $14$–$331/334$，而 $c_{SI}^{(3,2)}\le c_{SI}^{(4,1)}$ 为 $334/334$（正–正比较，不含符号））；`r1742_2sum_blocks.py`（$2$-割胶合使顶层计数坍缩：$K_4$ 链 $r{=}1..5$ 给 $4,9,1,1,1$、$K_{3,3}$ 链 $15,1,1$、$K_4$ 星 $9,1,1$，对照 $r$ 个不交 $K_4$ 给 $4^r$；块型/共享对相邻性/胶合拓扑全交叉后恒 $O(1)$）；`r1743_deficit.py`（度数赤字必要条件 $\sum_B\deg-e(G[B])\ge e-k_{\max}$ 的首版门）；`r1744_deficit_rate.py`（**R1744**：该界 $\equiv\#\{A://vert A\vert{=}k,e(A){\le}k\}$ 的双向门 $150/150$；率 $\Xi_c(\kappa)$ 的闭式 $+$ 二项律核验（$\log\mathbb E/n\Xi\to1$，差 $O(\log n)$）；$\Xi_c(\kappa_q)$ 七点表 $0.0711..0.4343$ 全正；临界松紧 $\varepsilon_c{=}0.54/0.49/0.40$；落盘 `finiten/r1744_deficit_rate.json`）；`r1744b_deficit_finite.py`（$n\le34$、$c{=}3$、每点 $2$ seed 的精确 $N_{k_{\max}}$ 与 $R_{k_{\max}}$：$R/N\in[3,400]$、$\log R/n\in[0.11,0.31]$；落盘 `finiten/r1744b_deficit_finite.json`）；`r1744c_beta_profile.py`（**R1744-G**：松弛索引集按圈度剖面分类——含恰一个环分量者占 $96\%$–$100\%$（$n{=}32$：$1185/1193$、$125/125$；$n{=}28$：$2282/2371$），即超额质量全部由「一个圈度 $\beta\ge2$ 的团 $+$ 树」承担；给出 $(L)$ 的等价形态 $N_k=R_k-D_k$ $\iff$ 单团族与松弛计数的加法相消；落盘 `finiten/r1744c_beta_profile.json`）；`r1745_deficit_identity.py`（**R1745**：赤字恒等式 $e(G[B])=\sum_B(\deg-1)-r-\#\{\text{tree}\}$ 的门 $14\,769/0$；最大伪森林上 $e(G[B])\in\{0,1,2,3\}$、$37\%$ 为零、树分量 $0$–$7$（$n\le34$）；落盘 `finiten/r1745_deficit_identity.json`）；`r1746_component_profile.py`（**R1746**：最大伪森林的分量剖面——分量数 $2$–$8$、最大分量 $0.35n$–$0.84n$、树分量全为孤立点；典型 $[28,1]$、$[15,12,1,1,1,1,1]$（$n\le34$）；落盘 `finiten/r1746_component_profile.json`）；`r1746c_blob_injective.py`（**R1746-C**：巨块顶点集 $\mapsto$ 最大伪森林近单射——$8/10$ 单射，例外仅 $38$ vs $32$、$56$ vs $55$；落盘 `finiten/r1746c_blob_injective.json`）；`r1746d_blob_rate.py`（**R1746-D**：单环诱导子图一阶矩率 $\Xi^{\rm blob}_c(s)=H(s)+s\log(sc)-cs^2/2$，与 $u_N=N!/(2N)\sum_{j\le N-3}N^j/j!$ 的精确值对表（$u_3..u_6=1,15,222,3660$）；$c{=}3$ 零点 $s^\dagger=0.90138$；落盘 `finiten/r1746d_blob_rate.json`）；`r1748_coeff_kahn.py`（**R1748-A** 系数级 Kahn：全部 $n\le5$ 简单图 $+$ $n=6..9$ 随机稀疏图，$20\,688$ 边对逐系数零反例；`r1748b_coeff_kahn_stress.py`：$K_5,K_6,K_{3,3},K_{3,4},Q_3,$Petersen,$W_5$、$3$-正则随机、倍边多重图，$880$ 对零反例；`r1748c_coeff_kahn_sparse.py`：$18$ 个 $n=10..12$、excess $1$–$2$、围长 $\ge4$ 稀疏图，$1095$ 对零反例（其中 $731$ 恒零 $=$ 块局部性）；`r1748d_conv_identity.py`：**R1748-D** 卷积重排恒等式 $\Delta=(\sum A t^i)^2-(\sum N_0t^i)(\sum Gt^i)$ 的门 $30/30$）；`r1748h_dense_girth.py`（危险族反例猎取：$K_7$、Heawood（$m{=}21$）、$K_{4,4}$、$K_{3,5}$、钻石、$K_4$ 二割链，$16$ 对，$\min$ 系数全 $0$）；`r1748i_type_decomp.py`（**R1748-I** 五型分解 $\Delta=E N_0+BB'-D(A+E)$ 的门 $8/8$；**R1748-J**：$D\preceq E$ 在 $7/8$ 例失败，$K_6{-}3$ 的 $D_4{=}72>E_4{=}54$）；`r1748l_theta.py`（**R1748-L**：$\theta_{a,b,c}$，$2\le a\le b\le c\le5$，三种 $e,f$ 位置，$60$ 对零反例；`finiten/r1748l_theta.json`）

**R1749（相邻对 $\Delta$ 的顶点删除原子分解；相邻对块不等式二分）**：`r1749_vertex_atoms.py`（三种模式）——`gate`：五型经 $G-v$ 的森林 $+$ 附着多项式表出（R1749-A）、$\Delta$ 的原子核与**各向同性**（R1749-B）、逐原子各向同性门（R1749-C）、四块分解，全部与暴力枚举逐系数对撞（落盘 `finiten/r1749_gates.json`）；`census 30 seed`：$43$ 族 $1249$ 边对（$n\le14$、$m\le24$：$K_7,K_{4,4},K_{3,5},14$ 点 $21$ 边图、$K_4$ 二和链、钻石链、$\theta_{a,b,c}$ 九族、$C_{10},C_{12},Q_3$、随机稀疏 $6$ 族 $\times3$、三次 $10/12$、倍边）系数级 $\Delta\ge0$ 零反例（R1749-D，落盘 `finiten/r1749_census.json`）；`splits 40 seed`：两条块不等式 `(i)` $BB'\succeq AD_{\rm I}$ 与 `(ii)` $E(A+E+B+B')\succeq AD_{\rm II}$ 的判决——(i) $818/818$ 零反例、(ii) 失败 $178/818$（失败面 $=$ 二和链/钻石链/随机稀疏）（R1749-E，落盘 `finiten/r1749_splits.json`）。`orient` 为相邻对的 $(u,v,w)$ 规范化（D-277）。

**R1751（相邻对 $\Delta$ 的顶壳 $=\tau^2\mathrm{TI}^2$ 与平方律）**：`r1751_top_shell_square.py`（对每个相邻/非相邻边对算 $[t^{2n-4}]\Delta$，判完全平方并记录 $\tau(E_0)$；结果：相邻 $959/959$、非相邻 $1026/1026$ 全为平方；另有 sympy 有理数精确门 $6/6$ 核验三终端恒等式 $A^{(n-3)}=\tau(R_{uv}R_{vw}-\mathrm{TI}^2)$，见 R1751-A/D-279；落盘 `finiten/r1751_top_shell.json`）。**R1751-A 已升 `PROVED`**（三行：all-minors 矩阵树 $+$ Jacobi 互补子式 $+$ $ac-b^2=(a+c-2b)c-(b-c)^2$；R1752-B 为可复用子式引理）；**R1752-A** 排除"第二壳 $=$ 单电流乘积平方和"（$K_4$ $19/9$ vs $10/9$；Petersen $253/24$ vs $41/36$）。**R1753-A/B（壳层尺寸偏置诊断）**：矩阵-森林定理只给 $\prod_C\vert C\vert$-加权的 $k$-森林计数，而第二壳需要**无偏**计数（$K_4$ $\#2$-森林 $15$ vs $\sum_{x<y}\det L[V\setminus\{x,y\}]=48$；Petersen $4680$ vs $66\,000$）⟹ 顶壳是最后一个可根化（行列式可表达）的壳，GAP-73/93 的障碍 $=$ R1715/R1721-E 的尺寸偏置税首次显形于第二壳；"纯电学"证明整族 no-go（numbers in the doc §9.8）。**R1754（链侧计数不等式的反例 + 加性验证）**：`r1754_chain_additivity.py`（精确枚举 ER 2-核的 $k_{\max}$ 与核 $k_{\max}$：$c=3$、$n_{\rm core}\le20$；**反例**：$n_{\rm core}=20$ 时 $k_{\max}=16=11+5$（加性成立）但 $N_{k_{\max}}(2\text{-核})=28>23=N_{k_{\max}}(\text{核})$，机制 $=$ 割链（$|A_K|=k_{\max}+1$、少一个内部点、$K[A_K]$ 超额度 $1$）；加性 $4/4$ 成立；落盘 `finiten/r1754_chain_additivity.json`）。**R1755-A/B（链–核顶层公式，修正版）**：$k_{\max}(K+\text{链})=\sum_im_i+\max_{A_K}[\vert A_K\vert-\mathrm{Exc}_K(A_K)]$，$\mathrm{Exc}_K=\sum_{\text{comp}}(e_c-v_c)^+$（割链偿付超额度）；精确门 $7/7$（$n_{\rm core}=12..20$）；顶层计数 $=$「argmax 数 $\times$ 最小割选择数」之和（R1754-A 见证：$25$ 个 argmax、$N_{k_{\max}}=28$，重数 $3$ 与 $2$）。

**R1757（链条的收缩图形态：加性与顶层精确恒等式）**：`r1757_chain_cut.py`（`lemma` 模式：伪森林点删除上界引理 $\mathrm{pdel}(C)\le(e-v)^+$ 的三层门——$n\le6$ 全部 $26\,704$ 个连通简单图、随机 $n=7,8$ 共 $1\,447$、随机多重图 $3\,000$ 零违例；`formula` 模式：R1755-A 的 $\mathrm{Exc}_K$ 公式在 $K_4$ 两链见证给 $6\ne5$、$8/8$ 随机 ER 2-核全败，而修正的收缩图加性 $k_{\max}(K+\text{链})=\sum_im_i+k_{\max}(M)$ 与顶层恒等式 $N_{k_{\max}}(G)=\sum_{A\in\mathcal A^\ast}\sum_{S\in\mathcal C(A)}\prod_{i\in S}m_i$ 在结构化 $7/7$ 与 $4\,620/4\,620$ 小核上精确命中；落盘 `decycling_results/finiten/r1757_chain_cut.json`）。

**R1776（$(H_2)$ 的双图交叉形态与拆分判决）**：`r1776_h2_split.py`（$(H_2)=\Delta_{\rm cross}+\Delta_{\rm cross}^{\,(f,e)}$；交换半 $20/20$、原半 $16/20$、合计 $20/20$；落盘 `finiten/r1776_h2_split.json`）。
**R1778（$(H_2)$ 的五型核与直径瓶颈）**：`r1778_avg_h2.py`（对 $g$ 平均 $S\succeq0$；$344/344$）、`r1779_refined_h2.py`（收缩型变 $+$ 精确核公式，门 $1087/1087$；平均 $375/375$）、`r1780_kernel_table.py`（$5\times5$ 核表，唯二负元 $(A,D),(D,A)$）；落盘 `finiten/r1778_avg_h2.json`、`finiten/r1779_refined_h2.json`、`finiten/r1780_kernel_table.json`。
**R1779（$(H_2)$ 的双线性型与型差瓶颈）**：`r1781_bilinear.py`（双线性型公式 $(H_2)=A(E_h-D_h)+A_h(E-D)+\cdots$，门 $393/393$；型差 $E-D$、$E_h-D_h$ 的闭式；落盘 `finiten/r1781_bilinear.json`）。
**R1780（$K_{2,n}$ 上 $(H_2)$ 的列转移证明）**：`r1782_k2n_proof.py`（列引理 $+$ 符号 $m$ 的双线性型零余项 $+$ $n\le6$ 的 $10$ 个 $g$ 核验；$(H_2)=2t^2(1+t)^3(2t+1)^{2(n-3)}$；落盘 `finiten/r1782_k2n_proof.json`）。
**R1781（$(H_2)$ 对一切 $g$ 的门）**：`r1783_allg_gate.py`（$g$ 遍历 $E_0$ 全部取法，含接终端/平行边：$584/584$；接终端 $434/434$、干净 $150/150$；落盘 `finiten/r1783_allg_gate.json`）。
**R1782（扇族 $(H_2)$ 完全闭式）**：`r1784_fan_family.py`（列代数 $+$ 符号 $(X,Y)$ 零余项 $+$ $11$ 个扇核验；$(H_2)=2t^2(1+t)^3\prod_i((1+t)^{L_i}-t^{L_i})^2$；落盘 `finiten/r1784_fan_family.json`）。
**R1783（领圈定理）**：`r1785_uvw_core.py`（$u,w,c_0$ 为 $v,x$ 的三个度 $2$ 公共邻点：$(H_2)=2t^2(1+t)^3Y_H^2$ 对任意核；$11$ 核门 $+$ 两条必要性见证；落盘 `finiten/r1785_uvw_core.json`）。
**R1784（领圈弱化）**：`r1786_collar_weak.py`（$u,w$ 同邻 $y$ $+$ $v,y$ 有度 $2$ 公共邻点：$(H_2)\succeq2t^2(1+t)^3Y_H^2$，额外边只加非负修正；$11/11$；落盘 `finiten/r1786_collar_weak.json`）。
**R1785（领圈去度约束）**：`r1787_collar_free.py`（纯局部模式「$u,w$ 同邻 $y\ne v$ $+$ $v,y$ 有公共邻点」：$(H_2)\succeq2t^2(1+t)^3Y_H^2$，$c_0$ 余边任意；$17/17$；落盘 `finiten/r1787_collar_free.json`）。
**R1786（领圈的多图稳健性）**：`r1788_collar_multi.py`（平行边在核/$v$–$y$/$u$/$w$ 处：$(H_2)\succeq2t^2(1+t)^3Y_H^2$ 仍成立，$6/6$；落盘 `finiten/r1788_collar_multi.json`）。
**R1787（覆盖率与两条路线判死）**：`r1789_collar_coverage.py`（ER $n=2\times10^4$、$c=3$：领圈 $0/40\,000$、弱条件 $22/40\,000$；型单调 LP 极值 $-z_A(z_B+z_{B'}+2z_D)$；顶壳 $2\times$平方 $4/22$；落盘 `finiten/r1789_collar_coverage.json`）。
**R1789（割点处 $(H_2)$ 因子化 $+$ 2-连通归约）**：`r1790_h2_block.py`（$(H_2)(G,g)=2\Delta_{ef}(B)Z_{R-g}Z'_R$ for $g\notin B$；$11/11$；落盘 `finiten/r1790_h2_block.json`）。
**R1791（2-和恒等式 $+$ 52 状态障碍）**：`r1791_2sum.py`（$Z_G=Z_AZ_B-a_1b_1$，$3/3$；五型界面需 Bell(5)$=52$ 分区；落盘 `finiten/r1791_2sum.json`）。

**R1775（删除–收缩恒等式与森林基例）**：`r1775_dc_identity.py`（$\Delta(G)=\Delta(G-g)+t(H_2)+t^2\Delta(G/g)$ 门 $20/20$；森林基例三分情形 $40/40$；(H2) $\succeq0$ ⟹ 一般 Kahn；落盘 `finiten/r1775_dc_identity.json`）。

**R1774（$(H_1)$ $=$ 收缩图上的 Kahn）**：`r1774_contraction.py`（含 $g$ 的森林 $\leftrightarrow$ 收缩图 $(E_0+g)/g$ 的森林；$u_X=z_X(H')$ 门 $15/15+18/18$；(H2) 两分 $18/18$ vs $15/18$；落盘 `finiten/r1774_contraction.json`）。

**R1773（单调性增量的两分）**：`r1773_increment.py`（恒等式 $23/23$；$u_{10}u_{01}\succeq u_{00}u_A$ 与 $u_{10}z_{01}+u_{01}z_{10}\succeq u_{00}z_A+u_Az_{00}$ 各 $23/23$；第一半 $=$ 条件化 Kahn；落盘 `finiten/r1773_increment.json`）。

**R1772（$\Delta$ 的边加法单调性与生成树归约）**：`r1772_monotone.py`（(M1)：$116$ 个单步加边零反例；端到端 $\Delta(G)\succeq\Delta(T\cup\{e,f\})$：$97/97$；(M1) $+$ R1764-A ⟹ 系数级 Kahn 对一切 $E_0$ 连通图成立；落盘 `finiten/r1772_monotone.json`）。

**R1771（割点的块因子化与仙人掌定理）**：`r1771_block_factor.py`（$\Delta(G)=\Delta(B)Z_R^2$（同块）/ $\equiv0$（异块）；三例逐项相等；⟹ 仙人掌的 $\Delta$ 全为平方形态，`PROVED`；落盘 `finiten/r1771_block_factor.json`）。

**R1770（仙人掌背景的平方形态）**：`r1770_cactus_scan.py`（树边替换为边不交圈得到的仙人掌，$n\le11$、$130$ 个相邻边对：$\Delta=t^p(1+t)^pS^2$（$S\succeq0$）$130/130$；失效条件定位为「存在非单圈的 2-连通块」，$K_4$ 为最小见证；落盘 `finiten/r1770_cactus_scan.json`）。

**R1769（纯圈背景 $\Delta$ 的完全闭式）**：$\Delta=t^{x_3}(1+t)^{x_3}D_{x_1}^2D_{x_2}^2$（$D_k=(1+t)^k-t^k$，$x_3$ 为不过 $v$ 的弧），Möbius 换元 $r=t/(1+t)$ 四行证明；门 $363/363$ 暴力 $+$ $451/451$ 符号核对 ⟹ 系数级 Kahn 在纯圈背景全壳成立（`PROVED`，脚本 `research/r1768_cycle_closed_form.py`）。

**R1768（纯圈背景四型闭式）**：`r1768_cycle_closed_form.py`（$E_0=C_n$：$z_{00}=U-V$、$z_{10}=U+V-a_1-b_1$、$z_{01}=U+V-a_2-b_2$、$z_A=U-V+\sum(b_i-a_i)$，容斥三行；门 $363/363$；落盘 `finiten/r1768_cycle_closed_form.json`）。

**R1767（$\Delta$ 的因子级系数正性）**：`r1767_factor_positivity.py`（$530$ 个相邻边对：每个不可约因子系数全非负，零反例；重复因子库以 $16t^3+19t^2+8t+1$、$K_{3,3}$ 型 $162t^6+\cdots+1$、$3t^2+3t+1$ 为首；落盘 `finiten/r1767_factor_positivity.json`）。

**R1766（平方形态的边界与取边/加边口径陷阱）**：`r1766_unicyclic_scan.py`（正确加边口径：随机单圈 $E_0$ 上 $37/90$ 过、$53/90$ 败，最小反例 $K_4$ 给 $\Delta=t(16t^3+19t^2+8t+1)$；落盘 `finiten/r1766_unicyclic_scan.json`，另见附录 B 的 D-282）。

**R1765（单圈背景的平方形态与稠密图的边界）**：`r1765_cycle_background.py`（$E_0=C_n$、$n\le10$：$34/34$ 个互异构型 $\Delta=t^p(1+t)^pS^2$（$S\succeq0$）；$K_4,K_5,K_{3,3},W_4$,Petersen 上无平方分解（$15/15$ 否）⟹ 平方机制止于圈秩 $3$；落盘 `finiten/r1765_cycle_background.json`）。

**R1764（树背景族的 $\Delta$ 是精确平方）**：`r1764_tree_background.py`（$G=T\cup\{uv,vw\}$：$\Delta=t^{Y-\alpha}(1+t)^{2N-Y-\alpha}((1+t)^\alpha-t^\alpha)^2$ 为精确平方 $\Rightarrow$ 系数级 Kahn 在全族成立；闭式门 $14/14$ 暴力 $+$ 平方分解 $121\,027/121\,027$；落盘 `finiten/r1764_tree_background.json`）。

**R1763（第二壳的无偏森林计数解剖）**：`r1763_second_shell.py`（$E_0$ 连通时 $[t^{2n-5}]\Delta=\tau R_{uv}\sigma_{01}+\tau R_{vw}\sigma_{10}-\tau A_4-\sigma_{00}A_3$，门 $204/204$；拆分失败 $6/204$ 与 $192/204$；落盘 `finiten/r1763_second_shell.json`）。

**R1762（最大伪森林的局部最优性引理 $+$ 超额次数扫描扩深）**：`r1762_local_optimality.py`（引理 $\mathrm{Exc}(A'+x)=\max(0,d_e-1-t)\ge1$：$10$ 族 $357$ 检查零违例；$q_{\max}\in\{0,1\}$ 于 $10$ 个更深 ER 核（$n_{\rm core}\le29$、$n_K\le21$），累计 $24/24$；落盘 `finiten/r1762_local_optimality.json`）。

**R1761（$K_4$ 链的有限状态转移与三阶递推）**：`r1761_k4chain_transfer.py`（$8$ 个可达状态；DP $=$ 精确枚举 $k\le12$；$N_k=2N_{k-1}+N_{k-2}+2N_{k-3}$ 于 $k=4..40$ 全等，$N_{40}\approx1.26\times10^{17}$，$\lambda\approx2.659$；落盘 `finiten/r1761_k4chain_transfer.json`）。

**R1760（链侧 $(L)$ 的最终归约与超额次数实测）**：`r1760_excess_degree.py`（$14$ 个随机 ER 2-核：$q_{\max}=\max_{\mathcal A^\ast}\mathrm{Exc}_M\in\{0,1\}$、无 $\ge2$；$N_{k_{\max}}(G)\le N_{k_{\max}}(M)(q_{\max}+1)(n_Khm_{\max})^{q_{\max}}$ 为 PROVED 归约，落盘 `finiten/r1760_excess_degree.json`）。

**R1759（$\Delta=d_1+d_2$ 精确两项与零余量 no-go）**：`r1759_two_term.py`（$29$ 族 $1225$ 对：$d_1\succeq0$ $1225/1225$、$d_2\succeq0$ $927/1225$、$\Delta\succeq0$ 全过；$(ii)$ 的负系数跨 $k=7..22$，故"只补高壳"不成立；落盘 `finiten/r1759_two_term.json`）。

**R1758（连通核的顶层计数可以指数多）**：`r1758_kernel_degeneracy.py`（$K_4$ 共享边链 $k\le10$：$N_{k_{\max}}=4,9,24,65,172,457,1216,3233,8596,22857$，$k=4..10$ 满足 $N_k=2N_{k-1}+N_{k-2}+2N_{k-3}$；$K_4$ 桥串链 $N=3k+1$；两者最小度均 $3$；落盘 `finiten/r1758_kernel_degeneracy.json`）。

**R1750（deg-4 正规形 + (AB) 重排与判决普查）**：`r1750_deg4_normal_form.py`（`deg_G(v)=4$ 时 $\Delta$ 压缩为九箱多项式 $X_{00},X_{10},X_{01},X_{11},X_{20},X_{02},Y_0,Y_1,Y_2$ 的显式式（R1750-A），并核验 $(AB)$ 的重排恒等式 $BB'-AD_{\rm I}=t^2[X_{10}X_{01}+X_{02}(2X_{10}+X_{11})+X_{20}(2X_{01}+X_{11})+4X_{20}X_{02}-X_{00}X_{11}]$（R1750-B，**无 $X_{11}^2$ 项**，见 D-278）；门 $2418/2418$，落盘 `finiten/r1750_deg4.json`）；`r1750_ab_search.py`（$(AB)$ 判决普查：$n\le5$ 全部简单图、树/单圈 $n=6..8$、随机稀疏 $n=6..10$、三次图、对抗族（$v$ 连 $u,w,x,y$ 且 $x$–$u$、$y$–$w$ 有意并联），合计 $23\,036$ 对零反例（R1750-C）；`adv_*` 族落盘 `finiten/r1750_ab_adv.json`；`full` 模式含四正则，单机较慢）。

**R1817（终端三分与退化行归一形；口径勘误）**：`r1817_normalform.py`（钻石二和的双重边读法：R1795-A $\Delta$ 三分解 $2/2$、R1804-A $C$ 三元组对全部非合并 $g$ $9/9$、$t=1$ 整数暴力逐项核验；落盘 `finiten/r1817_normalform.json`）；`r1817_terminal_class.py`（终端分类：增量恒等式 $254/254$、$(H_1)=\Delta(G/g)$ $234/234$、终端弦 $34/34$、平行类 $119/119$；落盘 `finiten/r1817_terminal_class.json`）；`r1818_terminal_uw.py`（终端弦/平行类的结构恒等式与符号普查 $172/172$ 零负例；落盘 `finiten/r1818_terminal_uw.json`）；`r1819_uw_split.py`（逐项路线判死：$u_E\succeq u_D$ $6/53$、$u_B\succeq u_D$ $0/119$；落盘 `finiten/r1819_uw_split.json`）。\n\n**R1822（$(H_2)$ 的互补型与单侧判决）**：`r1822_complement_form.py`（恒等式 $84/84$；$Y\succeq0$ $84/84$、$X\succeq0$ $80/84$、逐项 $73/84$ 与 $82/84$；落盘 `finiten/r1822_complement_form.json`）。\n\n**R1823（交叉配对判否）**：`r1823_cross_pair.py`（$X+Y$ 与 $X^\prime+Y^\prime$ 各 $85/85$，交叉配对 $81/85$；$n=5$ 穷举 $7620$ 元组零反例；落盘 `finiten/r1823_cross_pair.json`）。\n\n**R1824（值级扫描与 AD 工具缺口）**：整数枚举扫描 $3254$ 次零负例（$n\le9$、$m\le15$、$t\in\{1,2\}$）；GAP-96 $=$ Ahlswede–Daykin 四函数定理未进入 $(H_2)$ 证明带。\n\n**R1826（$\Delta$ 四量闭式）**：$\Delta_{ef}=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$（Möbius 一行，门 $25/25$）；弱于 $k=2$ 负相关，余项为 $Z\cdot\#\{u\sim w,v\ \text{分离}\}$。\n\n**R1827（$k=2$ 负相关反例）**：加权森林测度（$t=1$）上 $u\sim v$ 与 $v\sim w$ **正相关**（$n=7$，八边，$0.0803<0.1827$，缺陷 $-4432$），同一图 $\Delta=5968>0$ ⟹ $\Delta\succeq0$ 严格更弱。\n\n**R1828（Kahn $k=2$ 的单图形态）**：$\mathrm{Cov}(e,f)=-t^2\Delta/Z_G^2$、$\Delta=C_{uv}C_{vw}+Z_HC_{uw}-2Z_HC_{uvw}$ $\Longrightarrow$ Kahn $\Longleftrightarrow$ 单图不等式；三角形与 $n=7$ 双重核验。\n\n**R1829（AM–GM 判否与三事件不等式）**：充分条件 $C_{uv}C_{vw}C_{uw}\ge Z^2C_{uvw}^2$ 违反 $5814/7500$（D-298）；$p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$ $9000$ 组零违反、树族等号。\n\n**R1830（$E/D$ 二分）**：$\Delta=C_{uv}C_{vw}-Z(D-E)$；$E\ge D$ 自动成立，困难只剩 $D>E$。\n\n**R1831（$\Delta$ 最终简化形）**：$\Delta=(B+E)(B^\prime+E)-A(D-E)$；$D\le E$ 自动，残余 $=D>E$ 的对数凹型不等式。\n\n**R1832（Kahn $k=2$ 归纳骨架 $+$ Lemma C）**：型递推（$522/522$）、极化恒等式、基例 $\Delta=mt(1+mt)$ 已证；唯一缺口 $\Xi(h)\succeq0$（$760$ 多项式 $+$ $6639$ 整数门零违例）。\n\n**R1833（Lemma C 的叶边情形）**：叶边 $h$ 给 $\Xi(h)=2\Delta(H-h)\succeq0$；缺口缩到 $\delta\ge2$。\n\n**R1834（$\Xi$ 子族分解）**：$\Xi(h)=2\Delta(H/h)+\Xi_{\rm cross}$；$\Xi_{\rm cross}$ 可负（$154/672$，D-299），Lemma C 化为定量吸收。\n\n**R1835（平均横截不等式）**：$\sum_h\Xi_h(t)\ge0$ 足以推出点态 Kahn；$1040$ 次求和零负例，$14$ 图系数级非负。\n\n**R1836（D-300）**：$\sum_h\Xi_{{\rm cross},h}$ 可负（$254/1200$）；平均式不能拆。\n\n**R1838（圈上 $\Xi$ 闭式）**：$C_5/C_6$ 各弧型给 $2t(1+t)^2(2t+1)^2$ 等正乘积 ⟹ Lemma C 在圈图成立。\n\n**R1839（单图 $\Delta$ 块因子化）**：同块 $\Delta(H)=Z(R)^2\Delta(B)$；混合终端 $\Delta=ZC_{uw}$ ⟹ 困难只剩 2-连通。\n\n**R1840（$\theta$ 图上的 Lemma C）**：$4$ 族 $\theta$ 图 $\Xi\succeq0$；耳分解前两级（圈、$\theta$）已覆盖。\n\n**R1841（文献核对 arXiv:2610.00549）**：仅大 $\lambda$ 边负相关；连通相关一般不正（§6, $\mathcal{S}_8$）；全 $\lambda$ 仍开。\n\n**R1842（2-耳/3-连通族）**：$K_4,K_{3,3},K_4+$耳、Petersen 上 $\Delta$ 与全部 $\Xi$ 系数级非负。\n\n**R1843（$(M1)$ 扩门与等价）**：$2000/2000$；$(M1)\Longleftrightarrow(H_2)+t\Delta(G/g)\ge0$，弱于 $(H_2)\succeq0$，且 $(M1)\Rightarrow\Delta\ge0$。\n\n**R1844（$(M1)$ 悬边情形）**：悬边增边 $\Delta(H+g)=(1+t)^2\Delta(H)$；$(M1)$ 残余 $=$ 两端已在图中的增边。\n\n**R1845（单圈图判决）**：$\Delta$ 非负 $40/40$；平方形态 $29/40$ 判否。\n\n**R1846（树上 $\Delta$ 闭式）**：$\Delta(T)=t^{\alpha+\gamma}(1+t)^{2m-\alpha-\gamma-2\beta}((1+t)^\beta-t^\beta)^2$，门 $30/30$；树基例免费，$(M1)$ 成为唯一缺口。\n\n**R1847（树 $+$ 弦的 $\Xi$）**：三平方和；$\Xi\succeq0$ $50/50$，平方形态 $22/50$。\n\n**R1848（三事件不等式）**：Kahn $k=2$ 的新充分目标 $p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$（AM–GM，门 $16500$ 零反例）；D-298 撤回。\n\n**R1849（$R_p$ 比值）**：$R_p=d^2Z/(abc)\le1$，树族取等号 $200/200$；非单调（D-301，$325/1028$）。\n\n**R1850（三事件不等式扩门）**：$n\le9$ 上 $1770$ 次零违反、$R_p$ 最大恰 $1.0$；累计 $\approx18\,270$ 零反例。\n\n**R1851（代数正规形）**：三事件不等式 $\Longleftrightarrow$ $xy+xz+yz+xyz\ge w$（$x=B/D$ 等）；树族为恒等式。\n\n**R1852（$\Phi$ 的零集）**：$\Phi=xy+xz+yz+xyz-w\ge0$，零集 $=$ 树（$200/200$）。\n\n**R1853（$\Phi$ 在圈上的闭式）**：平方分子/正分母立方，$C_4..C_7$ 全正；猜想一般图 $\Phi=P^2/Q^3$。\n\n**R1854（多项式化）**：$\Phi=N/D^3$、$N\succeq0$（$56/56$）；D-302 分子非平方（$K_4$ 反例）。\n\n**R1855（$N$ 的稠密图门）**：$K_4,K_{3,3},$Petersen、$K_4+$耳上 $N\succeq0$。\n\n**R1856（逐壳账本）**：`r1856_shell_ledger.py`（$K_4,K_{3,3}$,Petersen,$K_{1,3}$ 逐壳 $+$ $120$ 随机；D-303）。\n**R1857（顶壳恒等式）**：`r1857_top_shell.py`（$\deg N\le3n-6$，顶壳 $94/94$ 为零）、`r1858_schur_top.py`（Schur 证明 $8$ 项检查，$46/46$）。\n**R1859（恒等式门）**：`r1859_identities.py`（$N=(D+E)\Delta-ZE^2$ $40/40$；F3/F4 $0/40$；行列式表述仅极大秩）。\n**R1860（$(M1)$ 系数级）**：`r1860_m1_coeffwise.py`（$400/400$ 零违例）。\n**R1861（收缩递推与 $(BL)$）**：`r1861_bilinear_reduction.py`（递推 $229/229$、$(BL)$ $0/229$）。\n**R1862（终端对边跳变）**：`r1862_invariance_bl.py`（$(BL)$ $0/310$；$\Delta(G)\succeq\Delta(T)$ $0/22$；终端对边 $27/90$ 非零，全为 $(u,w)$）。\n**R1863（$(BL)$ 结构）**：`r1863_bl_structure.py`（分块恒等式、$\Phi$ 因式、$\Phi=0$ 例）。\n**R1864（$\Phi$ 拆分与 D-305）**：`r1864_bl2.py`（$\Phi=2\Delta(H/g)+\mathrm{polar}(\delta,c')$；$\delta\succeq0$ $18/233$；$(BL2)$ $117/233$ 违例）。\n**R1865（$\Phi$ 四项形）**：见 `r1863_bl_structure.py` / `r1864_bl2.py` 的恒等式核对。\n**R1866（$(BL)$ 扩门）**：`r1866_bl_shell.py`（$331$ 例 $\Phi\succeq0$；$\deg\Phi\le2n-5$；leading 公式否证）。\n**R1867（$(BL)$ 超加性）**：sympy 恒等式 $\Phi=Q(c+c')-Q(c)-Q(c')$、悬边 $\Phi=2\Delta(H)$。\n**R1868（D-306）**：两图超加性测试（$200$ 对，$55$ 违例）。\n**R1869（$n\le10$ 三门联测）**：`r1869_wide_gate.py`（$\Delta$ $0/300$、$(M1)$ $0/290$、$(BL)$ $0/233$）。\n**R1870（树 $+$ 弦的 $\Phi$）**：`r1870_tree_chord.py`（路/星全弦枚举与因式；零集）。\n**R1871（路族闭式）**：`r1871_path_formula.py`（$35/35$ 闭式核对 $+$ 四种终端配置因式）。\n**R1872（D-307 圈因式否证）**：因式测试（$9/39$；五个反例因式）。\n**R1873（路的五型闭式）**：$A=B/t=(1+t)^{n-2}-t^{n-2}$、$B'=t^{n-2}$、$E=0$、$D=t^{n-1}$（`PROVED`，$8/8$）。\n**R1874（路族 $(BL)$ 闭式证明）**：引理 1/2 $+$ 代数；门 $240/240$；R1871-A 升级 `PROVED`。\n**R1875（路族 $(0,1,2)$）**：`r1875_path_012.py`（$45/45$ 闭式 $+$ $165/165$ 零）。\n**R1876（$(0,1,2)$ 族 $i\ge3$ 的零定理）**：两图因子化 $+$ 相消；门 $83/83$。\n**R1877（成比例分裂）**：`r1877_proportional.py`（$9/143$ 成比例、$9/9$ 恒等式；$(0,1,2)$ 族 $0/34$）。\n**R1878（$n=5$ 穷举）**：`r1878_census5.py`（$3584$ 例零违例、$816$ 零、$2768$ 正）。\n**R1879（$\Phi$ 割点乘性）**：核 $+$ 六种尾的精确因式；归约到 2-连通核；$\Phi(K_4-g)=t(16t^2+13t+3)$。\n**R1880（$2$-连通核表格）**：$n=5$ 全 $2$-连通图 $518$ 例、$59$ 因式、零违例；零 $30$；最小正值 $3t$。\n**R1881（$(BL)$ 对抗审查）**：已证 $6$、硬伤 $5$、升档 $3$；甲路径 $=$ $\Phi$ 的有限不变量。\n**R1882（$\Phi$ 三层粗化）**：$506\to254\to59$；计数塌缩不构成局部性证据。\n**R1883（$\Delta$ 的 $2$-连通表）**：$2380$ 例、$31$ 因式、零违例；路线判决转乙。\n**R1884（D-308）**：$K_4$ 因子判据否证（交叉表 $40/160/280/1900$）。\n**R1885（D-309）**：粗终端不变量不决定 $K_4$ 因子（$21$ 键、$6$ 混合）。\n**R1886（圈族 $(BL)$）**：零集 $i\ge1$；弦 $(0,j)$ 闭式 $t^{j-2}(1+t)^{j-2}(1+2t)E_{n-j}$（$E_k$ 表 $k\le4$）。\n**R1887（$E_k$ 勘误与扩表）**：$k\le7$ 正确表；$E_k$ 含 $Z(C_k)$ 分圆部分；even-law 撤回。\n**R1888（近弧因子律的终端依赖）**：$(0,1,5)$ 终端下律失效（$C_6$、弦 $(0,2)$，不可约 $6$ 次因子）。\n**R1889（承重公式复核）**：五项形 $6/6$、顶壳 $4/4$、树闭式 $11/11$。\n**R1890（$\Delta$ 形态爆炸）**：$n=6$ 采样 $220$ 例、$146$ 种因式（$0.66$）；$146/146$ 含平方因子；有限张表判死。\n**R1891（圈秩 $2$ 穷举）**：$5911$ 图 / $116\,074$ 例 / 零违例；覆盖拼图与下一步（$n=6,m=8$）。\n**R1892（圈秩 $3$、$n=6$ 穷举）**：$6165$ 图 / $123\,300$ 例 / 零违例；session 穷举合计 $245\,856$。\n**R1893（稀疏闭合）**：$n\le6,m\le9$ 穷举全通过；合计 $415\,404$ 例零违例。\n**R1894（$n\le6$ 闭合）**：全部图穷举，$514\,278$ 例零违例。\n**R1895（$\mathrm{Cov}$ 恒等式复核）**：森林测度 vs 四量公式，符号 $t$ 上 $25/25$；推论：系数级 Kahn $k=2$ 在 $n\le6$ 穷举成立。\n**R1896（本段审计）**：$40$ 条、$3483$ 行、三处索引一致；三类结果账本。\n**R1897（队首改写）**：主靶 $=$ 统一代数恒等式；D-303..D-310 八支路判死；两个下一动作。\n**R1898（$n=7$ 平方结构）**：含平方 $60/60$、全平方 $12/60$ ⟹ 主靶改平方和。\n**R1899（$(BL)$ 扩门 $n=8,9$）**：$149$ 例零违例，累计 $1\,019$。\n**R1900（终检）**：$44$ 块齐备；本段 $+436$ 行 / $+90\,536$ B；三处索引一致。\n**R1901（$\Phi$ 的 $u\leftrightarrow w$ 对称）**：`PROVED`，门 $61/61$（$\Delta$ 同批 $40/40$）。\n**R1902（$(BL)$ 在 $2$-连通类）**：$70$ 例零违例、$2$ 例零（$2.9\%$）。\n**R1903（零机制三种）**：$n=8$ 零例不满足四分量比例与成比例；第三种机制未刻画。\n**R1904（具名稠密图收口）**：$190$ 例零违例；Petersen 全 $120$ 三元组。\n**R1905（门账本总表）**：正向 $515\,949$ 例零违例 $+$ 否证 $9$ 组；复核入口。\n**R1906（双线性靶作废）**：$\mathrm{polar}(\delta,c')\succeq-2\Delta(H/g)\iff\Phi\succeq0$，与 $(BL)$ 等价。

**R1907–R1919（孪生族与 VC-3：闭式、两级塌缩与系数级 $(BL)$）**：`type_engine.py`（独立子集枚举引擎，$40/40$ 对 Fraction 暴力）；`vc3_transfer.py`/`vc3_sym.py`/`vc3_closed.py`（5 态转移与 VC-3 $\Delta$ 闭式，$122/122$）；`three_event_mono.py`（D-311：三事件缺陷非单调）；`n7_gate.py`（$n=7$ 2-连通穷举门）；`Kmn_delta.py`（$\mathrm{Bell}(m)$ 参数化，$m\le6$）与 `K4n_verify.py`/`K5n_delta.py`/`K6n_verify.py`；`Kmn_BL.py`（$(BL)$ 闭式，$K_{3,n}$..$K_{6,n}$，$m=5,6$ 由 `K5n_BL.log`/`K6n_BL.log` 留档）；`K4n_BL_verify.py`/`K4n_BL_check.py`/`K5n_BL_verify.py`（引擎对撞）；`Kmn_BL_exact_core.py`/`Kmn_BL_exact.py`/`Kmn_BL_parser.py`（符号闭式与 $\lambda$ 指数律门）；`Kmn_BL_grading.py`（幂零分级逐项消失的否证）；`vc3_BL_general_sym.py`（18 型极点）、`vc3_BL_K3n_sym.py`/`vc3_BL_gate.py`、`vc3_BL_coeff_scan.py`（$3720$ 例系数级扫）、`vc3_BL_crosscheck.py`；`vc3_BL_full_sym.py`（七计数框架与二阶截断）、`vc3_BL_formal.py`（形式核心，$23/24$ 型）、`vc3_BL_small_window.py`（小计数角 $6144$ 例）、`vc3_BL_grid7.py`；`twin_mono_vc3.py`/`twin_lemma_lp.py`（孪生单调边界）；`vc4_lumping.py`（R1916 投影非集总 no-go）；`n7_square_census.py`（R1915 平方形态普查）。落盘 `decycling_results/`：`n7_gate_m78.json`、`n7_gate_m9.json`、`vc4_lumping.json`、`bl_twin_family.json`、`vc3_BL_full_sym.json`、`vc3_BL_formal.json`、`vc3_BL_small_window.json`、`vc3_BL_grid7.json`。

**R1920–R1927（孪生扩展与 VC-4）**：`Kmn_BL_exact_core.py`/`Kmn_BL_exact.py`/`Kmn_BL_parser.py`（$K_{m,n}$ 闭式对撞与指数律）、`Kmn_BL_grading.py`（幂零分级逐项消失否证）、`vc3_BL_formal.py`（形式核心 $23/24$ 型）、`vc3_BL_small_window.py`（小计数角 $6144$ 例）、`vc3_BL_grid7.py`、`vc3_BL_crosscheck.py`；`twin_mono_vc3.py`/`twin_lemma_lp.py`；`vc4_lumping.py`；`n7_square_census.py`；孪生核与 VC-4：`logs/twin_core_sym3.log`、`logs/twin_core_small.log`、`logs/twin_core_nonvc3.log`、`logs/twin_core_gate.log`、`logs/twin_phi_quad.log`、`logs/twin_phi_ident.log`、`logs/vc4_T_sym.log`、`logs/vc4_T_gate.log`、`logs/vc4_T_engine.log`、`logs/vc4_T_BL.log`、`logs/vc4_T_BL_n4.log`、`logs/vc4_T_BL_sym.log`、`logs/vc4_T_BL_ident.log`。落盘 `decycling_results/`：`vc3_BL_formal.json`、`vc3_BL_small_window.json`、`vc3_BL_grid7.json`、`vc3_BL_full_sym.json`、`bl_twin_family.json`。

**R1928–R1938（孪生扩展、$\Phi$–$\Delta$ 恒等式与终域星形加点引理）**：`mono_check.py`（权威 `type_engine.delta_poly` 复核：终域星形差式 $150/150$、随机加点单调 $600/600$、路径与圈全终端邻域 $2016/2016$）；`vertex_mono_fast.py`（草稿版；其本地重推 $\Delta$ 口径已由 `mono_check.py` 取代，勿再使用）；`_doc_update_r1938.py`（R1938-A 与 §11.6 审稿结论的原子写入）。

**R1939–R1940（VC-3 的 $\Delta\succeq0$ 与 $(BL)$ 无条件闭合）**：`vc3_delta_proof.py`（传输积 $19/19$、随机计数 $\Delta\succeq0$ $300/300$、$15$ 态 LP no-go）；`vc3_bl_proof.py`（单因子边差门 $149/149$、VC-3 $(BL)$ 系数级门 $149/149$）。

**R1941（链式复合不塌缩：no-go）**：`chain_collapse_test.py`（正确扩展算子 $E^{(3)}_S$ 的对撞：$2$-链塌缩仅在 $15/64$ 成立；反例图 $\Delta=t(1{+}t)(1{+}4t{+}5t^2)^2$ 与塌缩预测相差 $-4t^4(1{+}t)(t^3{+}5t^2{+}4t{+}1)$）。

**R1942–R1943（审计与叶剥离）**：`vc3_bl_engine_gate.py`（VC-3 $(BL)$ 的直接引擎门 $98/98$）；`chain_collapse_test.py`（$2$-链塌缩仅在 $15/64$ 成立的复核，正确扩展算子 $E^{(3)}_S$）；`leaf_core_class.py`（叶剥离律 $200/200$、VC-3 核 $+$ 树 $197/197$）。

**R1944（VC-3 多重图闭环）**：`vc3_multi.py`（乘数版星形引理：顶点差式 $4/4$、边差式 $8/8$ 符号核验；随机 VC-3 多重图 $\Delta\succeq0$ $230/230$、$(BL)$ $230/230$；三顶点重数基例 $63/63$）。

**R1945（块级闭包）**：`vc3_block_tree.py`（VC-3 核 $+$ 非终端割点挂链的图在核边上的 $(BL)$ $300/300$；对照含终端挂点 $224/224$ 不入链）。

**R1946（VC-4 四投影）**：`vc4_proj_lp.py`（四投影 $\Delta\succeq0$ 观测 $282\times4$ 零违例；四投影生成元 LP 仅单点邻接可行、6 个多邻接全部不可行）。

**R1946 补充（合并生成元）**：`vc4_merge_lp.py`（四投影 $+$ 三个“$z$ 并入 $u/v/w$”的合并投影为生成元、$\alpha\ge0$：仅空集与单点邻接对四投影同时可行；$T$-族外侧点 $S=\{u,w,z\}$ 四投影全不可行）。

**R1947（族谱归并）**：`vc3_subsumption.py`（VC-3 核 $+3$–$6$ 个全邻域孪生点：$\Delta\succeq0$ $145/145$、$(BL)$ $145/145$；孪生族并入 VC-3 的门）。

**R1948（$\Phi$ 加点单调性 PROVED）**：`vc3_phi_mono.py`（VC-3 上 $\Phi(H{+}v,g)=(1{+}Kt)^2\Phi(H,g)+[R(H)-R(H-g)+t^2R(H/g)]/t$ 恒等式与单调性各 $150/150$；$R=\alpha A^2+\beta AE$）。

**R1949（向上封闭与 VC-4 归约）**：`phi_upward.py`（任意 $H$（含非终端边）上 $\Phi$ 向上封闭恒等式与单调性各 $247/247$；$z$-枢纽归约门 $\Phi(G)\succeq\Phi(G{-}Y_1)$ $48/48$）。

**R1950（z-枢纽锥结构）**：`cone_classes.py`（混 twin 类锥：$\Delta\succeq0$ $118/118$、$(BL)$ $118/118$；$K_{4,n}$ 与 R1910-A 逐项一致）。

**R1951（混类锥标度律判否）**：`cone_two_class_scaling.py`（$(T_1,T_2)=(\{u,v,w\},\{u\})$、$t=2$ 网格比值 $4,1196/135,2108/135,190600/6561,\dots$ 非整；$\lambda^{2n}$ 朴素推广无解）。

**R1952（勘误）**：`cone_tilt_z.py`（锥的倾斜因子化：总量 $Z$ $4/4$ 逐系数相等，逐型 $4/4$ 失配；正确形态须计经 $z$ 的 join）。

**R1953（锥的正确逐型转移）**：`cone_typed_transfer.py`（辐条标记森林 $+$ 末端 $z$-join 的 $22$ 态转移，对引擎逐型 $80/80$；补正 R1950-A/R1952-A）。

**R1954（锥的删–缩递推）**：`cone_dc_pairs.py`（(i) $c(G-e)=M_T c(\mathrm{cone}{-}y)$ $167/167$；(ii) $c(G/e)\ne$ 锥（平行准边）$0/167$ 预期失败；(iii) $B(c(G{-}e),c(G/e))\succeq0$ $167/167$）。

**R1955（审计$+$跨度 no-go）**：`cone_span.py`（$z\in S$ 的锥矩阵自 $e(K_4)$ 出发：长 $1$ 跨度 $8$、长 $2$ 满 $15$）。

**R1956（多重边锥类）**：`multicone_delta.py`（准边重数 $0$–$2$ 的多重边锥 $\Delta\succeq0$ $148/148$；标记转移的乘数推广；删–缩在类内闭合）。

**R1957（$B$ 门$+$汇合归约）**：`multicone_B.py`（多重边锥对 $B\succeq0$ $86/86$；与 `cone_dc_pairs.py` 的 $167/167$ 合计 $253/253$）。

**R1958（缩边终端 labeling 引理与锥类 (BL) 修正门）**：`cone_BL_correct_labels.py`（缩边须用像三元组 (u*,v,w)；重标号探针的 12/200 边 B<0、3/200 边 Φ<0 全为假警报，实例伪值 t^10 系数 −22；修正后简单锥 1728/1728 边、多重边锥 1130/1130 边 Φ⪰0，删–缩与三图恒等式各自同数；附 `cone_edges_B.py`/`cone_edges_compensation.py` 两处重标号探针作对照）。

**R1959（第二壳电学表达式）**：`second_shell_electrical.py`（$\Delta_{ef}=R_{ef}$ 两式与五型引擎逐位 $28/28$；$H_0=\tau^2u_e(f)^2$；$H_1=A[Q(G-e)+Q(G-f)]-B[Q(G)+Q(G-e-f)]$ 有理精确 $28/28$；RSW 公式 $Q=(1/4)\sum r^2+(3/4)\sum(r(x,o)-r(y,o))^2$ 在每个出现图上逐个相等；附 $\Delta Q<0$ $246/249$ 与比值 $H_0(Q_e+Q_f)/(B|\Delta Q|)$ 的最小 $1.9157$、中位 $3.24$（$4484$ 个 $2$-连通相邻对））。

**R1960（第二壳穷举窗与 $K_4$ 极值）**：`h1_ratio_fast.py`（电学快算 $K_4$–$K_{12}$、$K_{a,b}$、$C_n$、轮图、稠密随机共 $3298$ 例：$H_1\ge0$ 零违例，比值最小 $40/21$ 仅 $K_4$、中位约 $3.2$、最大 $122.7$）；`second_shell_electrical.py` 附精确有理核（$n=5$ 全部 $603$ 连通图 $3660$ 相邻对，$H_1\ge0$、最小 $3$；$K_4$ 的 $\Delta=[0,1,8,19,16]$、$H_1=19$、比值 $40/21$）。

**R1961（第二壳对任意边对；不相交退化类的平方和闭合）**：`second_shell_electrical.py` 扩展核（$K_4,K_5,K_6$ 对边与 $K_{3,3}$ 三类：$H_1=A[Q_e+Q_f]-B[Q_G+Q_{ef}]$ 逐位 $6/6$；退化 $u_e(f)=0$ 的 Lemma 4.7 平方和归一化门 $K_4=4$、$K_5=100$、$K_6=5184$ 与 5 个随机退化对 $5/5$；$K_n$ 对边闭式 $H_0=0$、$H_1=4\tau\tau_d/(n^2(n-2)^2)$，$n=4..8$ 值 $4,100,5184,470596,67108864$）。

**R1962（$Q$ 删边符号二分）**：相邻对 $n=5$ 穷举 $3660/3660$ 为次模（$\Delta Q<0$）；不相交对 $390$ 例（$n=5..8$，$m\le11$）$\Delta\succeq_{\rm coeff}0$、$H_1\ge0$、$H_1$ 的 $Q$-式恒等式零违例；超模侧自动强，比值门只在次模侧（R1960-A）。

**R1963（40/21 门大样本与单调性 no-go）**：`h1_ratio_fast.py`（随机 $n=5..12$、完全多部 $12$ 族、循环/正则 $15$ 族共 $65\,788$ 个相邻对：min $864/451$、无低于 $40/21$；固定 $(e,f)$ 加边 $300$ 次升 $68$/降 $122$、加点 $200$ 次升 $119$/降 $13$ ⟹ 单调性归约不通）。

**R1964（$\Delta$ 门扩到 $n=7$ 稠密档与 $n=8$ 中稠密档）**：`type_engine.delta_poly`（$n=7,m=10$–$12$；$n=8,m=12$–$14$；随机 $2$-连通与随机相邻终端对）共 $4366$ 例，$\Delta\succeq_{\rm coeff}0$ 零违例、五型双式零失配。

**R1965（$(BL)$ 逐壳分解）**：`phi_shells.py`（五项形 $\Phi$；$[t^{2n-4-k}](t\Phi)=H_k(H)-H_k(H-g)+H_k(H/g)$ 逐壳 $36/36$；$k=0,1,2$ 三壳样本内全 $\ge0$；顶壳=R1857-A、第二壳电学显式、$\ge3$ 壳需 $\tau_3$）；`phi_convention.py`（五项形=polar5 在 numpy 输入下；list 输入触发 $2*E$ 列表重复，D-312）。

**R1966（$(BL)$ 前四壳带号门）**：`phi_shells.py` 扩展扫描（$n=5..9$、$m\le13$、$1727$ 个 $(H,g)$）：$S_0,S_1,S_2,S_3$ 全 $\ge0$ 零违例，$83$ 例 $\Phi\equiv0$，其余 $1644$ 例四壳全严格正；$(BL)_k$ 谱系：$(BL)_0$ 已证（R1857-A）、$(BL)_1$ 电学显式、$(BL)_{k\ge2}$ 需 $\tau_{k+1}$。

**R1967（$K_n$ 前四壳值 + 一次闭式证伪）**：`phi_shells.py`/`phi_convention.py` 得 $K_4[16,13,3,0]$、$K_5[500,495,204,40]$、$K_6[31104,33264,16272,4593]$；`h1_closed_probe.py` 证伪 $H_1=\tau^2[-f/2+2u^2(Q_G+Q_{ef})]$（$1830/1842$ 失败）。

**R1968（多重图双门）**：`multigraph_gate.py`（$n=4..7$、边重数 $1$–$3$、$m\le12$：$\Delta\succeq_{\rm coeff}0$ $658/0$（相邻非平行终端对）、$(BL)$ 前四壳 $380/0$）。

**R1969（$\Delta$ 对抗搜索）**：`delta_adversarial.py`（$3$-连通 $n=7..9$ 爬山，目标=相邻终端对 $\Delta$ 的最小系数；全局最小 $0$、无负系数；方法学注记：该目标奖励退化对，故为对抗性证据而非证明）。

**R1970（H_1 加边近单调 no-go + (BL)_1 收缩主导）**：`s1_ratio_probe.py` 与前一探针（$H_1$ 加边 $2/208$ 微降、量级 $10^{-14}$；收缩侧 $266/266$ 满足 $H_1(H)\ge H_1(H-g^{-})$ 即 $S_1\ge H_1(H/g)$）。

**R1970 勘误（$H_1$ 加边单调）**：`h1_mono_engine.py`（权威引擎 $[t^{2n-5}]\Delta$；$367/367$ 无下降；撤回 float 假反例）＋推论 $(BL)_1\Leftarrow[H_1$ 加边单调$]+[H_1\ge0]$。

**R1971（$H_1$ 加边单调对抗门）**：`h1_mono_adversarial.py`（$n=6,7$ 爬山、目标 $H_1(H+g)-H_1(H)$ 的最小值；全局最小 $0$、无负值；等号例存在）。

**R1972（R1958–R1971 弧审计）**：14 块齐备、§0.0 指 R1971-A、README 索引齐全、勘误状态核对（“2/208”仅存于勘误块）、门累计约 $7.3\times10^4$ 例；文档 2156→2162 行。

**R1973（(BL) 前四壳门扩到 n=8–10）**：`phi_shells.py` 扩展（$n=8$–$10$、$m\le14$；$393/0$；累计 $2120$ 例）。

**R1974（逐壳加边单调 SM）**：四壳（$k=0..3$）加边单调 $4\times265$ 零下降（引擎）；SM + 各壳非负 ⟹ $(BL)$。

**R1975（顶壳整数化 + 无终端端点 H_0 单调性；PROVED）**：$H_0=\frac14N^2$、$N$ 删–缩、$S_0=\frac12N(X{+}g)N(X/g)$；门 $37$ 例全等 + $120$ 例 $N$ 单调。

**R1976（$H_1$ 交叉项分解）**：$H_1(X{+}g)=H_1(X)+B_c+H_1(X/g)$，$B_c\ge0$ 门 $177/177$；$B_c\ge0+$H1-DOM ⟹ $(BL)_1$；对照 $H_0$ 线性无交叉项。

**R1979（三项关系 T3 与 τ 的精确差）**：`b_c_structure.py` 追加运行（T3 = Br(a;bc)+Br(b;ac)−Br(c;ab)⪰0，相邻二边+无环第三边：稀疏随机 656/656、稠密穷举 K₅ 110/110、K₆ 420/420、K₆−e 336/336，共 866/866；无邻接 13/503 反例 ⟹ 相邻性本质；恒等式 T3 = τ + 2tΔ_{a,b}(Y/c) 门 250/250，故 T3 门只是 τ⪰0 的相容读数；τ 的跨图读数 τ/(Z_XZ_{X/g}) = t⁻²[P_X(e)P_{X/g}(f′)+P_X(f)P_{X/g}(e′)−P_X(e∧f)−P_{X/g}(e′∧f′)]）。

**R1991（圈×路 Plücker 恒等式 + θ 跨路径闭式；三路径型判否）**：Z_{C_{b+c}}R_{b−j,c} − R_{b,c}Z_{C_{b−j+c}} = t^{b−j}(1+t)^{b−j}Z_{C_j}Z_{C_c}²（140/140；证明用 w=(1+t)/t 代入），是 R1989/R1990 非负性的统一来源；θ 跨路径对（e∈P₁、f∈P₂）：g∈P₁ 或 P₂ 时 Φ = t^{a+b−3}(1+t)^{a+b−3}(1+2t)Z_{C_c}²（128/128）⟹ (BL) 成立；三路径型（e,f,g 分居三路径）朴素代入 64/64 失败，仍只有 R1986-A 族门。

**R1989（2-和森林公式 + θ 族甲切片 (BL) 的证明；PROVED）**：2-和公式 Z_G=Z₁Z₂−R₁ˢᵗR₂ˢᵗ（Rˢᵗ = 含 s–t 路的森林多项式），由此重证 θ 的 Z 容斥式；甲切片收缩后 Z_S=(1+t)^{a−s}Z_C−t^{a−s}Rᶜˢᵗ，代入纯-H 括号得 Φ=t^{a−3}(1+t)^{a−3}(1+2t)Z_{C_{b+c}}Rˢᵗ_C，其中 Rˢᵗ_C=t^b(1+t)^c+t^c(1+t)^b−2t^{b+c}⪰0（逐系数证明）⟹ (BL) 对一切 a≥3、g 在对路径的 Θ(a,b,c) 成立；门 a,b,c∈[3,6] 共 64/64 闭式精确。

**R1988（θ 族甲切片：Φ 整除旁观圈的 Z）**：e,f 在 Θ(a,b,c) 的 P₁ 上且 g 也在 P₁ 时，Φ = Q·Z_{C_{b+c}}，商 Q∈ℕ[t]：a,b,c∈[2,5]、a≥3 共 48 例整除 48/48、商系数全非负 48/48（商例已列：Q=2t⁴(1+t)(1+2t)Z_{C₃} 等）；g 在 P₂/P₃ 时 0/64 不整除。读法：旁观圈（不含对的那条圈）整体因子化，与 R1980-A 割边、R1984-A 异块同族。

**R1987（R1981/R1984/R1985 的独立引擎复核；审计）**：三条承重恒等式全部改在权威引擎 `delta_poly` + `contract_full` 上重算（与收缩式加自建并查集标号不同路径）：Φ=纯-H 括号 177/177、割点跨块分解 144/144、圈 Δ=[t(1+t)]^{ℓ−2}（ℓ=3..10）8/8，零失配；唯一未闭合约定缺口仍是 D-313（`five_term`）。

**R1986（θ 族：Z 容斥闭式 + 族穷举门 + 位置无关性）**：Z_Θ(a,b,c) = (1+t)^{a+b+c} − t^{a+b}(1+t)^c − t^{a+c}(1+t)^b − t^{b+c}(1+t)^a + 2t^{a+b+c}（容斥，125/125 精确，a,b,c≤5）；Θ(a,b,c) a,b,c∈[2,4] 全部相邻对与合法 g 穷举 2322/2322 零违例（首个非圈 2-连通族门）；固定 e,f 后 Φ 只依赖 g 所在路径（Θ(4,3,3)/Θ(3,4,3) 逐路径单值；含 K_{2,3} 闭式 t(1+2t)(12t³+14t²+7t+1)）；一般 Θ 闭式仍开（符号推导指数记账误差待修）。

**R1985（圈上 Δ 的精确幂 + 仙人掌族 (BL) 完整证明；PROVED）**：圈 C_ℓ 相邻对 Δ_ef = [t(1+t)]^{ℓ−2}（ℓ=3..8 精确；ℓ≥4 由 Z=(1+t)^ℓ−t^ℓ 直接代入，ℓ=3 特判 Z_ef=1）；仙人掌族按 g 与 (e,f) 同块（R1878-A + R1983-A）还是异块（R1984-A + 本条圈 Δ）两类分别闭合 ⟹ (BL) 对整个仙人掌族成立（比 R1771-A 的 Δ 块乘性更强一档）；门：仙人掌 250/250、哑铃三型闭式相符。

**R1984（割点跨块分解与哑铃族闭环；PROVED）**：`b_c_structure.py` 追加运行（割点 v 把 e,f 与 g 分到两侧块时 Φ(H,g)=2Z(H₂)Z_{H₂/g}Δ_{ef}(H₁)，门 288/288，两行因式分解；跨块 (BL) ⟺ 块内 Kahn；合并 R1878-A 得割点两侧归约；哑铃族 D(3,3)/D(3,4)/D(4,4) 三位置型闭式相符 ⟹ (BL) 对一切哑铃图成立）。

**R1983（单圈族 (BL) 全程闭式；PROVED）**：`b_c_structure.py` 追加运行（H 单圈、圈长 ℓ：e,f 同为圈边且 g 树边时 Φ=2t^{ℓ−2}(1+t)^{2n−3−ℓ}，g 圈边（ℓ≥4）时 Φ=t^{ℓ−3}(1+t)^{2n−3−ℓ}(1+2t)，其余型 Φ≡0；随机单圈图 286/286 与闭式逐位相等；仙人掌族门 250/250 ⟹ (BL) 在单圈/仙人掌族无条件）。

**R1982（Φ 的三事件概率形与森林恒零）**：`b_c_structure.py` 追加运行（Φ/Z² = t⁻³[P(e)P(f∧g)+P(f)P(e∧g)−P(g)P(e∧f)−P(e∧f∧g)]，即 (BL) 的三事件形；森林上 Φ≡0，随机树 200/200；n=9–10 对抗门 307/307，累计 Φ/T3 门 2193 例零违例；i.i.d. 反例 p=q=0.1,r=0.5 ⟹ 非一般概率不等式）。

**R1981（Φ 的纯 H 三项括号；PROVED）**：`b_c_structure.py` 追加运行（Φ(H,g) = Z_{H/e}Z_{H/fg}+Z_{H/f}Z_{H/eg}−Z_{H/g}Z_{H/ef}−Z_HZ_{H/efg}，门 364/364；故 (BL) ⟺ 该纯 H 括号 ⪰0；five_term 须配 contract_full 标号，D-313）。

**R1980（割边 g 的 (BL) 闭式；PROVED）**：`b_c_structure.py` 追加运行（X 不连通、g 连接含终端分量 C₁ 与 C₂：Δ_{ef}(X+xg)=(1+xt)²Δ_{ef}(X)，门 177/177；推论 τ=2Δ(X)、S_k=2(H_k+H_{k+1})、Δ(X)=Z(C₂)²Δ(C₁) ⟹ (BL) 归约到较小分量）。

**R1978（(1,2)-集负相关 SNC 与三项分解；R1977-A 勘误）**：`b_c_structure.py` 追加运行（$E_1,E_2,E_3\succeq0$ 于 $(BL)$ 定义域 $475/475$、$397/397$、$330/330$；恒等式 $\tau=E_1+E_2-E_3$ 精确 $330/330$；$\mathrm{SNC}_{12}$ 无环三边 $1018/1018$ 零违例、三角形样本 $79/79$ 失败为收缩约定伪影；R1977-A 的 $D_1$ 判否 $24/342$ 系 $g=uw$ 退化样本）。

**R1977（壳的双变量二次结构与 $\tau$ 混合行列式）**：`b_c_structure.py`（$\Delta_{ef}(X{+}xg)=\Delta_{ef}(X)+xt\tau+x^2t^2\Delta_{ef}(X/g)$，$x=0,1,2,3$ 精确整数门 $117/117$；$(BL)\iff\partial_x\Delta|_{x=1}\succeq0$，$S_k=C_k+2H_k(X/g)$；$C_0=\frac12N(X)N(X/g)$ 门 $90/90$；$\tau\succeq0$ 门 $253/253$，值级 $t\in\{\frac13,1,2,\frac52,4\}$；$D_1/D_2$ 各自非负判否 $24/342$、$81/342$；$B_c\ge0$ 于 $(BL)$ 定义域 $328/0/36$，合前批 $677$ 例零负）。

**R1992（theta 族三路径闭式与全 theta 族闭合；2-和分离因子化；边界不等式导数读数）**：`theta3_1992.py`（三路径切片 Phi=2[t(1+t)]^{a+b-2}Z_{c-1}Z_c，a,b,c in [2,4] 全位置 729/729 逐位精确；`theta3_sweep_1992.py` a,b,c in [2,6] 首位 125/125）；`twosum_split_1992.py`（2-和分离两恒等式各 38/38）；`boundary_1992.py`（一阶 D1=Z_0 R_e - Z_e R_0 系数级 643/643 零违例；二阶 D2 系数级 1630/1635，5 例域外反例）；`boundary2_1992.py`（D2 关联域 ss 181/181、st 456/456、ts 456/456、sfree 615/615 零违例）；`conv_audit_1992.py`/`conv_audit2_1992.py`（Delta 三口径互核；D-314：shift 负位移 no-op，探针返回 t Phi）。

**R1993（路径侧 2-和定理：任意第二侧的 (BL) 乘积闭式）**：`path_side_1992.py`（G=P_a glue G2 at {s,t}，e,f=P_a 相邻边；g 在路径：Phi=(1+2t)[t(1+t)]^{a-3}Z2 R2；g 在 G2：Phi=t^{a-2}(1+t)^{a-2}(Z2 R_{2,g}+R2 Z_{2,g})；均位置无关；随机非圈 G2、a in [3,7]：(i) 1216/1216、(ii) 1114/1114 逐位精确；`brackets_ABC_1992.py`/`brackets_ABC2_1992.py`（A=Phi_{G1} 系数级非负 13841/13841；B、C 无定号）；`ear_extension_1992.py`（无标记 2-和延拓 135/135 零违例、无证明）。

**R1994（割点跨块相邻对 Phi=0；割点归约完备化）**：`cutvertex_straddle_1992.py`（e,f 在割点 v 的不同块内：Delta=0、Phi=0，815/815 恒零；推论：BL 全图 <= BL 全 2-连通）。
**R1995（无标记 2-和延拓定理）**：`extension_identity_1992.py`（Phi_G = w^2 A + r w (2A-B) + r^2 (A-B+C)，w=Z-R；恒等式 540/540；三系数各 540/540）；`wbracket_1992.py`（w-括号 276/276）；`decomp_1992.py`（2A-B 269/269）；`mechanism_1992.py`（rC-zB 684/1338 失败，排除该机制）；`unmarked_adv_1992.py`（C 负侧延拓 380/380 零负）、`ear_extension_1992.py`（135/135）。
**R1996（(BL+) 与 2-和传递性）**：`blplus_1992.py`（Phi_{G+lambda st} = w^2 A1(lam)+ r w A1'(lam)+ (r^2/2) A1''(lam)，lambda=t 恒等式 120/120）。
**R1997（(BL+) 素块基例）**：`blplus_base_1992.py`（K4 432、K5 480、K3,3 480、Petersen 200、W5 640、Q3 320，三系数全零违例）。
`blplus_random3conn_1992.py`（R1997 补充：随机 3-连通 $n=7$–$9$ 的 25 图 1125 三元组，三系数零违例）、`blplus_exhaustive_1992.py`（$n=4,5$ 全部 2-连通图 $(BL^+)$ 穷举）、圈 $C_4$–$C_9$ 全部三元组 $9810/9810$（内联脚本，见会话记录）。

**R1998（(e;fg) 分裂的 lambda-稳定性）**：`efg_lambda_1992.py` 前身内联脚本（Phi_{G+lambda st} ≡ D1*D2，lambda=t 门 36/36；两处 lambda 修正项相消）。
**R1999（(ef;g) 分裂的三组 lambda-系数）**：`efg_lambda_1992.py`（三组各 117/117 零违例）。
**R2000（no-go：矩阵森林定理只给有根森林；D-315）**：`kn_family_1992.py`（商矩阵公式 det 给 1+18t+105t^2+200t^3，真 Z(K5/e)=1+9t+33t^2+50t^3；K_n 决定性路线判死）。
**R2001（K7 的 (BL+) 门，后台）**：`k7_gate_1992.py`（e=(0,1), f=(1,2), g=(3,4)，A/2A-B/A-B+C 暴力核验）。
`propagation_1992.py`（R2003：K4/K5/K33 基座经无标记 2-和延拓后 (BL+) 三系数 60/60 零违例）、`k7_batch_1992.py`（R2003：K7 五种 g 形态 × 三端子对，13/13 全过）、`hunt`/`hessian_1992.py`（R2002：(SUP) 权二重导数非负 180/180，含 ±1 权重精确提取与引擎自检）、`sup_named_1992.py`（R2004：(SUP) 于 K5/K6/K33/Petersen/W5 共 34/34）。

**R2005（(SUP_3) 与 (TP^d)）**：`sup3_1992.py`（三阶权混合导 47/47 系数级非负；森林上一切阶 PROVED）、`tp_3conn_1992.py`（随机 3-连通 $n=7$–$9$ 的 $k=2,3$ 各 48/48）、`named3_1992.py`（K4/K5/K33/Petersen/W5 的 $k=3$ 混合导）。
**R2009（顶点分裂删缩恒等式；朴素分裂归纳判否）**：`split_decomp_1992.py`（split 恒等式 + 反例 56/106）。
**R2012（MTP：多元全正性主猜想；塌缩定理；槽位双射）**：`mtp_2012.py`（多元 Δ 引擎：收缩形式 + 森林枚举 + 字典多项式；与五型引擎 $t$-特化逐位一致 68/68）、`mtp_gate_2012.py`（槽位双射逐步精确；MTP 门 K4 12、W5 25、K33 18、K5 30 全零违例）、`vertex_elim_2012.py`（顶点消去同/异分量恒等式 300/300）。
**R2013（三顶点多重图闭式 R+R^2；深情形分解；D-317）**：`deepcase_2013.py`（深情形单边交换候选的失效计数与碰撞；Map A 全非深对零失效）。
**R2014（端口和分解；端口不等式 (i)；D-318）**：`port_2014.py`（同/异分量端口和 S,E,D1,Du,Dw,Duw；分解恒等式；DuDw>=D1Duw 192/192；两项分裂判否）。
**R2015（度二闭式 Delta = Z(G-v) R^{uw}(G-v)；MTP 第三族）**：内联引擎脚本（37/37 逐单项：C4–C7、K4+度二点两种接法、随机 n=6,7）。
**R2016（MTP 多图门与 n=8 门；D-319）**：内联门（多重图 620 对、n=8 m=11 6 对零违例）；`kronecker_2016.py`（Kronecker 位压缩精确门的尝试，大整数版本仅供小 m 使用）。

## R2034–R2065 脚本（MTP 三顶点形与本原口归约）

- `finiten/mtp_2012.py`：多元 Δ 引擎（森林枚举、收缩、字典多项式）。
- `finiten/factor_2034.py` / `factor_2034b.py`：四分解 Δ=b_e b_f−a c；不相邻对反例；拟阵级 F7 判否。
- `finiten/conn_2035.py` / `conn3b_2037.py`：连接形恒等式与 3-连通门。
- `finiten/pairsplit_2035.py` / `part3_2036.py` / `block3_2036.py` / `domain_2036.py`：逐单项瓶颈、分拆恒等式、块因子化。
- `finiten/cross_2039.py` / `edge2_2040.py` / `edgeelim_2037.py`：边消去恒等式（含 x_g 因子）与 CROSS0。
- `finiten/core_2041.py` / `fac_2044.py` / `suff_2038.py` / `lc2_2038.py`：剥叶、平方因子定理、加强判否。
- `finiten/phi3_2048.py` / `phibz2_2047.py` / `phifac_2049.py` / `mono_2057.py`：Φ 形态、B·Z 分解、不可约普查、单调性。
- `finiten/xbblock2_2052.py` / `cyc_2054.py` / `xb_2043.py`：1-和 XB 恒等式、圈族闭式、XB 数值门。
- `finiten/deg2_2056.py`：度二闭式误用判否（D-338）。
- `finiten/_doc_update_r20*.py`：原子化文档更新脚本（备份 + 定点统计 + 完整性断言）。
- `inj_2069.py` — R2069：$T$ 两森林注入形的第一版探针（坏对→好对单边转移；判否 $ab\succeq n_1e$ 的机检数据）。
- `swap_2070.py` — R2069：加基交换 $(F-e'+e,G-e+e')$ 的移动族与逐边重集 Hall 匹配检验。
- `rep_2071.py` — R2069：Steiner 臂重分配移动 $(F\cup A_u,G-A_u)$ 与完整移动族的覆盖/匹配门（8 具名图 + 18 随机例）。
- `_doc_update_r2069.py` — R2069 文档原子写入（含 §0.0 重复段折叠与自指统计定点）。
- `finiten/inj_2069.py` / `swap_2070.py` / `rep_2071.py`：$T$ 两森林注入形（坏对→好对移动族、基交换、Steiner 臂重分配、Hall 匹配门）。
- `finiten/arm_2076.py`：臂映射 $
ho$ 的总定义率/碰撞数/紧桶双射（圈族 $C_4$--$C_9$ 零碰撞）。
- `finiten/tgate_2072.py`：$T\succeq0$ 的边重集符号扫描（$n=7$--$9$、含 $3$-连通；$22$ 例 $1\,222\,549$ 单项零负）。
- `finiten/_doc_update_r2069.py` … `_doc_update_r2075.py`：R2069--R2075 原子写入（备份 + 重复段折叠 + 自指统计定点）。
- `finiten/hall3c.py` / `finiten/w2.py`：Hall 门（含 $3$-连通图）与宽度 $2$ 集合搬移的修复测试（R2082--R2084）。
- `finiten/_doc_update_r2081.py` … `_doc_update_r2086.py`：R2081--R2086 原子写入。
- `finiten/strict.py` / `strict_hall.py`：$T$ 的**正确类对口径**（$\mathrm{GOOD}=\{(vw,uv),(uv,uw),(vw,uw),(1,uw)\}$）与在该口径下的 Hall 门。
- `finiten/pathmove.py` / `caseC.py` / `compterm.py` / `unif.py` / `q3run.py` / `w2.py`：端边与路径转移、情形 C 解剖、均匀搬移结构、$Q_3$ 与宽度 $2$ 的门（均需以 `strict.py` 口径重跑）。
- `cert/r2290_*.py` — R2281：自由五计数环 Farkas no-go、多元/均匀口径分离、$K_4$ 首张全权 Wagner 证书、受限锥精确有理 Farkas 不可行、Newton 中点 witness（脚本与同名 JSON 均在 `research/cert/`）。
- `cert/r2290_subdivision_cert.py` / `r2290_transport_general.py` — R2281-E：串联链有效边权 transport 恒等式与非 SP 无穷族显式证书；`cert/r2290_trinomial.py` — R2281-D：$\le3$ 项平方锥的精确 Farkas 不可行。
- `cert/r2290_2sum_gate.py` / `r2290_2sum_transport.py` — R2281-F：一般 2-点割有效边权 transport 与证书迁移（$4/4$ 实例）；`cert/r2290_fourterm.py` — R2281-D：四项平方锥精确 Farkas。
- `cert/r2300_*.py` — R2300：全协方差分层诊断、2026 一手文献迁移复核、$(L)$ 熵/散度恒等式、Wagner 原始坐标的 Ising 符号求解与 sympy 独立验证（脚本与同名 JSON 在 `research/cert/`）。
- `cert/r2301_*.py` — R2301：$Q_3$ 障碍边对的 Kahn 值级门、rank-2 分组 no-go、弱 Wagner 对角占优 Gram LP 与一般实系数分组平方残差、靶心纠正（脚本与同名 JSON 在 `research/cert/`）。
- `cert/r2301_cov_identity.py` — R2301-A(v)：平均版 Kahn 的三矩恒等式 $\sum_{e\ne f}Q_{ef}=A^2(\sum_e\mathrm{Var}(X_e)-\operatorname{Var}(m))$ 与 G4 精确对撞。
- `cert/r2301_cactus_v2.py` / `r2301_turan_closed.py` — R2301-A(vi)：全 $L$ Turán 型显号证书 $L(L-1)t^{L-2}(1+t)^{L-2}$ 与仙人掌族块割树归纳。
- `cert/r2302_theta_turan.py` / `r2302_theta_closed.py` — R2302-A：theta 块一般符号闭式 $S_\theta=(Z')^2-Z''Z-\sum_i\ell_iZ_{G/e}^2$、$31$ 例网格与 $12$ 例 brute 对撞；`reference/` 另存 Liu arXiv:2611.00100v2 一手全文复核笔记。
- `cert/r2302_theta_pairwise.py` / `r2302_theta_induction.py` — R2303-A：theta $19$ 块 $474$ 边对逐对系数零负、平均版 $S_\theta$ 的 $t(1+t)$ 型精确归纳递推候选；`reference/liu_2611.00100_method_note.md` 为 Liu v2 一手全文复核笔记。
- `cert/r2304_theta_symbolic.py` — R2304-A：$Z_\theta=U_1U_2U_3-\sum U_iT_jT_k+2T_1T_2T_3$ 精确相消闭式、$27$ 例归纳余项与 Euler no-go；`reference/cao_2610.36749_method_note.md` 为 Cao 未审稿预印本一手全文复核笔记。
- `cert/r2305_completing_square.py` / `r2305_theta_poly.py` — R2305-A：配方恒等式 $Q=(N_e-\theta A)(N_f-\theta A)-AP_2$ 的符号验证、常数与线性 $\theta$ 系数级 $33$/$27$ 例零命中 no-go、条件化与加权 SOS 修复方向。
- `cert/r2306_schur_cert.py` / `r2306_univariate_rayleigh.py` / `r2306_rayleigh_exhaustive.py` / `r2306_class_identity.py` / `r2306_crossing_bottleneck.py` / `r2306_maximal_pf.py` — R2306-A：Schur LP 证书锥空性、$n=6$ 全简单图 $860\,160$ 对与合计 $924\,749$ 对的均匀权系数级 Rayleigh 精确门、平行边口径修正、五类单负项恒等式与交叉类承重、极大伪森林首矩充分条件否决。
- `cert/r2307_delta_h.py` / `r2307_bicycle_cross.py` — R2307-A：最小去环集的极小自行车分支 FPT 精确枚举、全顶点子集独立引擎 $18/18$ 对撞、$56$ 个 ER 图 $n=12..36$ 的 $\delta_{\rm H}$ 增长率与 2-核不变性 $6/6$；交替区自行车穿跨引理 $36$ 图 $5\,481$ 对 $12\,209$ 顶点零违例。
- `cert/r2308_triple_rate.py` / `r2308_flex.py` / `r2309_flip.py` — R2309-A：最小去环集作为自行车 clutter 最小横截集，$\mathrm{core}/\mathrm{supp}/\tau$ 精确门、$N_K\le2^\tau$ 与 $\delta_{\rm H}\le\tau$ 全例成立、退火率负斜率与 $\tau/n$ 正斜率、$\chi_2\le1$ 的翻转分量否决。
- R2310-A 为纯对象定义轮（无新脚本）：$\mu$-桶 Hall 代数 $\mathcal H_G$、分次 Gram 对应范畴 $\mathcal G_G$、桶级 Parseval–Plücker 恒等式与六个跨族对象源的失效点对照，全文在 `随机图去环数.md` §2.1 末。
- `cert/r2311_syzygy.py` — R2311-A：$\kappa$-对称化无条件恒等式的 sympy 残差 $0$、$\Phi$ 的 $25$ 格表（唯一负格 $(n,e)$ 与 $(e,n)$）、$40$ 精确实例 $163\,586$ 个 $\mu$ 桶上 $\sum\phi\equiv T_{\rm c}$ 与 $\sum\Phi\equiv2\sum\phi$ 逐系数门；对应 R2311-A 的必要性定理与劈裂构造。
- `cert/r2312_projection.py` — R2312-A：$\Phi$ 的精确特征多项式与惯性 $(2,2,1)$、Farkas 权 $w^\top\Phi w>0$ 的负锥否证、$e\to c$ 幂等投影 $P$、一维障碍压缩恒等式与 $24$ 个精确实例的逐系数门；另登记六个新对象源的逐字替换与终端中心紧化复形新定义。
- 编号说明：R2308 的脚本门并入 R2309-A，正文不另设 R2308 台账；`cert/_doc_update_r2308.py` 是未执行的废稿，禁止运行（其锚点已由 `_doc_update_r2309.py` 取代）。小写 `r2308_*` 仅为脚本名，仍属 R2309-A 的门。

### R2362-A / R2363-A / R2364-A 脚本（2026-11-07；恒等式化协议弧与跨模型口径转换弧）

- `r2362/theta_ls_cert.py` — R2362-A(i)(ii)：theta 块 $\mathrm{LS}_\Theta=1-(xy+xz+yz)+2xyz=\det M_\Theta$ 的 $125$ 参数点闭式、六条显号拆分、$2$-和 $\mathrm{LS}=\sigma_1\sigma_2-\rho_1\rho_2$ 与 Farkas 暴露权 $(1,1,-1)$；门 A1–A6 全 PASS，JSON `finiten/r2362_theta_ls_cert.json`。
- `r2362/ls_cert_extended.py` — R2362-A(i)(iv)(v)：$N$ 折并联 $2$-和显号正和 $\prod\delta_i+\sum_i\rho_i\prod_{j\ne i}\delta_j$、率级 $\limsup\frac1n\log\mathrm{LS}\le0$ 与精确误差 $\log(1+N\rho/\delta)/(Nm)$、$\det(A+zB)$ 极化；门 B1–B5 全 PASS，JSON `finiten/r2362_ls_cert_extended.json`。
- `r2362/port_schur_master.py` — R2362-A(i)(iii)：主恒等式 $\mathrm{Port}_G=(1+\sum u_i)/\prod(1+u_i)$、$u_i=\alpha_i/\beta_i$、初形式 $\sum_{\vert S\vert\ge2}\prod u_i\succeq_{\rm coeff}0$、Hessian 等价 $\partial_{ef}\log Z=\partial_{ef}\log\mathrm{LS}$；门 D1–D5 全 PASS，JSON `finiten/r2362_port_schur_master.json`。
- `r2362/spqr_composition_law.py` — R2362-A(iv)：SPQR 的 S 结点 $\mathrm{LS}$ 可乘、P 结点 $\Delta_P\le0$、$x_{\rm ser}=x_1x_2/(1+x_1+x_2)$；门 E1–E4 全 PASS，JSON `finiten/r2363_spqr_composition.json`（文件名沿用 r2363 前缀，内容属 R2362-A）。
- `r2362/toplevel_polarization.py` — R2362-A(vi)：$7$ 个 theta 及并联图的 $N_K,N_{K-1}$ 与极大／最大比，两引擎对撞；判定边分次 $\mathrm{Port}_G$ 不直接极化顶层计数比，JSON `finiten/r2362_toplevel_polarization.json`。
- `r2363/vertex_port_states.py` / `diagnose_f1.py` / `two_graded_sufficient.py` — **未闭合探针，`NO-GO` 留档，不得当证书引用**：F1/F2 判 $5$ 态端口 $\tau=(a,b,\mathrm{conn},rs,rt)$ 不充分，G2/G3 判 $(v,e)$ 双分次端口 $\tau^\ast$ 仍不充分；根因是 $\mathrm{rank}=e-v+1$ 在并联 $2$-和下不可加，须携带完整端口划分分布（R1724-A 的 Bell 型联合分区）；显式见证在 `finiten/r2363_f1_witness.json`。三份 JSON 的 `all_pass=false` 是**预期负结果**，不是脚本故障；G1/G4/G5 与 F3/F4 为正。
- `r2363/theta_sidebond.py` / `fit_theta.py` — R2363-A(i)：1-定向 site–bond 模型 $\tilde Z_G(\lambda)=\sum_A\lambda^{\vert A\vert}M(A)$ 的双引擎重建（DSU 与 networkx MultiGraph，含平行边 64 例），$C_n$ 上 $\tilde Z=\mathrm{tr}(T^n)$ 逐系数零残差；JSON `finiten/r2363_theta_sidebond.json`、`r2363_spectral_fit.json`。
- `r2363/recurrence.py` / `finite_closed_form.py` — R2363-A(ii)(iii)：theta 关于路径长的三阶特征递推、$27$ 项 $\Gamma_{jkl}$ 有限指数闭式与判别性 control；JSON `r2363_recurrence.json`、`r2363_finite_closed_form.json`。
- `r2363/pnode_closed.py` / `pnode_rate.py` / `spqr_correct_gauge.py` — R2363-A(iv)(v)：P 结点扇 $\Theta_N(2^N)$ 两个模型精确闭式、Perron 比较 $\lambda_1>1+\lambda$ 与正确口径 $\Delta_P^{\rm sb}<0$；JSON 同名。
- `r2363/bigraded_cert.py` — R2363-A(vi)(vii)：跨模型率恒等式的 $\mathbb Z[\lambda,W]$ 消元证书 $F(\lambda,W)=0$、双分次接口 $\det(xI+yL_G)$ 与根化税 $o(n)$ 判定；JSON `r2363_bigraded_cert.json`。
- `r2363/port_identity.py` — **负结果留档，不得当证书引用**：四态模型的朴素对角端口收缩在 15 例全失败，根因是 $s,t$ 处端口态非对角耦合（队首④ 的显式缺口）；JSON `r2363_port_identity.json`。
- 口径禁令（R2363-A 审稿硬伤①）：$\lambda_1^n$ 是单环 $2$-正则链 Perron 归一化参照、不是 P 扇 Bethe 配分函数，$\mathrm{LS}^{\rm sb}$ 不等于 §2.1 的 $F_F/F_B$；S/P 扇 $\Delta_P^{\rm sb}<0$ 由谱隙免费、该扇对 $(U)$ 严格不紧，不得读作 $(U)$ 或 P1a 进展。
- `r2364/bethe_gauge.py` — R2364-A(i)(ii)：精确口径转换恒等式 $Z(\beta)=\lambda^{-n}\tilde Z_G(\lambda)$（$4392$ 例全枚举对撞）、P 扇对称 BP 不动点与 `cavity.py` 通用 BP 对撞、正确 BP-Bethe 参照下的率级读数及单环 Perron 参照的符号相反误判；JSON `finiten/r2364_bethe_gauge.json`。
- `r2364/fourstate_nogo.py` — R2364-A(iii)：R2348-A 四态转移矩阵向一般图外推的形式化 no-go（$K_4$/$K_5$/$K_{3,6}$ 上全 $2^m$ 定向无一匹配）；JSON `finiten/r2364_fourstate_nogo.json`。
- `r2365/perron_audit.py` — R2364-A(iv)：R2348-A(iv) 逐图 Bethe 反例在正确 BP-Bethe 口径下的复核（$C_3$ 上 $Z>Z_B$ 仍成立、$r\to0$）；JSON `finiten/r2365_counterexample_audit.json`。
- `r2365/rnode_bethe.py` / `rnode_rate.py` — R2364-A(v)：3-连通 R 结点正确口径首批证书，稀疏 3-正则族 $r_R=o(1)$ 的 $n$-标度；$K_8$ 稠密图 BP-Bethe 失效按 H5 剔除；JSON `finiten/r2365_rnode_bethe.json`、`r2365_rnode_rate.json`。
- `r2366/er_core_bethe.py` — R2364-A(ii)：真实 ER 2-核（P1a 定义域，$c=3,4$、$135$ 例）正确口径 $r\sim10^{-3}$ 与单环 Perron 参照 $-0.795$ 至 $-3.511$ 的符号不一致裁决；JSON `finiten/r2366_er_core_bethe.json`。
- 口径禁令（R2364-A 审稿）：§2.1 的 $F_B$ 必须由 BP 消息 $\prod_i z_i/\prod_{ij}z_{ij}$ 给出，禁止用 $\lambda_1^n$ 或 $\prod_e(1+w_e)$；禁止把四态 $T$ 外推到一般图；禁止把 $r\sim10^{-3}$ 的有限枚举读数读作 $(U)$ 的率级证明。

### R2365-A 验证器审计脚本（2026-11-08；BP 收敛性 no-go 与撤回）

- `r2365/perron_audit.py` / `rnode_bethe.py` / `rnode_rate.py` — 撤回后仍有效：R2348-A(iv) 逐图反例在正确 BP-Bethe 口径下仍成立（$C_3$ 上 $Z>Z_B$）、3-连通 R 结点 $r_R=o(1)$ 的 $n$-标度；JSON `finiten/r2365_*.json`。
- `r2366/er_core_bethe.py` — 撤回后仍有效：真实 ER 2-核（P1a 定义域）正确口径 $r\sim10^{-3}$ 与单环 Perron 参照的符号不一致裁决；JSON `finiten/r2366_er_core_bethe.json`。
- `r2367/ls_positive_sum.py` / `ls_nogo_final.py` / `exponent_rescale.py` — **被 R2365-A 撤回，不得当证书引用**：其 $\alpha(\mu)=\log(1+1/\mu)$ 闭式、显号证书 no-go 的 $u_N$ 漂移值、相消指数重定标全部依赖 P 扇 $N\ge16$ 不收敛的对称 BP；仅保留为负结果留档。JSON `finiten/r2367_*.json`。
- `r2367/bp_convergence_audit.py` — 触发撤回的 H5 审计：对称 BP 与 `cavity.py` 通用 BP 在 P 扇大 $N$ 的分歧（$\log Z_B$ 差达 $122$、非单调）；JSON `r2367_bp_convergence_audit.json`。
- `r2368/bp_audit.py` / `two_cycle_nogo.py` / `er_bp_stability` — R2365-A 核心：阻尼 $d\le0.5$ 全不收敛、两极限分支 $A/B$ 被 $F$ 交换的形式化周期-2 no-go、小图与 ER 2-核两 seed 稳定性（$\le4.44\times10^{-15}$，界定有效/作废读数）；JSON `finiten/r2368_*.json`。
- 口径禁令（R2365-A）：禁止使用 P 扇 $N\ge16$ 的 `sym_bp` 不动点或 `cavity.py` 通用 BP 的 $\log Z_B$ 作率级参照；禁止把该 no-go 外推到有界度图或 ER 2-核。
- `r2362/doc_update_r2362.py` / `doc_fix_r2362.py` / `doc_finalize_r2362.py` — 一次性文档手术脚本，已执行完毕，按 §6.2 删除（删除清单与回填见 `logs/notes/r2362_doc_scripts_removal.md`）；权威结果与三份快照在 `logs/backups/随机图去环数_r2362_*.md`，禁止重复运行。
- 口径禁令（§11.6 硬伤①）：以上 $\mathrm{LS}$ 均为 arboreal gas 边集森林 GF 对独立边参照之比，与 §2.1 的 $1$-定向 site–bond 顶点模型／Bethe 自由能相隔根化税；$\beta^\ast$ 空腔读数仅 HEURISTIC 标度，不入证明链；$\mathrm{LS}\le1$ 在该口径下平凡，不得读作 $(U)$ 或 P1a 已闭合。
- `r2366/bidegree_collapse.py` — R2366-A：顶点/边双分次接口的坍缩定理（$\det(L_u+\mathrm{diag}\,x+uD)$ 的每个单项式 $\deg_u+\deg_x=n$，分量数 $c(F)$ 不可见）、自然双分次载体 $\mathcal T_G(u,y)=\sum_Fu^{\vert F\vert}y^{c(F)}\prod_C\vert C\vert$（$y=1$ 退化为 $\det(I+uL_G)$）、圈族根化税闭式 $\sigma_\infty(w)=\log\frac{1+2w+\sqrt{1+4w}}{2(1+w)}$（$\sup=\log(4/3)$ 于 $w=2$）与两笔税的分离；$9$ 图三恒等式、$4$ 项判别性 control、$\sigma_\infty$ 极值网格；JSON `finiten/r2366_bidegree_collapse.json`。
- 口径禁令（R2366-A）：禁止再用「$2\times2$／Laplacian 加对角」行列式族承载顶点-边双分次；禁止把 P 扇的「根化税 $o(n)$」外推到圈族或 ER 2-核；税是严格正的显式率，只能以恒等式处理。
- `r2367/port_algebra.py` — R2367-A：$\mathcal T_G(u,y)=\sum_Fu^{\vert F\vert}y^{c(F)}\prod_C\vert C\vert$ 的秩‑6 非对称端口代数（$y$-延后指数可加；owner 侧标记 $\vert C\vert$、对侧 $\vert C\vert-\#\text{端口}$；单体不可局部化故 $\det$ 口径失配）；$6$ 例 2-和 $+$ 三块链 $+$ $y=1$ 切片对撞 $\det(I+uL)$、$3$ 项判别性 control；JSON `finiten/r2367_port_algebra.json`。
- `r2368/fan_spectral_tax.py` — R2368-A：P 扇族转移谱 $\chi_M=(2u+y-z)^6$、闭式 $\mathcal T_{\Theta_N}=y(Nu+y)((N+2)u+y)(2u+y)^{N-1}$、口径税每块 $\log\frac{2u+y}{1+2u}\to\log\frac32$（全程不经 BP）；JSON `finiten/r2368_fan_spectral_tax.json`。

### R2369-A 脚本（2026-11-08；T 的行列式坍缩、税账本与两条 no-go）

- `r2369/gates_r2369.py` — R2369-A 主门：$\mathcal T_G(u,y)=\det(yI+uL_G)$ 的 sympy 符号残差 $0$（$7$ 具名图含一条平行边、另 $24$ 张随机图 $n\le8$、$m\le13$）；税账本在 $K_3,P_4,C_4,K_4,\theta_{222},\Theta_4$ 与一多重图上 $\mathrm e^{\text{残差}}-1=0$；判别性 control 拒绝 $\det(uI+yL)$ 与 $\det(yI+uA_G)$；含 $U$-展开纤维矩阵的精确 Fraction PSD 判定与有理见证。JSON `finiten/r2369_tau_identity_tax_psd.json`。
- `r2369/tau_convention_gate.py` — 口径裁决：$K_3$ 与 $\Theta_N$ 在"含孤立点分量"与"只计被覆盖分量"两口径下的精确值，用以确认 R2368-A(ii) 闭式属前者、R2366-A(iii) 的 $K_3$ 值属后者；不得混用。
- `r2369/u_gram_psd.py` — $U$-展开纤维矩阵 $\tilde M_{ST}=\frac12[B(v_S,v_T)+B(v_T,v_S)]$ 的构造与精确主子式判定；被 gates 的 G3 复用为 $\vert U\vert=2$ 的负见证来源。
- `r2369/sandwich_bias_region.py` — $\Delta/Z^2=p_ap_b+p_c-p_e(p_c+p_n)$ 的两侧界（两侧均为恒等式级重排，非新估计）与 $\lbrace p_e\le p_c\rbrace$ 区的显式余量；其中"零集落在偏置区"的候选在无边图等退化实例上失败，仅作诊断留档。JSON `finiten/r2370_sandwich_bias_region.json`。

- `r2369/two_copy_decomp.py` — R2370-A 门：Kahn 间隙分解 $Z_AZ_B-Z_1Z=(Z_AZ_B-C)-R$（$C$ 并集成林、$R$ 环化残余）与 $Z_1Z=C+R$ 的逐系数核对；JSON `finiten/r2370_two_copy_injection.json`。注入引理只覆盖 $t\ge1$，不得外推。
- `r2369/per_edge_gap.py` — R2371-A 门：$\Phi'(t)=\sum_e\partial_e\Phi(t)$ 的精确核对与逐边非负扫描（$142$ 图/$767$ 边，$t=k/6$ 网格）；JSON `finiten/r2371_per_edge_gap.json`。网格判据不等于符号证明，不得当 `PROVED` 引用。
- 口径禁令（R2371-A）：逐边判据 $\partial_e\Phi\ge0$ 只在均匀边权定义；终端—终端边须用收缩形 $Z_{u\nsim v}(G)Z_{z\nsim w}(G/uv)\ge Z_1(G)Z(G/uv)$，不得把"收缩后图"的类概率与"原图"的类概率混写。

- `r2369/exchange_map.py` — R2372-A 主门：终端边交换映射 $(F,G)\mapsto(F+h,G-h)$ 的五条约束核验（$466$ 例 $0$ 像违例、$0$ 缺交叉边）与纤维计数（上界 $3$、$291/466$ 例多纤维）；JSON `finiten/r2372_exchange_map.json`。非单射，不得当传输证明引用。
- `r2369/exchange_rules.py` / `exchange_always.py` / `exchange_always2.py` — R2372-A(iii)(v) 的对照：三档选边规则纤维统计相同（碰撞与规则无关）；"总是交换"变体会破坏像集约束（$84$–$5408$ 例违例，取决于候选集），故 $h$ 必须取在 $u$–$w$ 路径上并避开合并 $u$／$v$ 分量；该变体作废，不得复活。

- `r2369/exchange_leave_z1.py` — R2373-A 门：forced 硬对计数（$3852$，每个合法 $h$ 都使 $F+h\in Z_1$）与"优先离开 $Z_1$"规则的纤维对照（统计不变）；JSON 复用 `finiten/r2372_exchange_map.json`。该脚本同时给出 no-go 见证（$G=\{(0,1),(0,3),(2,3)\}$、$F=\varnothing$），不得删除该实例。

- `r2369/chain_leave_z1b.py` — R2374-A 主门：链搬移传输（自 $w$ 端吞并跨分量边、吞并 $u$／$v$ 分量即停、$e$ 不动）的六条约束逐对核验（$466$ 例零失败零停滞）、像越出 $Z_1$ 的核验与纤维计数（上界 $2$、多纤维 $38/466$）。`chain_leave_z1.py` 为其有缺陷的前版（分量判定写错，$39524$ 次退化回退），已作废，不得引用。

- `r2369/dc_induction.py` — R2376-A 门：四量（$Z_A,A_e,Z_1,Z_e$）删—缩递推一致性、$M_1/M_2/N_1/N_2$ 的逐系数判定与"好边"计数；含最小否例 $G=\{(0,1),(0,2)\}$（$M_1=N_1=-t$、$\mathrm{TE}=t^2$）。该脚本同时给出 $N_2,M_2$ 的 $2159/2129$ 次零失败证据；$N_2$ 未证，不得当定理引用。

- `r2369/absorption.py` — R2378-A 门：删—缩归纳的吸收判据（$\mathrm{TE}(G-f)+tM_1\ge0$ 且 $M_2\ge0$）逐图逐边判定；$484$ 图中 $179$ 图无解，另有分 $n$ 受阻率统计（$21/27\to0/7$）。该判据失败即逐边归纳封口的证据；不得据此宣称 $N_2$ 已证。

### R2391-A 脚本（2026-11-09；跨模型口径转换的折叠恒等式与有限维状态折叠 no-go）

- `r2391/bass_double_graded.py` — 弧 A 主门：$\det(I-uB_G)=(1-u^2)^{m-n}\det(\mathrm{diag}(y_v)+uL_G)$ 与 all-minors 森林和的符号／$2^m$ 枚举／Fraction 有理点四引擎对撞；$16$ 图、$96$ 有理点、$83$ 判别性错解拒绝；$d$-正则图 $u_\ast\rho(B)=1$。JSON `finiten/r2391_bass_double_graded.json`。
- `r2391/bethe_hessian_bridge.py` — 弧 C：$M_G(u)=u^2H(1/u,G)$ 逐项相等、$\det M_G=u^{2n}\det H(1/u,G)$、双分次环 $\mathbb N[u,y]$ 系数正性；$16$ 图矩阵与行列式残差全 $0$、$96$ 错解拒绝。JSON `finiten/r2391_bethe_hessian_bridge.json`。
- `r2391/zeta_positive_cert.py` — 弧 D：$\zeta_G=\det(I-uB_G)^{-1}$ 的系数递推 $kc_k=\sum_{j=1}^k\mathrm{tr}(B^j)c_{k-j}$（全 $c_k\ge0$）与三引擎（迹递推／级数求逆／Bass 折叠）；率界 $\frac1n\log\zeta_G\le\frac{2m}{n}\log\frac1{1-u\rho(B)}$。JSON `finiten/r2391_zeta_positive_cert.json`。
- `r2391/cycle_gauge_nogo.py` — 弧 B：$C_n$ 上 $\tilde Z_{C_n}=\mathrm{tr}(T^n)$ 的三引擎对撞、$D_n(w)=w^n(z_+^n+z_-^n-2)$ 闭式、标量规范 resultant 消元（$\lambda=5,20$ 精确实正根数 $=0$）、障碍多项式 $\lambda^4-5\lambda^3-9\lambda^2-5\lambda-1$。JSON `finiten/r2391_cycle_gauge_nogo.json`。
- `r2391/fredholm_ls.py` — 弧 E：$-\log\det(I-xC/\lambda_1)=\sum_{k\ge1}x^k\mathrm{LS}_k/k$ 的 $k=1..12$ 逐系数门与 $\det(I-R^n)/\det(I-R)$ 商形态 no-go。JSON `finiten/r2391_fredholm_ls.json`。
- `r2391/state_folding_nogo.py` — 弧 F（本轮主结论）：有限维状态折叠 $\tilde Z_n=a^n\zeta_{C_n}(u)^{-1}\mathrm{tr}(S^n)$ 的系数质量不变量 $3\ne0$；$27$ 组参数全矛盾、判别性 6/6、退化域 $\mathrm{disc}(q)=\lambda^2(4\lambda^3-20\lambda^2-4\lambda-3)$。JSON `finiten/r2391_state_folding_nogo.json`。
- 口径禁令（R2391-A，§11.6 硬伤①）：以上六弧全落 arboreal/Ihara 边集口径或 2-正则圈载体，与 §2.1 的 ER-whp 率级 $(U)$（1-定向 site–bond／BP-Bethe）相隔根化税与系综两层口径；$\zeta$ 系数正性组合平凡、双分次正性代入 $y_v(u)$ 后不成立；独立 Review Worker 三值结论为「收窄」，不得读作 $(U)$ 或 P1a 进展。

### R2392-A 脚本（2026-11-09；率级 gauge 桥、相消指数严格化与正确口径广义环塔）

- `r2391/gauge_bridge.py` — 弧 G：$\det(I-uB)=(1-u^2)^{m-n}y^n\det(I+(u/y)L)$（$y=(1-u)(1-(d-1)u)$）的 9 图有限 $n$ 符号门、圈族 $\sigma_\infty=-\log(1-u+u^2)$ 与 R2366-A(iv) 的 6 点高精度对撞、平方形式 $\sup=\log\frac43$。JSON `finiten/r2392_gauge_bridge.json`。
- `r2391/cancellation_exponent_strict.py` — 弧 H：ER 2-核极限度律 $\mathbb E[D(D-1)]/\mathbb E[D]=c$ 精确恒等式、BLM 全图 $\lambda_1(B)=c+o(1)$ 与 $\gamma_{\rm alg}=\log c+o(1)$ 的 obstruction 严格定标、$n\le32000$ 直接 Hashimoto Perron 根。JSON `finiten/r2392_cancellation_exponent_strict.json`。
- `r2391/review_response_r2392.py` — 复核响应：$\det(I-uB_G)=\det(I-uB_{C_2(G)})$ 悬挂树不变性（11 图符号门 + 独立 $\mathrm{tr}(B^k)$ 迹引擎），关闭 BLM 到 2-核的移植缺口；退化感知的判别性控制重算。JSON `finiten/r2392_review_response.json`。
- `r2391/r2393_core.py` / `r2393_ab.py` / `r2393_c.py` — R2392-A(iv)：首次在 §2.1 正确口径（1-定向 site–bond／BP-Bethe）下给 $\tilde Z_{K_4}$、$\tilde Z_{\Theta}$、$Z_B$、$\mathrm{LS}$ 与 $\mathrm{LS}=\sum_\Gamma\langle\prod\epsilon_{ij}\rangle$ 广义环和（$K_4$ 15 环、$\Theta$ 5 环，L1 简单圈层失败、L2 分叉层不可省，$\epsilon$ Gram 秩 2）；3-连通族 $G_k$ 环计数、分叉增殖 $\rho\approx5$、$\tilde Z_{G_k}$ 特征式 $(z-1)^2(z-\lambda-1)^2$ 含 Jordan 块。JSON `finiten/r2393_ab_ztilde_bethe.json`、`r2393_c_loop_tower.json`。`r2393_ab.py` 的 3 项硬编码假控制已按复核意见改为实算，不得回退。
- 口径禁令（R2392-A，§11.6）：(i)–(iii) 仍为 arboreal/Ihara 口径，禁止把 BLM 谱半径或 $\gamma_{\rm alg}$ 当 $F_F/F_B$ 载体；(iv)(v) 虽入正确口径但仅固定有限图，禁止把 $\mathrm{LS}=\sum_\Gamma W(\Gamma)$ 当率级 $(U)$，禁止把 $\epsilon$ 局部秩 2 当全局 tower 高度，禁止把 Jordan 块读作 R2391-A 质量 no-go 被推翻。三次独立复核三值结论均为「收窄」，P1a 未达成。

### R2394-A 脚本（2026-11-09；单层 Fredholm 载体的 no-go 与分叉层瓶颈定位）

- `r2391/r2394_fredholm_schur.py` — 弧 I：正确 BP-Bethe 口径下构造 BP-gauge 非回溯状态传播算子 $\mathcal W$（有向半边状态空间 $X$，$\mathcal W=\varepsilon_{\rm dir}\beta$），检验 $\mathrm{LS}=\det(I-\mathcal W)$；5 图乘 4 个 $\lambda$ 否证（$K_4$ 差至 $0.4528$、树 $P_4$ 精确相等），$\rho(\mathcal W)<1$ 仍不成立，判别性 control 4/4 拒绝（含首轮实现 bug 修复后重跑）。JSON `finiten/r2394_fredholm_schur.json`。
- `r2391/r2394_mechanism.py` — 机制定位：$\mathrm{LS}=L_1+L_2$ 逐点精确（20/20 残差 $<10^{-30}$），$\det(I-\mathcal W)\ne L_1$（最大差 $0.176685$），$K_4$ 上 $\det-L_1$ 随 $\lambda$ 由 $0.09772$ 降到 $-0.001168$、$L_2$ 由 $0.02002$ 升到 $0.45164$，大 $\lambda$ 时 $\mathrm{LS}-\det\to L_2$。结论：单层 Fredholm 行列式数的是允许重复边的非回溯闭游走，$L_1$ 数的是边子集简单圈，障碍精确定位为「度 $\ge3$ 分叉层需 exterior／Schur 补对象」。JSON `finiten/r2394_mechanism.json`。
- 口径禁令（R2394-A，§11.6）：禁止把 $\det(I-\mathcal W)$ 当 $\mathrm{LS}$ 的显号 Fredholm 载体或把「谱隙存在」推断为 $\frac1n\log\mathrm{LS}\le0$；禁止把本 no-go 外推为「所有 $\det(I-\mathcal B)$ 型载体不存在」（2 层 exterior／Grassmann／Schur 补仍开放）；固定有限图结论不构成率级 $(U)$ 进展。本条未启动新上下文 Review Worker，按 §8 标 `COMPUTATIONALLY_VERIFIED`，不升 `PROVED`。

### R2395-A 脚本（2026-11-09；正确口径 LS 的多重线性证书与 exterior 谱 no-go）

- `r2391/r2395_multilinearity_cert.py` — 弧 J 主门：精确有理 gauge（$\beta$ 均匀、$\varepsilon$ 零边际、$\kappa\succeq0$、秩 $\le2$）上 $\mathrm{LS}_G(t)=\sum_\Gamma t^{\vert\Gamma\vert}W(\Gamma)$ 的三引擎对撞、全 $2^m$ 边子集 $720$ 项秩-2 局部矩和、exterior 载体符号残差 0、$\varepsilon_{e_0}\to x\varepsilon_{e_0}$ 的 $\Delta^2_x\mathrm{LS}=0$ 对 $\Delta^2_x\det(I-\mathcal W)\ne0$ 精确证书、森林／含环分类与判别性 control。JSON `finiten/r2395_multilinearity_cert_full.json`，日志 `logs/r2395_full_run.log`。
- `r2391/r2395_exterior_spectral_nogo.py` — 弧 J 第二引擎：$\Lambda^\bullet(\mathbb C^E)$ 上 $\mathcal U_s(t)$ 单位上三角、$\mathrm{spec}\equiv\{1\}$、带号和即原 $2^m$ 项；符号 $\mathbf c$ 恒等式（$m\le6$）、采样覆盖率与退化配置计数、去幂零／去 Grassmann 符号等判别性 control。JSON `finiten/r2395_exterior_spectral_nogo_full.json`，日志 `logs/r2395_spectral_full_run.log`。
- 口径禁令（R2395-A，§11.6 复核 `narrow`）：两脚本均为固定有限图（$n\le6$、$m\le9$）的代数证书，状态 `COMPUTATIONALLY_VERIFIED` 加 `GAP`；禁止把「整族 no-go」「queue-(2) 重定位」「rate-level $(U)$ 不能由谱隙给出」当作已证，禁止与 R2351-A 相消指数或 R2392-A(iii) $\gamma_{\rm alg}$ 对接，禁止把 exterior 载体当队首② 的率级 $LS_R$ 对象。

### R2396-A / R2397-A 脚本（2026-11-10；内点平方载体与跨模型口径税）

- `r2396/interior_gram_square.py` — R2396-A：base-factor 模型任意块数内点 Gram 平方恒等式、三引擎对撞、rank-one 构造程序、齐次块率级闭式与判别性 control。复核结论 `narrow`，恒等式逐字为 R2356-A(i)、重排 R2355-A(i)，不推进 P1a。JSON `finiten/r2396_interior_gram_square_full.json`，日志 `logs/r2396_full_run.log`。
- `r2397/transport_tax.py` — R2397-A：有根生成森林侧 $\mathrm{SF}(A)$ 与 §2.1 site–bond 侧 $M(A)$ 的精确税分解 $\prod_{ex=1}\ell(C)\vert C\vert/2$，全 $2^n$ 子集四引擎、$\lambda$-多项式残差 0、精确紧下界与判别性 control。JSON `finiten/r2397_transport_tax_full.json`，日志 `logs/r2397_full_run.log`。
- 口径禁令（R2397-A，§11.6）：左侧是 ROOTED 生成森林侧、不是 arboreal gas 边集森林 GF $Z_G(w)$，仍隔根化税 $\sigma_\infty$；右侧是精确 $\tilde Z_G$、Bethe 参照 $Z_B$ 未出现；率级 $\Theta(n)$ 非 $o(n)$ 的推论标 `HEURISTIC` 加 `GAP`，不得读作 $(U)$／$(L)$／P1a 进展；恒等式本身是 Chebotarev–Shamis／all-minors 的已知 specialization（§11.4 E-14）。

### R2398-A 脚本（2026-11-10；根化税有限显号和与双分次接口）

- `r2398/rooting_tax_bigraded.py` — 弧 M 主门：$\mathcal R_G(\alpha)-Z_G=\sum_{k\ge1}\mathcal S_k$（$\mathcal S_k\succeq_{\rm coeff}0$、$\mathcal S_1(1)=wZ'_G$）、顶点／边双分次接口 $\mathcal B_G(\lambda,w)$、独立集多项式编码税、多环残差 $\mathcal C_G\equiv0\iff G$ 伪森林、R2397 税恒等式独立复核、精确率级分解与圈族标度。JSON `finiten/r2398_rooting_tax_bigraded_full.json`，日志 `logs/r2398_full_run.log`。
- 口径禁令（R2398-A，§11.6）：恒等式属 Chebotarev–Shamis／二项展开的已知 specialization（E-14）；$\mathcal B_G$ 与 $\tilde Z_G$ 不含 Bethe 参照 $Z_B$，Bethe 层 $o(n)$ 相消未被解决；率级 $\sigma_\infty$ 标度仅在圈族 $n\le14$ 展示、标 `HEURISTIC` 加 `GAP`；独立集换算与 $\mathcal C_G$ 分类的全称证明未给，标 `GAP`；不得读作 $(U)$／$(L)$／P1a 进展。

### R2400-A 脚本（2026-11-10；$(U)$ 率级的两条精确局部分解）

- `r2400/local_marginal_chain.py` — 弧 O 主门（参数扫描式合成器已按用户约束废弃）：机制一 $\Xi_{S\cup e}=\Xi_S(1+\mathbb E_{\mu_S}[\varepsilon_e])$ 的 $440$ 个局部步与 telescoping 链；机制二 $(\log\Xi)''=\sum_{e\ne f}Q_{ef}-\sum_e(\mathbb E z_e)^2$ 与积分分解 $\log\mathrm{LS}=\int_0^1(1-u)[\cdots]du$ 的 sympy 符号门、$15$ 个有理点精确对撞、$Q\succeq0$ PSD 门、$192$ 条协方差条目；$145$ 个正局部边际的形式化 no-go 与精确最小见证。JSON `finiten/r2400_local_marginal_chain.json`，日志 `logs/r2400_run.log`。
- 口径禁令（R2400-A，§11.6）：$q_v=3$ 的精确有理 surrogate gauge 不是真实 BP 不动点、不是 ER 2-核；两条分解不含 Bethe 参照 $Z_B$；$(U)$ 率级归约标 `GAP`，no-go 仅限该 gauge；$637$ 条恒等式仅 $2$ 个独立机制，**未**达到「$100$ 种独立新机制」的字面要求，不得读作该要求已满足或 $(U)$／$(L)$／P1a 有结论。

### R2401-A 脚本（2026-11-10；2-核消去、$\Delta$ 负关联与系数级 no-go）

- `r2401/bridge_factorization.py` — 弧 P：$\Xi_G(u)=\Xi_{C_2(G)}(u)$ 的 2-核精确消去（$10$ 图逐系数零残差、树部分贡献恰 0），桥块与关节点块因子化的两条精确 no-go（barbell $u^9$ 残差、bowtie 四阶矩），判别性 control 全拒。JSON `finiten/r2401_bridge_factorization.json`，日志 `logs/r2401_run.log`。
- `r2402/delta_negative_correlation.py` — 弧 Q：$\Delta=\sum_e\mathbb E[z_e^2]-\mathrm{Var}(\sum z_e)=-(\log\Xi)''$ 与 $\log\mathrm{LS}=-\int_0^1(1-u)\Delta du$；$11$ 图 $55$ 精确有理点、sympy 符号残差 0、2-核不变性；$40$ 点 $\Delta<0$ 的形式化 no-go。JSON `finiten/r2402_delta_negative_correlation.json`，日志 `logs/r2402_run.log`。
- `r2403/xi_convexity_cert.py` — 弧 R：$N=\Xi'^2-\Xi\Xi''=\Delta\Xi^2$ 纯多项式载体，与弧 Q 全点逐位对撞；值级 $N<0$ 而系数级含 $29$ 个正项（最小见证 C3 的 $-\frac{14}{125}u+\frac{49}{46875}u^4$），否证系数级显号证书。JSON `finiten/r2403_xi_convexity_cert.json`，日志 `logs/r2403_run.log`。
- 口径禁令（R2401-A，§11.6）：三弧限固定图与 surrogate gauge，$\Xi_G=\Xi_{C_2}$ 是有限图恒等式、`PROVED` 仅指该恒等式；$(U)$ 率级归约、真实 BP 不动点、ER 2-核 $\Delta$ 符号与 $N$ 一般图系数全部标 `GAP`；系数级 SOS 整族已被本轮 no-go 排除，下一步只能用 $\Xi$ 零点／围道／辐角等值级解析工具，不得把「树部分零贡献」读作 $(U)$ 已证。
- `r2404/xi_zero_powersum.py` — 弧 S：$\Xi$ 零点倒数幂和 $p_k=\sum_j\zeta_j^{-k}$ 的精确有理 Newton 递推、$\log\mathrm{LS}=-\sum_{k\ge1}p_k/k$、$\Xi'=-\Xi P$ 符号门、$p_k$ 2-核不变与 $p_1=p_2\equiv0$；把 R2351-A 相消指数译为 $\vert p_k\vert$ 衰减率。JSON `finiten/r2404_xi_zero_powersum.json`，日志 `logs/r2404_run.log`。口径禁令：部分和与衰减为 mpmath 展示（`HEURISTIC`），级数收敛、ER 率与一般图零点半径标 `GAP`。

### R2405-A 脚本（2026-11-10；20 实例路线封死与 no-go 稳健性）

- `r2405/gauge_dependence.py` — 弧 T'：$4$ 含环图乘 $5$ 个合法 surrogate BP-gauge 共 $20$ 个精确模型实例；全 $3^n$ 枚举、Fraction 多项式、sympy Sturm；五条定性判据 20/20 稳健（2-核消去、$\Delta(\frac12)<0$、$N$ 含正系数、$(1,2)$ 无实零点、$\mathrm{LS}>1$），$\Delta$／$\mathrm{LS}$ 数值随 surrogate 变。JSON `finiten/r2405_gauge_dependence.json`，日志 `logs/r2405_run.log`。
- 口径禁令（R2405-A，§11.6）：五条定性判据的模型族稳健性仅 `COMPUTATIONALLY_VERIFIED`（$4$ 图乘 $5$ gauge），不是全称定理；「所有路线封死」仅指当前队列与技术工具箱，不排除 §10.4 内点显号恒等式或真实 BP 不动点唯一性下的率级分析；禁止把单一均匀 gauge 上的「活／死」读数当普适（E-15）；不得由 $\mathrm{LS}$ 数值变化反推定性结论变化；不给 $(U)$／$(L)$／P1a 结论。

### R2406-A 脚本（2026-11-10；P1a 定义域内的双侧显号载体与容斥有限和）

- `r2406/two_signed_carrier.py` — 弧 U：$30$ 个 ER 实例乘 $3$ 个 $\lambda$ 共 $90$ 精确点；$\frac1n\log N_K=\Sigma_n-\mathcal L_n-\mathcal U_n$（两载体显号）的乘积恒等式与分层分解门；共享顶点三角形对的二阶 Bonferroni 独立下界（$31/90$ 点取等即精确有限和）、三阶与 Hunter–Worsley 上界夹逼；判别性 control 与三次方向纠错。JSON `finiten/r2406_two_signed_carrier.json`，日志 `logs/r2406_run.log`。
- 口径禁令（R2406-A，§11.6）：恒等式属定义级重排，两载体非负属概率事实；$\mathcal L_n$ 独立下界仍缺（GAP-11 未闭合），$n\le16$ 率级读数仅 `HEURISTIC`，$\lambda$ 未覆盖 $e^{\beta^*}$；不得把 $31/90$ 点取等读作 $(L)$ 已证，不得把 Bonferroni 奇数阶或 Hunter–Worsley 当**下界**（E-16）。
- 口径修正（R2406-A (vii)）：$\mathcal L_n$ 侧亦有独立下界（KK 包络加 $\binom nK$），GAP-11 改判为「两侧下界强度不足以饱和」而非「缺 $\mathcal L_n$ 下界」；组合上界 $\frac1n\log N_K\le\Sigma_n-\mathcal L_n^{\rm lb}-\mathcal U_n^{\rm lb}$ 平均松约 $4.7$ 倍，不得读作 $(L)$ 进展。

### R2407-A 脚本（2026-11-10；层影子测度、双侧载体单标量坍缩与双分次影子接口）

- `r2407/kleitman_shadow_bound.py` — 主门：$\nu_n(j)=\mu_j-\mu_{j+1}\ge0$ 概率向量、$Z=\sum_j\nu_n(j)\sum_{k\le j}\binom nk\lambda^k$、$\mathcal L_n+\mathcal U_n=-\frac1n\log(\nu_n(K)q_{n,K})$、$\mathcal L_n^{\rm Kl}$ 两相位率定理；sympy 符号残差 0、130/130 精确点、26 图双引擎、判别性 control。JSON `finiten/r2407_kleitman_shadow_bound.json`，日志 `logs/r2407_stdout.log`。
- `r2407/bigraded_shadow_interface.py` — 双分次门：顶点侧 $\Pr_{A\sim\mathrm{Bern}(p)}[G[A]\ \text{pf}]=\sum_j\nu_n(j)B_{n,p}(j)$、边侧 $\mathrm{LS}_G=\sum_j\tilde\eta_jB_{m,q}(j)$；R2369-A(v) 同谱对的 $\nu_n,\tilde\eta$ 精确分离。JSON `finiten/r2407_bigraded_shadow_interface.json`，日志 `logs/r2407_bigraded_stdout.log`。
- 口径禁令（R2407-A，§11.6）：$\nu_n\ge0$ 是 Kleitman 1966 已知定理的直接应用、恒等式属代数重排；两相位率定理条件于 $K/n\to\kappa$（§2.3 接触仅 `COMPUTATIONALLY_VERIFIED`）；$\theta_{RS},\beta^*,\kappa_q,\lambda=e^{\beta^*}$ 为空腔／标度读数，不入证明链；同谱分离不消 R2366-A 根化税与 R2368-A 口径税，未触及 Bethe 层 $o(n)$ 相消。

### R2408-A 脚本（2026-11-10；众数位置候选率界的形式化否证与退化类）

- `r2407/shadow_mode_bottleneck.py` — 否证门：候选 $\mathcal L_n\ge[H(\kappa)-0.1937-\Delta_{j^*}]^++o(1)$ 的 13 处精确违例、$\Delta_j$ 公式的上相边界（10 个下相负值点）、退化类 $\nu_n=\delta_K$ 的 2 个显式见证；判别性 control 接受 4 条正确结论、拒绝 6 个故意错解。JSON `finiten/r2408_shadow_mode_bottleneck.json`，日志 `logs/r2408_stdout.log`。
- 口径禁令（R2408-A，§11.6）：否证只在 $n\le16$ 有限 $n$ 精确门上给出，率级版本仍 `OPEN`；有限 $n$ 与率级尺度不相容，不得互相外推；$\Delta_j$ 公式只在 $\lambda\ge\lambda^*$ 有效；退化类 $K=n$ 上 $(L)$ 平凡成立，不得计为 P1a 进展；候选界推导不严格，仅作为被否证对象。

### R2409-A 脚本（2026-11-11；层影子测度的率级变分理论、两相位互补与顶层窗口）

- `r2409/variational_shadow.py` — 主门：$\Pr_p[\text{pf}]=\sum_ke^{-nG_n(k)}$、$\mathcal U_n=\min_kG_n(k)+O(\frac{\log n}{n})$、$\mathcal L_n=G_n(K)-\min_kG_n(k)+O(\frac{\log n}{n})$、两相位精确不等式、$B_{n,p}(j)$ 线性无关秩、KK 上影子传播、边侧变分孪生、顶层窗口 $j_c$ 的 $96/96$ 精确截断恒等式（误差 $\le8.1\times10^{-7}$）；sympy 符号残差 0、Fraction、全 $2^n$／$2^m$ 双引擎、mpmath dps 60、$48$ 个判别性 control。JSON `finiten/r2409_variational_shadow.json`，日志 `logs/r2409_stdout.log`。
- `r2409/rate_bridge.py` — 率级桥：精确 KL 水平集预测窗口宽度（$n=2\times10^4$ 误差 $\le4.9\times10^{-5}$，线性近似在 $\lambda=20$ 偏差 $0.131$）、同谱对顶点／边侧 $\min F$ 分离、$(m,\vert\mathcal W\vert,K)$ 相同而 $\mathcal U_n$ 跨度 $0.1224$ 的反例族、KK 传播率损失 $0.3485$ 见证、纯归一化密度松弛的极小序列 no-go（$6/6$ 合法见证）。JSON `finiten/r2409_rate_bridge.json`，日志 `logs/r2409_bridge_stdout.log`。
- 口径禁令（R2409-A，§11.6）：恒等式属代数重排（平凡），增量在变分表示、两相位互补、窗口收窄与三条 no-go；率级陈述条件于 $K/n\to\kappa$（§2.3 接触仅 `COMPUTATIONALLY_VERIFIED`）；线性窗口近似只在 $\lambda\to\infty$ 渐近有效；松弛见证未声称图可实现，不得读作 $(L)$ 为假；物理点定标用 $\kappa_q,\beta^*$ 空腔读数标 `HEURISTIC`，不入证明链；有限图 no-go 的率级版本 `OPEN`；未触及 Bethe 层 $o(n)$ 相消，$(U)$／$(L)$／P1a 未达成。

### R2410-A 脚本（2026-11-11；Möbius–Abel 显号判据与二阶 Janson no-go）

- `r2410/mobius_structure.py` — 主门：$\mu_K=\sum_jc_j\pi_j=\sum_jC_j(\pi_j-\pi_{j+1})$ 的 $36/36$ 精确零残差、$c_0=1$、$C_n=0$、$7/36$ 实例 $C_j\ge0$ 且全部 $\mu_K\ge1-\kappa$、$29/36$ 出现负 $C_j$；判别性 control 接受 1 正确解拒绝 7 故意错解。JSON `finiten/r2410_mobius_structure.json`，日志 `logs/r2410_mobius_stdout.log`。
- `r2410/janson_top_layer.py` — 二阶图依赖约束门：$23/23$ Janson 指数不等式成立、$5/23$ 正率级、最大 $0.0759$、$0/23$ 达到 $H(\kappa)$、$18/23$ 二阶 Bonferroni 平凡；退化类 $K=n$ 与 $K<\vert S_{\min}\vert$ 显式见证。JSON `finiten/r2410_janson_top_layer.json`，日志 `logs/r2410_stdout.log`。
- 口径修正（R2410-A，§11.2）：`r2409/rate_bridge.py` 的 `minimal_witnesses` 由 $e(S)=\vert S\vert+1$ 改为「连通、非 pf、删任一顶点后 pf」并用逐分量 $e_C\le\vert C\vert$ 判定，纳入 $K_4$-型环秩 $3$ 见证；R2409-A(xii) 反例族读数 $0.1224\to0.0932$、$1530\to105$ 图，已撤回。
- 口径禁令（R2410-A，§11.6）：恒等式属代数重排（平凡），增量在相消必要条件与坐标级二难；$(L)\Rightarrow\exists C_j<0$ 是有限图全称定理但与 ER whp 的连接条件于 $K/n\to\kappa$；二难只在 $\mathcal W$-Möbius 坐标内成立，换坐标后未排除显号载体；Janson 对均匀 $K$-子集的全称适用性未证、率级版本 `OPEN`；未触及 Bethe 层 $o(n)$ 相消，$(U)$／$(L)$／P1a 未达成。
- `r2410/abel_symbolic_cert.py` — R2410-A(ii)(iv)(v) 的纯代数机器可检证书：sympy 对 $m=2..8$ 给 Möbius–Abel 符号残差 0 与 $C_m=0$，三个精确有理见证（定理 A：$c=(1,0,-1)$、$C=(1,1,0)\succeq0$、$\mu_K=1\ge1-\kappa$；定理 B：$c=(1,-2,1)$、$C_1=-1$、$\mu_K=0$；逆命题反例：同 $c$ 配 $\pi=(1,\frac12,\frac12)$ 给 $\mu_K=\frac12\ge1-\kappa$ 而 $C_1<0$），判别性 control 接受 1 正确解拒绝 6 故意错解；不依赖任何图或空腔输入。JSON `finiten/r2410_abel_symbolic_cert.json`，日志 `logs/r2410_abel_stdout.log`。

### R2412-A 脚本（2026-11-13；零温 Möbius 因式分解、跨模型冻结因子消去与零-free 域 no-go）

- `r2412/zero_temp_mobius.py` — 主门：$M_H(w)=(1-w)^{E_0}Q(w)$ 精确因式分解与阶恰性、$N_K=(-1)^{E_0+1}\sum_jC_j\binom{j}{E_0-1}$ 顶层有限和、$\tilde Z_G/I_H=\tilde Q/Q$ 跨模型税消去、$\frac1n\log N_K=-\frac1n\sum_\ell\log\vert z_\ell\vert$ 与 $\min_\ell\vert z_\ell\vert\le\kappa$ 的零-free no-go、Bernstein 平凡性自证；1130 图全 $2^n$ 双引擎、sympy 140 图符号残差 0、Fraction 精确、21 项判据 1130/1130、判别性 control 接受 5 正确解拒绝 10 故意错解。JSON `finiten/r2412_zero_temp_mobius_full.json`，日志 `logs/r2412_zero_temp_mobius_full.log` 与 `logs/r2412_stdout.log`。
- 口径禁令（R2412-A，§11.6）：因式分解属定义级重排，增量在精确有限和、跨模型税、fidelity 修正与 no-go；(ii)(iv) 率级外延条件于 $K/n\to\kappa$；$\tilde Q/Q$ 不含 $Z_B$，Bethe 层 $o(n)$ 相消未证；(v) 只排除零点模下界型论证；门为 $n\le8$，$n\le66$ 剖面未做；空腔读数与浮点残差不入证明链；未证 $(U)$／$(L)$／P1a。

### R2413-A 脚本（2026-11-13；精确二项矩层级、零温支撑定位与低阶靶心否定）

- `r2413/zero_temp_support.py` — 主门：$\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom n{E_0}$ 反射权重、双核恒等式与反对称矩约束、$\sum_jC_j\binom jr\equiv0$（$0\le r\le E_0-2$）与首个非零矩、$N_K$ 仅依赖 $j\ge E_0-1$ 的尾段、$E_0$ 偶 $\Rightarrow\exists C_j<0$ 无条件定理、$\gamma_n$ 率级展示；1130 图有效域 452 例、Fraction 精确、独立重累积引擎、sympy Pascal 符号残差 0、11 项判据 452/452、判别性 control 接受 6 正确解拒绝 11 故意错解。JSON `finiten/r2413_zero_temp_support_full.json`（源 `r2412_zero_temp_mobius_full.json`），日志 `logs/r2413_zero_temp_support_full.log` 与 `logs/r2413_stdout.log`。
- 口径禁令（R2413-A，§11.6）：恒等式属代数重排，增量在首个非零矩识别、策略级 no-go 与奇偶定理；率级分离条件于 $K/n\to\kappa$ 与 $s_{\min}=o(n)$，$n\le8$ 门不验证 $\Theta(n)$ 分离；$\gamma_n$ 仅 `HEURISTIC`，不与 $\log c$ 等同；否定对象是低阶形状的靶心地位而非低阶 $c_i$ 对尾段 $C_j$ 的贡献；未触及 Bethe 层 $o(n)$ 相消，未证 $(U)$／$(L)$／P1a。

### R2414-A 脚本（2026-11-13；精确二项反演、矩层级信息量否定与 $Q^\ast$ 反射对象）

- `r2414/inversion_nogo.py` — 主门：$M_H(x)=\sum_{k\le K}N_kx^k(1-x)^{n-k}$、$c_j$／$C_j$ 显式反演与逆变换、任意整数组上 $(1-x)^{E_0}\mid M_H$ 自动整除与消失矩、$Q^\ast(x)=\sum_kN_k(x-1)^{K-k}$、$F_S=(-1)^{E_0-1}(1-x)^{E_0-1}[Q^\ast-Q]$ 与 $E_0$ 阶零点、$(Q^\ast-Q)'(1)=2N_{K-1}-KN_K$；1130 图／非退化 340 例双引擎、Fraction／整系数、sympy 符号余数 0、11 项判据 340/340、判别性 control 接受 5 正确解拒绝 10 故意错解。JSON `finiten/r2414_inversion_nogo_full.json`，日志 `logs/r2414_inversion_nogo_full.log` 与 `logs/r2414_stdout.log`。
- 口径禁令（R2414-A，§11.6）：恒等式属代数重排，增量只在 info-no-go 与 fidelity 收窄；任意整数组非图可实现，no-go 仅排除「矩层级加纯约束」方法族；$\bar g_{K-1}$ 与空腔读数比较属标度；门为 $n\le8$ 且任意组仅 3 组，全称性来自符号论证；未触及 Bethe 层 $o(n)$ 相消，未证 $(U)$／$(L)$／P1a。

### R2415-A 脚本（2026-11-14；跨模型载体平凡性审计、谱—森林恒等式、Mahler–Jensen 与零点坐标反例族）

- `r2415/bigraded_crossmodel.py` — 双分次 arboreal 森林计数 $\mathcal N_G(j,s)$ 与 $I_H$ 的判别：2245 图全 $2^m$ 森林双引擎、$(n,\mathcal N_G)$ 分组 170 组 0 组多 $I_H$。JSON `finiten/r2415_bigraded_crossmodel_full.json`，日志 `logs/r2415_stdout.log`。
- `r2416/cauchy_binet_spectral.py` — $\sum_A\lambda^{\vert A\vert}\det(\epsilon I+L_G[A])=\det(I+\lambda(\epsilon I+L_G))$ 与 all-minors 展开、谱—计数缺口；80 图 sympy 残差 0。JSON `finiten/r2416_cauchy_binet_spectral_forest.json`。
- `r2417/crossmodel_audit.py` — 平凡性审计：networkx 精确同构 1638 图／145 组 0 组多同构类；缺口渐近 $\lambda^{E_0-1}\prod\mu_j/N_K$；9 例符号验证。JSON `finiten/r2417_crossmodel_audit_full.json`。
- `r2418/mahler_jensen.py` — $\log N_K=J-S_-$（Jensen 加 Vieta），双引擎（零点模和／无根 FFT 单位圆 Riemann 和，剥离 $(1+z)^t$）30/30 一致。JSON `finiten/r2418_mahler_jensen_full.json`。
- `r2419/zero_witness_family.py` — 显式族 $(1+z/a)(1+z/b)^{K-1}$：满足全部恒等式加正系数加实根加密度约束，$\frac1n\log N_K$ 在 30 精确有理点可调（$[-3.608,0.177]$）；sympy 残差 0。JSON `finiten/r2419_zero_witness_family.json`。
- 口径禁令（R2415-A，§11.6）：恒等式属定义级重排；同构完全性仅 $n\le6$ 有限门；显式族非图可实现，属松弛 no-go，不得读作 $(L)$ 反例；浮点读数仅 `HEURISTIC` 定标；未触及 Kahn／$(L)$ 不可约核与 Bethe 层 $o(n)$ 相消；未证 $(U)$／$(L)$／P1a。

### R2420-A 脚本（2026-11-14；零点倒数平方和恒等式、低阶幂和刚性、实根族 no-go）

- `r2416/zero_point_square_sum.py` — 主门：$\sum_\ell(y_\ell+1)^2=-E_0$、边侧孪生 $\sum_\ell(Y_\ell+1)^2=-r(G)$、$p_r(y)=(-1)^rn$ 对 $r\le L$、$p_r(w)=(-1)^{r+1}E_0$、$e_k(w)=\binom{E_0+k-1}k$ 对 $k\le L$、$N_K=\binom{E_0+L}L+\sum_{k>L}e_k(w)$、显式族 $N_2$ 缺口 $D$ 的闭式 $\min D=nE_0/(2K)$ 与等根紧性；sympy 十三项符号残差 0、2309 图全 $2^n$ 双引擎、Fraction 140+96 点、全 $2^m$ 边子集 500 图、判别性 control 11/11。JSON `finiten/r2416_zero_point_square_sum.json`，日志 `logs/r2416_stdout.log` 与 `logs/r2416_zero_point_square_sum.log`。
- `r2416/imaginary_energy_probe.py` — 补充门：$\sum b_\ell^2\ge nE_0/K$ 的 mpmath dps 60 加 numpy.roots 加 sympy nroots 三引擎筛查，13 具名图 13/13；显式实根族 3 个 $(n,K)$ 点全部被拒绝。JSON `finiten/r2416_imaginary_energy.json`，日志 `logs/r2416_imag_stdout.log` 与 `logs/r2416_imaginary_energy.log`。
- 口径禁令（R2420-A，§11.6）：恒等式属 Newton–Girard 定义级重排，优先权让出；实根 no-go 只排除全实根族且限有限简单图；率级陈述条件于 $K/n\to\kappa$ 与 $s_{\min}=\Theta(\log_\kappa n)$；$k>L$ 尾部无显号证书，$(L)$ 未证；$r-E_0$ 与跨模型税的对应是构造性对照、不算精确税恒等式；未证 $(U)$／$(L)$／P1a。

### R2421-A 脚本（2026-11-15；共轭复根族 no-go、R2408-A(iii) 否证与整数性隔离）

- `r2421/conjugate_family.py` — 主门：$N_1=n,N_2=\binom n2,N_3=\binom n3$ 三约束消元为三次式、37 点共轭复根族全部满足低阶恒等式加非实根加密度约束而 $\frac1n\log N_K\in[0.167,0.483]$；构造性主动错解 48 次扰动、判别性 control 9/9。JSON `finiten/r2421_conjugate_family.json`，日志 `logs/r2421_stdout.log` 与 `logs/r2421_conjugate_family.log`。
- `r2421/rate_and_integrality.py` — 率级外推至 $n=2560$ 与 Aitken $\Delta^2$ 给 $\Lambda(0.6/0.7/0.8/0.9)=0.408/0.343/0.254/0.140$、整数性缺口（$N_4\notin\mathbb Z$）、已证恒等式清单 13 项逐条核对。JSON `finiten/r2421_rate_integrality.json`，日志 `logs/r2421c_stdout.log` 与 `logs/r2421_rate_integrality.log`。
- `r2421/degenerate_counterexample.py` — 真图反例否证 R2408-A(iii)：完全图 $K_t$（$t=4..12$）给 $\nu_n=\delta_3$ 但 $K=3<t$、$N_K=\binom t3$，3252 个 needle 图给 $N_K=1$ 且 $K<n$；正确刻画 $\nu_n=\delta_K\iff\mu_K=1\iff N_K=\binom nK$；全 $2^n$ 普查 33856 图（另存 `finiten/r2421_smin_equivalence.json`）。日志 `logs/r2421b_stdout.log` 与 `logs/r2421_degenerate_counterexample.log`。
- 口径禁令（R2421-A，§11.6）：共轭族非图可实现，属松弛 no-go，不得读作 $(L)$ 反例；$\Lambda(\kappa)$ 是 `COMPUTATIONALLY_VERIFIED` 外推、非解析定理；$K_t$ 的 $\kappa\to0$ 与 P1a 的 $\kappa\to\kappa_q$ 是不同极限，禁止迁移；整数性隔离是排除法结论、未给充分性证书；未证 $(U)$／$(L)$／P1a。

### R2422-A 脚本（2026-11-15；谱—pf 跨模型税的精确 Bernstein 有限和）

- `r2422/bernstein_tax_identity.py` — 主门：$\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=(1+\lambda)^{E_0}\frac{\hat Q(p)}{Q(p)}$（$p=\frac{\lambda}{1+\lambda}$），$\hat Q$ 系数为 all-minors 主子式 $\tau_k$（全 $2^m$ 边子集引擎加 sympy $\det(I+wL)$ 独立对撞）；14 具名图乘 7 个有理 $\lambda$ 共 98 精确 Fraction 点零残差；渐近 $\lambda\to\infty$ 收敛到 $\prod_{j\ge2}\mu_j/N_K$ 10/10；$n$ 次 Bernstein 升次后 $\hat Q-Q$ 逐系数非负 0/14（系数级证书判死）；圈族 $\frac1L\log(\hat Q/Q)\to\log\frac{3+\sqrt5}{4}=0.269276469559261586$ 与 R2366-A(iv) 逐位命中（$L\le3200$，误差 $1.72\times10^{-40}$）；判别性 control 10/10。JSON `finiten/r2422_bernstein_tax.json`，日志 `logs/r2422_stdout.log` 与 `logs/r2422_bernstein_tax.log`。
- 口径禁令（R2422-A，§11.6）：主恒等式属变量替换加 Bernstein 变换的定义级重排，增量在渐近 $\to$ 精确、$\tau_k$ 口径识别、系数级 no-go 与闭合式；$\tau_k$ 不是无根森林 $I_k$（R2000-A）；圈族 $E_0=0$、$Q\equiv1$，$\log\frac{3+\sqrt5}{4}$ 不得外推为一般图税；$Z_B$ 未出现，$\sigma_B$ 未闭合；未证 $(U)$／$(L)$／P1a。


### R2423-A 脚本（2026-11-15；分层横截复形同调、首个负号的 0 维承载与三条 no-go）

- `r2423/crosscut_homology.py` — 主门：$C_j=-\tilde\chi(\Delta_j)$、$c_j=\sum_{\vert S\vert=j}\mu_L(\hat0,S)$、$\mu_L(\hat0,S)=\tilde\chi(\Gamma_S)$、全局 $\mu_{L^+}(\hat0,\hat1)\equiv0$；sympy 符号残差 0、Fraction、全 $2^m$ 枚举对并半格 Möbius、$\mathbb Q$ 边界矩阵秩。JSON `finiten/r2423_crosscut_homology.json`。
- `r2423/crosscut_gate.py` — 独立复核与判别性 control：sympy `Matrix.rank` 独立 Betti、相对同调层、11 项 control（含 2 项同源 mutation）、三条 no-go 显式见证。JSON `finiten/r2423_crosscut_gate.json`。
- 口径禁令（R2423-A，§11.6）：$C_j=-\tilde\chi(\Delta_j)$ 与全局 $\mu\equiv0$ 属定义级重排；Rota／Hall／Greene／Babson–Hersh 为库外先例格式、优先权让出（E-28）；三条 no-go 只排除所列具体路线；率级陈述条件于 $K/n\to\kappa$；未证 $(U)$／$(L)$／P1a。

### R2424-A 脚本（2026-11-15；规范离散 Morse 匹配、临界胞腔有限显号和与率级必要条件）

- `r2424/morse_critical.py` — 主门：按见证掩码全序的初等坍缩匹配、$C_j=N_{\rm even}-N_{\rm odd}$、Morse 界 $\sum_k\tilde\beta_k\le\#\mathrm{Crit}$、Forman 有向图无环检验、率定位引理接 $\max_j\#\mathrm{Crit}\ge e^{n\varphi(j_0/n)-O(\log n)}$；三条 no-go 精确见证与 8 项判别性 control。JSON `finiten/r2424_morse_critical.json`。
- 口径禁令（R2424-A，§11.6）：有限显号和与 $\vert C_j\vert\le\#\mathrm{Crit}$ 属 Forman 定理加 Euler 交错的定义级重排；$0.7076$ 压缩比是 $n\le7$ 有限门 `HEURISTIC`；率级必要条件条件于 $(L)$ 与接触、不得循环读作 $(L)$ 已证或已否；三条 no-go 只排除具体对合／锥点／规范匹配族；未证 $(U)$／$(L)$／P1a。


### R2425-A 脚本（2026-11-15；Abel 全支撑、非负载体率级 no-go 与退化类口径）

- `r2425/rate_nogo.py` — 主门：$w_j=\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom nK$ 的完整支撑 $j=0..n-1$（$w_K=\binom nK^{-1}>0$）、$\mu_K=\sum_jC_jw_j$、$\sum_jA_jw_j\ge1-\kappa$ 非负载体 no-go、$104$ 例 $\mu_K=1$ 退化类单列、sympy 符号残差 0 与 12 项判别性 control。JSON `finiten/r2425_rate_nogo.json`。
- 口径禁令（R2425-A，§11.6）：$\mu_K\le\sum_jA_jw_j$ 是三角不等式（平凡）；no-go 只排除非负载体绝对值上界形态；率级陈述条件于 $K/n\to\kappa$；截断 $j<K$ 的 Abel 求和已由 D-375 判死；未证 $(U)$／$(L)$／P1a。

### R2426-A 脚本（2026-11-15；二项核率对偶与相消深度）

- `r2426/rate_duality.py` — 主门：$L(\alpha)+\Phi(\alpha)\equiv0$（导数互为相反数、初值 0）、$\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$、$\frac1n\log w_{\alpha n}=-\varphi(\alpha)+O(\frac{\log n}{n})$、$\varphi(\kappa)=H(\kappa)$；mpmath dps 50 的 loggamma 在 $n\le10^4$ 的 36 点 Stirling 误差、精确 Fraction 的 $522$ 记录 Abel／$T_n$ 门、10 项判别性 control。JSON `finiten/r2426_rate_duality.json`。
- 口径禁令（R2426-A，§11.6）：率恒等式属 Stirling 加二元熵的定义级重排；大 $n$ 点是解析 Stirling 而非 ER 抽样；$n\le7$ 相消比仅 `HEURISTIC`；单侧率估计 no-go 只排除只控 $\max\vert C_j\vert$ 或只控 $\max w_j$；未证 $(U)$／$(L)$／P1a。

### R2427-A 脚本（2026-11-15；二项反演逐层零和与主次靶重估）

- `r2427/binomial_layer.py` — 主门：$\Sigma_k=\binom{n-k}{K-k}(1-1)^{K-k}=\delta_{k,K}$、$\mu_K=\frac1{\binom nK}\sum_kN_k\Sigma_k=\frac{N_K}{\binom nK}$、每个 $k<K$ 层贡献精确为 0、跨层双侧配对为坐标伪影的形式化 no-go；sympy 因子残差 0、$54$ 个 $(n,K)$ 精确枚举、$522$ 记录四引擎、显式见证 $[4,-12,12,-4]$。JSON `finiten/r2427_binomial_layer.json`。
- 口径禁令（R2427-A，§11.6）：$\Sigma_k=\delta_{k,K}$ 是 $(1-1)^m$ 定义级恒等式，$\mu_K=N_K/\binom nK$ 是定义重述；no-go 只排除跨层双侧配对，不排除 $N_k$ 坐标内新证书或跨模型载体；不得由门全绿或定义重述循环读出 $(L)$ 已证；R2423–R2426 只降级为诊断工具、未被推翻；未证 $(U)$／$(L)$／P1a。
### R2428-A 脚本（2026-11-16；$h$-向量刚性、符号结构与载体角色）

- `r2428/rigid_power_sums.py` — 主门：$h_j=\binom{E_0+j-1}{j}$（$j<s_{\min}$）、$h_{s_{\min}}=\binom{E_0+s_{\min}-1}{s_{\min}}-w_{s_{\min}}$、$N_K$ 内点分解、24 点松弛族形式化 no-go、跨模型税 $[w^1]\hat Q/Q=2m-2n+K$；sympy $s=3..9$ 残差 0、20 非退化图四引擎对撞、9 错解各 14 例拒。JSON `finiten/r2428_rigid_power_sums.json`。
- `r2428/hvector_sign.py` — 伪森林单纯复形的 $h$-向量符号普查：52 实例 38 例含负分量、变号次数可达 3、ULC 51/52 但含负时平凡。JSON `finiten/r2428_hvector_sign.json`。
- `r2428/carrier_roles.py` — 双侧载体角色精确判定：54 精确有理点上 $\Sigma_n-\mathcal L_n-\mathcal U_n=\frac1n\log N_K$ 残差 $\le10^{-60}$，$\lambda=10^{19}$ 上 $\mathcal L_n\equiv0$、义务全在 $\mathcal U_n$。JSON `finiten/r2428_carrier_roles.json`。
- 口径禁令（R2428-A，§11.6）：恒等式属二项反演投影、不提供独立杠杆；$h$-向量非负性与单负块两条路线已否证；GAP-11 义务定位已修正为 $\mathcal U_n$ 饱和；空腔 $\beta^\ast$ 不入链；未证 $(U)$／$(L)$／P1a。
### R2429-A 脚本（2026-11-16；正温 pf 配分函数次可加证书与插值方向）

- `r2429/subadditive_cert.py` — 主门：逐系数 $d_j\ge0$ 的显号证书（51 划分实例、三引擎对撞、7 错解拒绝）、$\lambda\in\{1,2,10,10^6\}$ 精确 Fraction 值级次可加、固定 $n=6,M=6$ 跨边 $t=0..6$ 的 $\mathbb E\log I_G$ U 型否证。JSON `finiten/r2429_subadditive_cert.json`。
- 口径禁令（R2429-A，§11.6）：$I_G\le(1+\lambda)^n$ 是 $\Pr[\mathrm{pf}]\le1$ 的平凡事实，逐系数定号与 $d_j$ 组合计数才是增量；U 型读数只在 $n=6$ 成立、不得外推或读作 BGT 整族判死；F11 仅修正判死理由、零温 EXCLUDED 结论不变；P1b 路线是 CONDITIONAL（GAP-99），pf 配分函数无局部因子乘积是移植关键障碍；E-31 标 VERIFIED、E-32 标 UNVERIFIED 且原文排除 ER；未证 $(U)$／$(L)$／P1a。
### R2430-A 脚本（2026-11-17；极小非 pf 见证完全分类、精确标号普查与 $s_{\min}$ 锐下界）

- `r2430/witness_class.py` — 主门：$\mathcal W=\mathrm{Theta}\cup\mathrm{Dumbbell}\cup\mathrm{Figure8}\cup\{K_4\}$ 的完全分类、$\delta(W)\ge r$、$r\in\{2,3\}$；$n\le6$ 全标号连通图穷举 1082 见证（theta 796／figure8 195／dumbbell 90／$K_4$ 1），并查集分量判定与 2-核剥叶双引擎对撞，4 错解拒绝。JSON `finiten/r2430_witness_class.json`。
- `r2430/witness_census.py` — 精确标号普查闭式（theta $\ell!/(2\prod\mathrm{mult}!)$、figure8／dumbbell $\ell!/4$ 或 $\ell!/8$、$K_4$ 仅 $\ell=4$）与诱导一阶矩；三引擎（暴力边集 $\ell=4..7$、路装配构造 $\ell=4..6$、闭式 $\ell=4..8$）逐族零失配，$L_2=6,85,990,11340,134400$；mpmath dps 60 阈值定位与 Markov 下界表。JSON `finiten/r2430_witness_census.json`。
- `r2430/smin_calibration.py` — 口径分离：$\min\{\vert B\vert:e(B)>\vert B\vert\}=s_{\min}$ 在 34336 图零失配，但两族一阶矩比值 $2.5671/6.9567/19.8204/58.6832$（$n=48,c=3,\ell=5..8$，精确 Fraction）；$L_2(\ell)\le\ell!\ell^2$ 与 $\sum_{\ell\le L}\mathbb E[W_\ell]\le cL^3n^{-\varepsilon}$ 在 $c=3,4,6,10$ 乘 $n=10^4..10^{12}$ 乘 $\varepsilon=0.1,0.2,0.3$ 全部成立。JSON `finiten/r2430_smin_calibration.json`。
- 口径禁令（R2430-A，§11.6）：分类与最小度引理属初等图论，增量须表述为「pf 见证口径下的完全分类加精确普查加锐下界」；$\ell\ge8$ 未跑独立暴力；whp $s_{\min}\ge(1-o(1))\log_c n$ 严格；上界由 R2431-A 的两矩补上（GAP-100 已闭），本条只保留下界与普查；下界方向对 R2428-A(v) 前缀上界无用；R2189-A 的 $s_0$ 只是 $s_{\min}$ 的下界；未证 $(U)$／$(L)$／P1a。
### R2434-A 脚本（2026-11-21；顶层有根税与可能性空间坍缩）

- `r2434/rooting_tax_top.py` — R2434-A 顶层有根税定标：全 $2^n$ 子集向量化 $e(A)$ 加子集极大 zeta 判 pf，$R_K=\sum_{\mathcal A_K}\prod_C\vert C\vert$；14 实例（$n=16..24$、$c=2,3,4$）给 $\frac1n\log(R_K/N_K)=0.130$–$0.195$ 且不随 $n$ 衰减。JSON `finiten/r2434_rooting_tax_top.json`。

### R2431-A 脚本（2026-11-21；$s_{\min}$ 上界、$(L)$ 瓶颈前移与极小见证引理）

- `r2431/smin_upper.py` — 全局两矩门：$g$-圈计数均值 $(n)_g p^g/(2g)$、条件化完成数 $\mathbb E X_\alpha=g(g-1)(n-g)_{m-1}p^m$、有完成的图比例、抽路径后并集精确 $s_{\min}\le g+m-1$；$n\in\{400,900,2000,4000\}$ 乘 $c\in\{2,3,4\}$ 共 12 点。JSON `finiten/r2431_smin_upper.json`。
- `r2431/path_lemma.py` — 载荷引理单点门（判别性）：固定植入 $g$-圈与固定端点对，$\mathbb E N$ 解析式比值 $0.92$–$1.19$；过散常数 $\mathbb E N^2/(\mathbb E N)^2$ 收敛到 $(c/(c-1))^2$（实测 $c=3$ 为 $2.09/2.19/2.26$、$c=4$ 为 $1.77/1.89$、$c=2$ 为 $3.79/4.60$），否证"per-pair 集中"。JSON `finiten/r2431_path_lemma.json`。
- `r2431/smin_exact.py` — 精确 $s_{\min}=\min\{\vert B\vert:e(B)>\vert B\vert\}$（剪枝 $\delta_B\ge2$）与 $\lceil1.5\log_c n\rceil+2\log_c\log n+1$ 的有限 $n$ 对照；$n=12..36$、$c=2,3,4$ 各 8 seed，唯一越界 $n=12,c=3$（机制前提失效，登记非反例）。JSON `finiten/r2431_smin_exact.json`。
- `r2431/hvector_prefix.py` — $h$-公式门：$j<s_{\min}$ 时 $h_j=\binom{E_0+j-1}j$、$h_{s_{\min}}=\binom{E_0+s_{\min}-1}{s_{\min}}-w_{s_{\min}}$，$n\le12$ 的 30 个非退化实例零违例。JSON `finiten/r2431_hvector_prefix.json`。
- `r2431/bernstein_identity.py` — R2432-A 落阶恒等式门：$\sum_j(j)_mh_j=\frac{K!}{(K-m)!}(\Delta^m\hat N)_{K-m}$（$m=1..4$，21 实例零违例），$m=1$ 即 $\sum_jjh_j=KN_K-N_{K-1}$。JSON `finiten/r2431_bernstein_identity.json`。
- 口径禁令（R2431-A，§11.6）：(ii) 是初等图论记账、族分类沿用 R2430-A；(iii) 的两矩是标准方法，新内容在"$\mathbb E Z\to\infty$ 吸收同圈常数过散"（per-pair 与 per-cycle 完成概率只到 $1/C_c$，**不**趋于 1）；(v) 的有限 $n$ 读数不构成渐近证据；(vii) 的 $e^{O((\log n)^2)}$ 界不足以判 $(L)$；未证 $(U)$／$(L)$／P1a。

### R2462-A 脚本（2026-11-25；桶级 tau 的规范后缀单射与库外九篇迁移判决）

- `r2462/suffix_injection.py` — 桶级分裂枚举与类判定（有序分裂按多重度分配去重）、Phi 与 tau=2(A-B) 恒等式、w-侧规范后缀映射；n<=4 全 mult<=2 穷举，landing 与碰撞统计。JSON `r2462/r2462_suffix_injection.json`。
- `r2462/wside_extended.py` — 主门：n<=6、mult<=2、m<=10、全部 u<w 三元组共 41442 记录、138676 个 B* 对；w-侧有效 133217、blocked 5459、landing 违例 0、碰撞 0；tau>=0 全域零违例。JSON `r2462/r2462_wside_extended.json`。
- `r2462/two_sided_rule.py` — 对称化 no-go：w-侧加镜像 v-侧后 217 记录出现碰撞（最大纤维 74），另 1319 例 v-侧 badland（合并 U 与 V），证明两侧朴素并置不保单射。JSON `r2462/r2462_two_sided.json`。
- `r2462/suffix_injection_large.py` — 早期扩展门（n<=6 命名图与随机 mult），与主门同结论。JSON `r2462/r2462_suffix_injection_large.json`。
- 口径禁令（R2462-A，§11.6）：(x) 的纸面部分只到 PROOF_CANDIDATE（F' 森林、u!~v、v!~w、cl(F')!=n 逐条可查）；(xii) 的零碰撞是有限门事实，单射的纸面重构引理未证；blocked 3.94% 的第二规则未给；n<=6 与 mult<=2 不得外推；库外九篇数学结论全部 UNVERIFIED，只迁移 certificate/verification 格式，不入证明链、不写判死清单；未证 K／(L)／P1a。

### R2463-A 脚本（2026-11-26；终端投影格 no-go 与库外六篇迁移判决）

- `r2463/terminal_projection_no_go.py` — 反例门：五元终端划分格 {n,a,b,c,e} 上 cl(F) vee cl(G)=e 不成立；n<=4、mult<=2 的 4008 个 (alpha,终端) 记录中 576 个 join 违例，最小见证 K_{1,3}（中心 0，终端 1,2,3，F={03}，G={01,02}：cl(F)=n、cl(G)=a、join=a）。原因：终端投影遗忘共享非终端顶点。
- `r2464/r2464_bucket_gate.py` — 主门：桶级后缀映射单射性（定理 A）、阻塞两型、七族规则碰撞 no-go、纯移动 no-go（定理 B）。n<=5 全域 402618 桶：后缀映射有效 107787、碰撞 0、落点违例 0；阻塞 11328（repW 11028、repN 300）；FG／BG／EX 各 780 碰撞、LERW／firstW／SP-bfslex／SP-dfslex 各 480；游走简单路邻接 210 桶无饱和匹配、420 阻塞源候选全落 Im(sigma)；见证 5 点 6 边、最大匹配 4<6。判别性 control：朴素整后缀 11328/11328 拒绝、错误 A 定义 136236 桶检出、独立位掩码引擎 4008 桶逐分裂相等。JSON `decycling_results/finiten/r2464_bucket_pure_move_nogo.json`。
- `r2464/r2464_core.py` — 桶级分裂引擎（多图、终端类、B* 真路、后缀数据、移动）。
- `r2464/r2464_bip.py`、`r2464/r2464_rules_test.py`、`r2464/r2464_rules_test2.py`、`r2464/r2464_rules_test3.py`、`r2464/r2464_rules_test4.py`、`r2464/r2464_matching_test.py` — 主门依赖的规则实现与匹配引擎（简单路候选、FG／BG／firstW、SP 两种并列规则、EX、LERW、Kuhn 最大匹配）。
- `r2464/r2464_section_test.py` — 诊断：最大移动回退截面在 n=5 抽样 532 图 19968 桶上 5 源无原像、161 源仅并列。JSON `decycling_results/finiten/r2464_section_test.json`。
- `r2464/doc_update_r2464.py` — 文档写入脚本（备份加单次原子脚本加锚点断言）。
- 口径：该门只否证"五元终端格上的原子对重写／Möbius 约化"，不否证任何全顶点计数路线；D2（twin-exchange 轨道加权检验）待做；库外六篇全部 UNVERIFIED，只迁移 M1–M6 证书／验证格式，不入证明链、不写判死清单；未证 K／(L)／P1a。

### R2466-A 脚本（2026-12-06；Hamming 熵阈值与交错区分隔）

- `r2466/key_gates.py` — 独立 DSU／逐分量边数复核：$d=4,\beta=1,\nu_{\rm cyc}=2$ 的 8 点显式图；小于 4 的删集 0、36 个极小见证、不交见证对 0、4 条不交 $S$–$T$ 边。JSON `decycling_results/finiten/r2466_delta_packing_witness.json`。
- `r2466/hamming_entropy.py`、`beta_packing.py`、`true_cycle_packing.py`、`per_pair_beta.py` — 球覆盖熵阈值、见证 packing、真简单环 packing 与逐最优对扫描；日志 `logs/r2466_*.log`。
- `r2466/exact_separator.py` — $H=G-(B\cap B')$ 上 $S$–$T$ 分隔数至少 $d$ 的精确核验。
- `r2466/graph_realization_ilp.py`、`critical_hypergraph_ilp.py` — 图实现与抽象横贯的 0–1 判定；第一版图 ILP 符号错误已修正并用 $d=3$ 已知实例回归，旧空图解作废。
- 口径：$d=o(n)$ 已足以给 $\log N_K=o(n)$；$d\le3\beta$ 与 $d\le2\beta+1$ 被显式图反例否证；$d\le\nu_{\rm cyc}+2$ 仅为有限门候选；标准 EP 的 $O(\nu\log\nu)$ 不足以推出 $(L)$；未证 $(L)$／P1a。

### R2471-A 脚本（2026-12-11；总圈秩半界与奇秩块匹配税）

- `r2471/verify_block_match_bound.py` — 主门：$E_0(G)\le\sum_C\lfloor r(C)/2\rfloor$ 与块匹配公式；$n\le6$ 连通图全穷举加 $n\le12$ 随机共 28744 例零违例，742 个朴素块级反例；control 接受 $K_4,K_{3,3}$ 与三圈路径，拒绝 figure-eight 漏税式 0。JSON `decycling_results/finiten/r2471_block_match_bound_gate.json`。
- `r2471/verify_rank_half_bound.py` — 独立总圈秩门：28338 例零违例；JSON `decycling_results/finiten/r2471_rank_half_bound_gate.json`。
- `r2471/verify_marked_tree_pairing.py` — 标记块树配对税门：$n\le6$ 全部 Prüfer 树与全部非空标记集共 85787 例零违例；JSON `decycling_results/finiten/r2471_marked_tree_pairing_gate.json`。
- `r2471/test_avgdeg_bound.py` — 平均度候选反例门：$K_7-e$ 上 $r=14,\mu=40/7$ 给候选上界 3而精确 $E_0=4$；JSON `decycling_results/finiten/r2471_avgdeg_bound_gate.json`。
- `r2471/core_rank_threshold.py`、`block_threshold.py`、`threshold_fraction.py`、`block_potential_greedy.py` — 块／度阈值上界探针；只作机制诊断，未改进现行 ER 窗口。
- 口径：R2471-A 为 PROOF_CANDIDATE；总圈秩半界弱于现行 $u_\infty$，不证明 P1a；块树配对构造仍待独立审计。

### R2472-A 脚本（2026-12-11；固定模式稀疏、非秩 cut 与拓扑子式）

- `r2472/verify_pattern_sparsity.py` — 固定 $v,e$ 模式在 $\mathbb G(n,c/n)$ 的期望拷贝 $O(n^{v-e})$；sympy 32 个参数点与树／单圈／双圈 control 的归一化极限比全为 1。JSON `decycling_results/finiten/r2472_pattern_sparsity_gate.json`。
- `r2472/verify_nonrank_cut.py` — 六点分数点满足全部 64 个子集秩约束，却违反 $x_0+2x_1+2x_2+x_3+x_4\le5$；56 个伪森林精确枚举，错误右端 4 被拒。JSON `decycling_results/finiten/r2472_nonrank_cut_gate.json`。
- `r2472/cg_triple_cuts.py` — 三电路 rank-1 CG cut 生成器；在六点控制图上复现 $11/2>5$。JSON `decycling_results/finiten/r2472_cg_triple_cuts.json`。
- `r2472/verify_topological_cuts.py` — 细分保持 $E_0$ 的 218493 次精确门；$K_{3,3}$ 与细分均 $E_0=2$。JSON `decycling_results/finiten/r2472_topological_cut_gate.json`。
- `r2472/lp_floor_extend_large.py`、`lp_floor_milp.py`、`lp_residual_structure.py` — LP floor-set 扩展与残差 MILP 诊断；有限样本，不作渐近结论。
- 口径：固定有限循环模式 cut 对 ER 率级无效；R2472-A 不证明 P1a，下一步须 $\Theta(n)$ 支撑或率级 global cut。

### R2473-A 脚本（2026-12-11；rank-1 电路打包 CG 屏障）

- `r2473/verify_cg_packing_barrier.py` — 主门：负载恒等式、$K_{3,3}$ 六电路 $lambda=1/5$ 打包、十四点有理打包与真电路 LP 可行点；JSON `decycling_results/finiten/r2473_cg_packing_barrier_gate.json`。
- `r2473/true_circuit_lp.py` — 真电路 LP（全部极小非伪森林约束）与精确 $K$ 对照；JSON `decycling_results/finiten/r2473_true_circuit_lp.json`。
- `r2473/circuit_packing_control.py` — 十四点控制的最大分数电路打包值 $2$；JSON `decycling_results/finiten/r2473_circuit_packing_control.json`。
- `r2473/rank2_closure_control.py`、`subset_packing_control.py` — 极小子集 cut 闭包与七点子集打包 $4/3$；JSON `decycling_results/finiten/r2473_rank2_closure_control.json`、`r2473_subset_packing_control.json`。
- 口径：不交支撑 rank-1 打包 cut 总赤字 $O(n/\log n)$，不能证明 P1a；加权、重叠、higher-rank CG cut 仍开放。

### R2474-A 脚本（2026-12-11；动态删除记账与分量税）

- `r2474/verify_deletion_accounting.py` — 主门：$sum_i(d_i-k_i)=r(G)-r(G-S)$ 的 $137375$ 个删除序列、$Psi$ 上界穷举、双三角与双 theta 分量税 control。JSON `decycling_results/finiten/r2474_deletion_accounting_gate.json`。
- `r2474/psi_greedy.py`、`retention_rank_bound.py`、`spanning_tree_cover.py`、`independent_repair.py` — 超额势、度保留、生成树覆盖与独立集修复的诊断探针；均未改进现行 ER 窗口，不作证明链输入。
- 口径：R2474-A 为正面守恒律与构造势函数；$Psi$ 界弱于现行 $u_\infty$，不证明 P1a。

### R2475-A 脚本（2026-12-11；仙人掌精确块树 DP）

- `r2475/cactus_dp.py` — 主门：割点保留／删除与块父接口状态、圈块首删点扫描；$3000$ 个随机仙人掌零失配，路径 $b=2..5$ 与五星 control 全命中。JSON `decycling_results/finiten/r2475_cactus_dp_gate.json`。
- `r2475/verify_cactus_exhaustive.py` — networkx 图集全部 $103$ 个连通仙人掌独立穷举零失配；JSON `decycling_results/finiten/r2475_cactus_exhaustive_gate.json`。
- 口径：R2475-A 为 PROOF_CANDIDATE；只覆盖仙人掌，未迁移到 ER 复杂巨块，不证明 P1a。

### R2476-A 脚本（2026-12-11；超额势精确变分恒等式）

- `r2476/verify_variational_identity.py` — 主门：$E_0=\min_A(n-\vert A\vert+\Psi(G[A]))$ 的 $1076$ 个连通图；三圈路径 control 接受 $\Psi$、拒绝 $r/2$。JSON `decycling_results/finiten/r2476_variational_identity_gate.json`。
- `r2476/verify_psi_submodularity.py` — $\Psi$ 次模性图集门：$996$ 图、$14457492$ 子集对零违例；JSON `decycling_results/finiten/r2476_psi_submodularity_gate.json`。
- `r2476/psi_structured_search.py`、`search_psi_nonsubmodular.py`、`evolve_psi_nonsubmodular.py` — 非次模显式见证搜索；当前只到诊断，未找到见证，不作证明链输入。
- 口径：R2476-A 为精确变分表示；若 $\Psi$ 全局次模则伪森林删除落入 P，故该路线有 NP-hard 复杂度障碍。P1a 未证。

### R2477-A 脚本（2026-12-11；全局密度 LP 与认证边界）

- `r2477/verify_density_lp_small.py` — 主门：$996$ 个连通图集图的完全密度 LP，最大 integrality gap $1.375$；$K_4-e$ control $K=3$、LP $3.5$。JSON `decycling_results/finiten/r2477_density_lp_atlas.json`。
- `r2477/vertex_density_construct.py` — floor 集独立 DSU 验证与贪心扩展；$n=100,200$ 分别得可行伪森林 $84,169$ 点。JSON `decycling_results/finiten/r2477_density_construct.json`。
- `r2477/vertex_density_lp.py`、`density_lp.py` — 启发式 cut 生成与分离诊断；受限 LP 值超过可行构造，未配平，不作严格下界。
- 口径：R2477-A 给全局密度松弛的整数刻画；完全分离或 primal–dual 配平仍 OPEN，P1a 未证。

### R2478-A 脚本（2026-12-11；ER 期望密度的分割模连续性与插值 no-go）

- `r2478/verify_splitting_modulus.py` — 主门：不交并加性、单边／单顶点 Lipschitz 的确定性分割比较；$n\le6$ 全图与全划分穷举、sympy 耦合残差、Fraction 精确核对、漏跨边代价与“模连续性推出收敛”判别性 control。JSON `decycling_results/finiten/r2478_splitting_modulus_gate.json`。
- 口径：证明期望密度的两点模连续性；显式有界非收敛序列满足同一界，故不以该界宣称 $\mathbb EK/n$ 极限存在，也不证明 P1a。

### R2479-A 脚本（2026-12-11；完整 PFDS LP 的完全图值与块余量反例）

- `r2479/verify_full_lp_counterexample.py` — 精确门：完全图对称 LP 闭式、$n=3..10$ 精确有理复核、七点反例 $28/5$ 对 $K=5$、块余量 $4/7$ 与判别性 control。JSON `decycling_results/finiten/r2479_full_lp_counterexample_gate.json`。
- `r2479/twopt_cuts_probe.py` — 正确口径的所有权＋2PT-cover cut 诊断；有限 ER 读数仅作筛查。JSON `decycling_results/finiten/r2479_twopt_cuts_probe.json`。
- `r2479/lp_integer_gap_probe.py` — 受限 LP 与 MILP 的有限间隙诊断；不作率级证据。JSON `decycling_results/finiten/r2479_lp_integer_gap_probe.json`。
- 口径：R2479-A 否证锐 $C=1$ 块余量界，不证明 P1a；有限 LP／MILP 值不得入渐近证明链。

### R2480-A 脚本（2026-12-11；2-退化块间隙与 ER c=3 紧性）

- `r2480/verify_degenerate_gap.py` — 主门：$n\\le6$ 全部 2-退化图的块间隙、叶点／度 2 归纳步、七点紧例、$c=3$ 核结构筛查与 $b_2-1$ control。JSON `decycling_results/finiten/r2480_degenerate_gap_gate.json`。
- 口径：证明 $K=LP^*+O(\\log^2n)$ whp（$c=3$），不识别 $LP^*/n$ 的极限，不证明 P1a。

### R2481-A 脚本（2026-12-11；度 1／度 2 精确级归约）

- `r2481/verify_series_reduction.py` — 主门：度 2 抑制的符号变量投影、有理等价、$n\\le5$ 全图精确 $K$／LP 差、七点图与判别性 control。JSON `decycling_results/finiten/r2481_series_reduction_gate.json`。
- 口径：证明 $K,LP^*$ 在删叶／抑制度 2 点时各减 1；不识别约化最小度 3 多重图的 LP 极限，不证明 P1a。

### R2482-A 脚本（2026-12-11；菱形环 LP 间隙族）

- `r2482/verify_diamond_cycle.py` — 主门：对称 LP 原始／对偶 $7/3$、$q=3..6$ 全子集与计数不等式、$q=7..10$ MILP、$\\Delta/2$ 反例 control。JSON `decycling_results/finiten/r2482_diamond_cycle_gate.json`。
- 口径：证明 $\gamma(D_q)=q/3$，否证最大度／树宽单独取整；不证明 P1a。

### R2483-A 脚本（2026-12-11；三连通菱形环加链）

- `r2483/verify_augmented_diamond.py` — 主门：对称 LP 原始／对偶 $13/6$、$q=3..6$ 全子集、三连通／平均度检查、$q=7,10,13$ MILP 与 $\\bar d-2$ control。JSON `decycling_results/finiten/r2483_augmented_diamond_gate.json`。
- 口径：证明三连通、平均度 4 时 $\gamma=q/6$ 无界；不证明 P1a。

### R2484-A 脚本（2026-12-11；团和粘合间隙税）

- `r2484/verify_gluing_gap.py` — 主门：$n\\le5$ 全部图与合法团和、$K$／LP 中间界、$3k$ 税恒等式、严格反向 control。JSON `decycling_results/finiten/r2484_gluing_gap_gate.json`。
- 口径：粘合税引理仍成立；$\Gamma_\Delta$ 有限性已由 R2485-A 否证，不证明 P1a。

### R2485-A 脚本（2026-12-11；循环图四次幂间隙族）

- `r2485/verify_cycle4_gap.py` — 主门：对称 LP $4q/7$、179 个 de Bruijn 简单圈 Exact Fraction、$K=\\lfloor3q/7\\rfloor$ 基式／归纳、八连通与扩张诊断。JSON `decycling_results/finiten/r2485_cycle4_gap_gate.json`。
- 口径：否证 $\\Gamma_\\Delta$ 有限性及连通度／最大度单独取整；不证明 P1a。

### R2486-A 脚本（2026-12-11；块扩张线性间隙）

- `r2486/verify_block_expander.py` — 主门：$C_{40}^4$ 块、四正则扩张图、边界置零 LP 可行解、$K\\le17q$ 与 $\\gamma\\ge13q/7$。JSON `decycling_results/finiten/r2486_block_expander_gate.json`。
- 口径：否证单尺度扩张界；不证明 P1a。

### R2487-A 脚本（2026-12-11；高 girth 桥链线性间隙）

- `r2487/verify_high_girth_chain.py` — 主门：显式 30 点三正则 girth-5 块、半整数 LP、八点删除森林证书、$q=2..4$ 桥链。JSON `decycling_results/finiten/r2487_high_girth_chain_gate.json`。
- 口径：否证最大度＋girth 单独取整；不证明 P1a。

### R2488-A 脚本（2026-12-11；细分笼桥链局部树似反例）

- `r2488/verify_subdivided_cage_chain.py` — 主门：Balaban 10-cage Graph6、半整数 LP、18 点删除、$s=2..4$ 细分与 $q=2,3$ 桥链。JSON `decycling_results/finiten/r2488_subdivided_cage_chain_gate.json`。
- 口径：否证局部树似间隙界；不证明 P1a。

### R2489-A 脚本（2026-12-11；Tutte 12-cage 零边界桥链）

- `r2489/verify_tutte12_chain.py` — 主门：Tutte 12-cage Graph6、半整数 LP、32 点删除、$q=2..4$ 桥链与 $g(3)\\ge13$。JSON `decycling_results/finiten/r2489_tutte12_chain_gate.json`。
- 口径：证明 girth-12 正间隙块；GAP-109 已由 R2490-A 否证。

### R2490-A 脚本（2026-12-11；正则图 LP 闭式）

- `r2490/verify_regular_lp.py` — 主门：正则 LP 符号证书、$d=3..8$ 对照、三次半整数地板、短圈期望。JSON `decycling_results/finiten/r2490_regular_lp_gate.json`。
- 口径：否证 GAP-109；不证明 P1a。

### R2491-A 脚本（2026-12-11；完全二部图 LP 闭式）

- `r2491/verify_bipartite_lp.py` — 主门：sympy 聚合 LP、$2\\le a\\le b\\le8$ 完整 LP 与全子集 $K$、度地板 control。JSON `decycling_results/finiten/r2491_bipartite_lp_gate.json`。
- 口径：证明 $\\gamma(K_{a,b})=1/(\\max(a,b)-1)$（$M\\ge3$）；不证明 P1a。

### R2492-A 脚本（2026-12-11；Heawood 三端口小块扩张）

- `r2492/verify_heawood_expander.py` — 主门：Heawood 半整数 LP、三端口、$q=4,8,12$ 三正则扩张块图与 $\\gamma=q/2$。JSON `decycling_results/finiten/r2492_heawood_expander_gate.json`。
- 口径：否证“度混合＋无大块”；不证明 P1a。

### R2493-A 脚本（2026-12-11；对偶级归约与度对负载 no-go）

- r2493/probe_series_load.py — 度对均场 LP、区间对偶、Poisson 尾校正与有理对偶证书。
- r2493/finalize_r2493.py — 符号链恒等式、SymPy 精确有理独立引擎、证书复跑、原子文档更新与总检。
- JSON decycling_results/finiten/r2493_degree_pair_dual_certificate.json 与 decycling_results/finiten/r2493_gate.json。
- 口径：排除 ER $c=3$ 的度对负载坐标，不声称真实图 LP 最优值或 P1a 已证。

### R2494-A 脚本（2026-12-11；$(d,m)$ 类型负载 no-go）

- r2494/typed_meanfield.py — 类型分布、帽感知割与精确收益／梯度。
- r2494/typed_sampled_certify.py — $K=10$ 采样割 LP、矩阵与对偶缓存。
- r2494/certify_cached.py — 尾一致重求解、90 位区间对偶与 Poisson 尾校正。
- r2494/finalize_r2494.py — 精确双引擎、control、原子文档更新与总检。
- JSON decycling_results/finiten/r2494_typed_dual_certificate_k10.json 与 decycling_results/finiten/r2494_gate.json。
- 口径：排除 ER $c=3$ 的 $(d,m)$ 类型坐标，不声称真实图 LP 最优值或 P1a 已证。

### R2495-A 脚本（2026-12-11；自由边界树消息 no-go）

- r2495/tree_message_probe.py — 无限正则树归一化消息固定点筛查。
- r2495/tree_policy_probe.py — 自由边界策略迭代筛查。
- r2495/finalize_r2495.py — 常数负载相／零固定点精确门、原子文档更新与总检。
- JSON decycling_results/finiten/r2495_gate.json。
- 口径：排除自由边界树 DP 作为无限体证书，不排除所有局部负载场。

### R2496-A 脚本（2026-12-11；加权 theta 下界）

- r2496/theta_bound_probe.py — ER 2-核完全 theta-LP 筛查。
- r2496/theta_atlas_check.py — 图集非半权见证筛查。
- r2496/finalize_r2496.py — 支撑线符号门、七点图 Fraction 原／对偶、原子文档更新与总检。
- JSON decycling_results/finiten/r2496_theta_bound_probe.json、r2496_theta_atlas_check.json、r2496_gate.json。
- 口径：theta 是 LP 下界，须经 R2480-A 舍入；有限 ER 筛查不升率级结论。

### R2497-A 脚本（2026-12-11；同度序列率级分离）

- r2497/degree_sequence_probe.py — 图集度序列依赖筛查。
- r2497/amplify_product_gap.py — 张量／笛卡尔积放大筛查。
- r2497/verify_tensor_bounds.py — 显式低侧负载与高侧 θ 下界验证。
- r2497/finalize_r2497.py — 符号间隙、Fraction 精确族、control、原子文档更新与总检。
- JSON decycling_results/finiten/r2497_tensor_bounds_verify.json、r2497_product_gap_amplification.json、r2497_gate.json。
- 口径：率级排除度序列公式；张量积族非 ER 典型。

### R2498-A 脚本（2026-12-11；张量积 LP 极限）

- r2498/finalize_r2498.py — 分数独立数原／对偶证书、有限 s 双侧界、原子文档更新与总检。
- JSON decycling_results/finiten/r2498_gate.json。
- 口径：极限为基图分数独立数；尚无 ER 实例化，工具归档。

### R2499-A 脚本（2026-12-11；流体 HJB 最优性判据）

- r2499/fluid_optimality_probe.py — 最高度流体轨迹的有限差分值梯度与 Hamilton 系数筛查。
- r2499/degree_biased_probe.py — 随机度偏删除筛查。
- r2499/addback_probe.py — 删除后加回筛查。
- r2499/finalize_r2499.py — sympy Hamilton 系数、干净采样 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2499_fluid_optimality_probe.json、r2499_degree_biased_probe.json、r2499_addback_probe.json、r2499_gate.json。
- 口径：HJB 系数全轨迹证明尚未完成；流体最优性不等于 K/n 最优性。

### R2500-A 脚本（2026-12-11；归一化谱删除）

- r2500/spectral_deletion_probe.py — 归一化主特征向量删除与最高度对照。
- r2500/spectral_atlas_probe.py — ≤6 点图集支配性扫描。
- r2500/spectral_dominance_scan.py — 7–12 点随机图扫描与显式反例。
- r2500/spectral_hybrid_probe.py — 谱／度混合删除筛查。
- r2500/finalize_r2500.py — 反例序列、二分移位 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2500_spectral_atlas.json、r2500_spectral_dominance_scan.json、r2500_spectral_probe.json、r2500_gate.json。
- 口径：谱删除无普遍支配性；ER 有限改进未证率级。

### R2501-A 脚本（2026-12-12；并列拆法稳定性）

- r2501/spectral_inversion_probe.py — 谱删除每步度逆计数。
- r2501/spectral_scale_probe.py — 谱删除增益尺度筛查。
- r2501/tiebreak_exact_scan.py — 连通图最高度拆法精确 min–max 决策树。
- r2501/tiebreak_connected_gadgets.py — 六点 gadget 与精确 extrema。
- r2501/finalize_r2501.py — 不交并反例、条件定理、原子文档更新与总检。
- JSON decycling_results/finiten/r2501_spectral_inversion_probe.json、r2501_tiebreak_exact_scan.json、r2501_gate.json。
- 口径：一般 R≤Δ 已被否证；ER 的 R(G_n)=o(n) 仍待证明。

### R2502-A 脚本（2026-12-12；平衡拆法扩展）

- r2502/spectral_balance_probe.py — 谱拆法邻居度律 TV 筛查。
- r2502/spectral_balance_refined.py — 谱／候选平均 TV 与度加权偏差。
- r2502/finalize_r2502.py — sympy 邻居更新、错律 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2502_spectral_balance_probe.json、r2502_spectral_balance_refined.json、r2502_gate.json。
- 口径：CoreHD 均匀随机拆法不自动覆盖偏置拆法；谱平衡仍待证明。

### R2503-A 脚本（2026-12-12；候选选择偏差）

- r2503/finalize_r2503.py — Fraction 候选选择偏差引理、Lipschitz control、原子文档更新与总检。
- JSON decycling_results/finiten/r2503_gate.json。
- 口径：谱分数范围与邻居律 Lipschitz 两条解析引理尚未证明。

### R2504-A 脚本（2026-12-12；谱平衡自然尺度）

- r2504/spectral_scale_condition_probe.py — 实际谱轨迹的缩放范围与 Lipschitz 筛查。
- r2504/finalize_r2504.py — sympy 缩放偏差、错尺度 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2504_spectral_scale_condition.json、r2504_gate.json。
- 口径：自然尺度有有限支持；统一集中与谱隙扰动引理尚未证明。

### R2505-A 脚本（2026-12-12；谱扰动预算）

- r2505/finalize_r2505.py — 行和扰动界、星图算子范数、Davis–Kahan control、原子文档更新与总检。
- JSON decycling_results/finiten/r2505_gate.json。
- 口径：扰动预算严格；ER 2-核特征向量离域仍待证明。

### R2506-A 脚本（2026-12-12；离域文献边界与截断税）

- r2506/finalize_r2506.py — Poisson 高度尾、图集 φ 截断精确验证、原子文档更新与总检。
- JSON decycling_results/finiten/r2506_gate.json。
- 口径：固定 c 的最优离域界开放；改用有界度局部律加 o(n) 截断税。

### R2507-A 脚本（2026-12-12；随机提升局部律转移）

- r2507/finalize_r2507.py — Green 函数转移尺度、错尺度 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2507_gate.json。
- 口径：随机提升定理不直接覆盖 ER；非周期配置模型局部律仍开放。

### R2508-A 脚本（2026-12-12；空腔平均范围）

- r2508/finalize_r2508.py — sympy 平均方差、Fraction 独立／相关 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2508_gate.json。
- 口径：空腔方差 σ_d^2≤C/d 与非周期 Green 局部律仍待证明。

### R2509-A 脚本（2026-12-12；树空腔方差收缩）

- r2509/finalize_r2509.py — sympy 方差收缩、Fraction 树递归、η>2 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2509_gate.json。
- 口径：树方差界已证；有限 ER 空腔边界／环噪声方差仍待控制。

### R2510-A 脚本（2026-12-12；环误差传播）

- r2510/finalize_r2510.py — sympy 几何级数、Fraction 有限和、ρ=1 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2510_gate.json。
- 口径：动态最高度候选局部无环距离与非背迹谱隙仍待证明。

### R2511-A 脚本（2026-12-12；weak-neighbor 均值度序）

- r2511/weak_neighbor_probe.py — weak-neighbor 与最高度删除对照。
- r2511/weak_inversion_probe.py — 低于最高度选择计数。
- r2511/finalize_r2511.py — stub 配对全枚举、错均值 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2511_weak_neighbor_probe.json、r2511_weak_inversion_probe.json、r2511_gate.json。
- 口径：条件期望度序成立；一致波动与流体比较仍待审计。

### R2512-A 脚本（2026-12-12；weak-neighbor 极值包络）

- r2512/finalize_r2512.py — stub 配对极值包络、不足 stub control、ER 一阶矩、原子文档更新与总检。
- JSON decycling_results/finiten/r2512_gate.json。
- 口径：逐顶点一致波动条件过强；动态两区极值包络仍待证明。

### R2513-A 脚本（2026-12-12；weak-neighbor 截断定理）

- r2513/finalize_r2513.py — 分数包络、K(n) 双条件、最小度 3 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2513_gate.json。
- 口径：率级 CoreHD 等价骨架已给出；简单图条件与动态更新仍待审计。

### R2514-A 脚本（2026-12-12；静态包络动态反例）

- r2514/static_dynamic_probe.py — 图集／随机图静态包络与动态度逆筛查。
- r2514/witness_fluid_probe.py — 见证删除流体理想化。
- r2514/witness_hybrid_probe.py — 见证阶段加 CoreHD 回退。
- r2514/finalize_r2514.py — 24 点显式反例、去块 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2514_static_dynamic_counterexample.json、r2514_gate.json。
- 口径：静态包络不推出动态最高度；weak-neighbor 率级收益待判定。

### R2515-A 脚本（2026-12-12；动态见证储量）

- r2515/reservoir_compare_probe.py — 初始见证储量与 CoreHD 度删除量比较。
- r2515/two_species_fluid_probe.py — 见证／非见证双物种流体近似。
- r2515/finalize_r2515.py — sympy／Fraction 储量 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2515_reservoir_compare_probe.json、r2515_two_species_fluid_probe.json、r2515_gate.json。
- 口径：动态补给率／重叠破坏仍待严格估计。
