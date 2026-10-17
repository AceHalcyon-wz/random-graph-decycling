
## R1077（P1a 直接面向：接触点统计的 30-seed 重测）

- **$N_{k_{\max}}$ 是 $e^{o(n)}$ 而非 $O(1)$**：$c=3$ 30 seed 精确谱给均值 $16.4\to24.9$（$n=18\to26$）、最大 75–107 ⟹ 修正 R998 的"$\le30$ 且不增长"表述；$nH_q^{(n)}(\kappa_q n)=2.8/2.7/3.1$（$n=18/26/28$）$=\Theta(1)$ **确认 R1062 的 $\theta$-结构**。
- **修正**：$\theta=k_{\max}-\kappa_q n$ 的"恒正"（R1062 判据 (c)）**不稳健**——30 seed 给 $\bar\theta=-0.43\pm0.18$（$n=18..26$），$n=28$ 为 $+0.02\pm1.36$ ⟹ 只能写 $\theta=O(1)$。
- **$(U)$ 标量半边稳健**：标度窗 $h=\varepsilon n$ 估计（避开 $1\ll j\ll n$ 不可达）：$a=3.68/2.76/2.21$（$\varepsilon=0.05/0.10/0.20$，$n=26$）、$1/n$ 外推 $5.5/3.5/2.4$ ⟹ 窗依赖仍在，但**全部 $\ll\beta^*=44$（余量 $\ge8\times$）** ⟹ GAP-15 的标量不等式在所有估计下成立。
- **新脚本**：`research/finiten/pf_contact_slope_scaling.py`；落盘 `finiten/pf_contact_slope_scaling.json`。**文档**：(1179 行, 257738 B)（同轮压缩 R1072 行配平）。
��；零点律 k_max=κ_q n+Θ(1)（eq:kmax）；ownership-LP 方法族 F13（LP 间隙 Θ(n)、c=3 多出 0.0018、由度涨落控制、粗粒化代价 0.0232n ⇒ 排除度剖面 ansatz）；摘要与 registry F1–F12 → F1–F13。编译通过：**55 页 / 884,800 B / 0 error / 0 undefined ref**。

## 纪律加固

- 降低对话压缩频率的操作手段：禁全文 Read（改 grep -n + 定点 offset/limit）；校验合并为单脚本一次输出；大扫描交子代理；中间结果落 JSON。

## R1063–R1070（F26 兑现：annealed 鞍点 / (U) 规范形 / 接触斜率）

- **annealed 一阶矩率的独立复算（新恒等式）**：$A(\kappa)=H(\kappa)-\frac{c\kappa^2}2+\kappa\log(c\kappa)+\frac1{2c}$（= 定理 B，由 $N_0^{\rm pf}$ 的 EGF 机器经 $K=400$ 全 $\xi$ 网格独立复算）；**鞍点为内点**：$\tau^*=k-e^*=n/(2c)$、$\xi^*=1-\frac1{2\lambda}$、$M(\lambda)=\log\lambda+\frac1{2\lambda}$。核验：$\xi^*$ 命中网格（$|$gap$|\le0.0025$）、$M_{\rm grid}-M_{\rm pred}=-(1.0+0.76\log k)/k$、$A(\kappa_q)=0.26446$ vs R988 的 $0.26428$、$1-{\rm root}(A)=0.0483/0.1049/0.2233/0.3224/0.4005$ 与 B→F→G→2核 阶梯增量衔接。落盘 `finiten/pf_anneal_saddle{,2}.json`。
- **(U) 的规范形（新分解）**：$(U)\iff$[$\kappa\mapsto\log N_k$ 凹]$\wedge$[$sec_n\le\beta^*$]（$sec_n$ = 有限 $n$ 切线不等式的最小斜率）。有限 $n$ 实测（221 个精确 zeta 谱，$n\le26$）：$E_0=n-k_{\max}$ **221/221**、凹性 **0/3573 违例**、$sec_n\le\beta^*$ 逐图成立（余量 11×@$c{=}3$、6×@$c{=}4$；余量随 $c$ 单调降至 5.0×@$c{=}10$）。落盘 `finiten/pf_quench_normalform.json`。
- **接触斜率 $a$ 在 $n\le26$ 不可判定**（$J$-窗敏感：$J{=}3$ 给 2.7–2.8、$J{=}5$ 给 2.2、$J{=}8$ 给 1.5；需 $1\ll j\ll n$）⟹ 新登记 **GAP-15**；对照量 $|A'(\kappa_q)|=2.50/2.31$（$c=3/4$）。落盘 `finiten/pf_contact_slope.json`。
- **新纪律 D-80**：率函数型机器的鞍点必须由驻点方程定位、截断点由鞍点反推、截断残差必报（R1065 的 $\tau\le40$ 截断产生随 $n$ 近线性增长的假偏差，根因 = 真鞍点在内点）。
- **挂起**：$b(12)$ 高 $K$ 精化（`research/bounds/b12_one.py` 逐 $K$ 独立后台 $K=600/1200/2400$，各自 JSON，D-69c）；$N_0^{\rm pf}$ EGF 判定门 $k\le7$ 33/33 零失配（曾抓出 $u_3$ 被守卫误删致 $N_0^{\rm pf}(7,5)$ 静默降为 19047 的真 bug）。
- **文档**：新增 §2.2（定理 B 独立复算）· §0.3（$(U)$ 规范形）· §5.4 GAP-15 · §7.2 F26 行更新 · 附录 F A34 · 附录 G 4 行 · 附录 D D-80；同轮按 §10.2 合并删除 E-13 的重复判定表/注脚 ⟹ **(1177 行, 250165 B)**（改前 **1164 行, 246256 B**）。

## R1071–R1074（$N_0^{\rm pf}$ 精确核验 / 凹性证伪 / D-81 参照判据 bug）

- **R1071（`pf_anneal_exact.py`）**：不做 saddle 近似、对 $e=k-\tau$ 的全谱求和（$\tau\le420$，按 D-80 报截断残差 $e^{-134}$–$e^{-470}$）：$F_{\rm ann}-A(\kappa)=-1.4$e$-2/-7.8$e$-3/-4.4$e$-3$（$k=200/400/800$，$O(\log k/k)$）⟹ 恒等式确认；**$\tau^*_{\rm obs}$ 逐点命中 $n/(2c)$**（$c=3$：41/83/166 vs 41.7/83.3/166.7；$c=4$：31/62/124 vs 31.2/62.5/125.0）⟹ 结构预言亚 1% 证实。
- **R1072/R1074（`verify_hqconcave_exhaustive.py` + `verify_concavity_counterexample.py`）**：弱凹性 $N_k^2\ge N_{k-1}N_{k+1}$ **在一般图上被证伪**——$n\le7$ 全 $2^{21}$ 图**零**违例、**$n=8$ 全 $2^{28}$ 图 3920 违例**（最差 margin $0.6$）；显式最小反例 = $K_{2,6}$ ＋两片叶三角（$N_k=[1,8,28,56,60,6,1,0,0]$，$N_5^2/(N_4N_6)=0.6$）；**三路独立核验**（批量 max-zeta / 并查集逐分量 / 逐子集 max-excess）。⟹ GAP-13′ 只剩 **ER-whp 形态**（254 ER 图 0/4285）；$(U)$ 的**直接**检验 $sec_n\le\beta^*$ 不受影响（反例图 $sec_n=2.05\ll44$）。落盘 `finiten/verify_hqconcave_exhaustive_exh.json`、`finiten/verify_concavity_counterexample_n8_m48381950.json`。
- **D-81（新纪律 + 代码修复）**：`pf_entropy_exact.brute_counts` 曾以"总圈数 $\le1$"作伪森林判据（**过严**：两片不相交三角形 cyclomatic $=2$ 却合法）；仅影响 $n\le6$ 验证门、且"通过"系**采样运气**，**无落盘数据被污染**（主机器走 max-zeta ✓）；已修为"逐分量 $e_i\le v_i$"，门重跑 **18/18 PASS**。纪律：伪森林判据一律逐分量；**验证门必须显式含判别性实例**（两片三角形 / $K_{2,3}$ 链 / 哑铃）。
- **补足 seed（D-75 等样本）**：$n=26$ 30 seed、$n=28$ 12 seed ⟹ $E_0=n-k_{\max}$ **254/254**、ER 凹性 **0/4285**、$sec_n=3.2$–$3.9$（$c=3$，$18\le n\le28$）vs $\beta^*=44$（余量 11×）。
- **文档**：§0.3（凹性修正为 ER-whp 命题）· §5.4 GAP-13′（FALSE）· §7.2 F27（部分证伪）· 附录 F A34（R1071–R1074）· 附录 D D-81；同轮压缩 E-13 净收益/审计结论、A34 冗余行 ⟹ **(1177 行, 255320 B)**（本轮起点 **1178 行, 252122 B**）。**新脚本**：`pf_anneal_exact.py`、`verify_hqconcave_exhaustive.py`、`verify_concavity_counterexample.py`。

## R1075–R1076（凹性失效的机制定位：$H_t$ 族与 ER 安全性）

- **失效族参数化**：$H_t$ = 2 个 hub 连全部叶、叶按 $t$ 片三角配对（$n=2+3t$）——$t=1$ 不失效（margin 2.00），**$t=2,3,4,5$ 全失效**（margin $0.60/0.68/0.81/0.93$，随 $t$ **逼近 1**）；对照族 $H'_t$（叶成 $3t$ 长环）仅 $t=2$ 失效；$K_{2,q}$ 单独不失效（$\ge1.34$，$q\le7$）、纯三角并集不失效（$N_k=\binom nk$）⟹ **失效需"hub $+$ 叶三角配对"**。
- **ER 侧安全有结构性理由（关键）**：$H_t$ 有 $2+3t$ 顶点、$9t$ 边 ⟹ $G(n,c/n)$ 中期望出现数 $\sim c^{9t}n^{2-6t}\to0$（$t\ge1$）⟹ **ER whp 不含任何 $H_t$** ⟹ ER-whp 凹性由"局部稠密 motif 缺席"保障（与 E-14 的 $K_{2,5}$、§3.4 小割致 $gap=\Theta(n)$ 同源）。
- **新增脚本**：`verify_concavity_cut.py`（割结构分层检验：ER 120×5 规模 0 违例；$K_{2,q}$/$H'_t$/三角并集对照）、`verify_concavity_family.py`（$H_t$/$H'_t$ 参数化）。落盘 `finiten/verify_concavity_cut.json`、`verify_concavity_family.json`。
- **文档**：附录 F A34（R1075/R1076）· §5.4 GAP-13′（机制 + ER 理由）⟹ **(1177 行, 256483 B)**。
- **效能警告（§5.3 级）**：`bounds/npf_log_table(12,600)` 40+ min 无输出 = 标量热循环，$b(12)$ 精化须先向量化重建该表；**$b(12)=0.58419$ 仍是唯一读数**。
