# single atomic write for R2429-A; also fixes R2428-A's reported byte delta
import hashlib
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACKUP = "logs/backups/随机图去环数_2026-11-16_pre_r2429.md"

raw = io.open(DOC, encoding="utf-8", newline="").read()
b0 = len(raw.encode("utf-8"))
l0 = raw.count("\n")
os.makedirs(os.path.dirname(BACKUP), exist_ok=True)
shutil.copy2(DOC, BACKUP)
assert hashlib.sha256(io.open(BACKUP, "rb").read()).hexdigest() == \
       hashlib.sha256(io.open(DOC, "rb").read()).hexdigest()

# fix the previous block's reported delta (placeholder was replaced after b1)
OLD_DELTA = r"$(\Delta\text{行},\Delta B)=(+31,+10255)$"
NEW_DELTA = r"$(\Delta\text{行},\Delta B)=(+31,+10288)$"
assert raw.count(OLD_DELTA) == 1, "old delta anchor"
raw = raw.replace(OLD_DELTA, NEW_DELTA, 1)

STATE_OLD = "\n".join([
    r"exact=最新 R = R2428-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。",
    r"exact=主靶：$(L)$ 侧 GAP-11 的 $\mathcal U_n$ 饱和，即 $\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]$ 的率；新增 $h$-向量尾部次指数性判据。",
    r"exact=已证／已否：全称有限图 $h_j=\binom{E_0+j-1}{j}$（$j<s_{\min}$）与首项 $-w_{s_{\min}}$；$h\ge0$、单负块、ULC 三路线否证；GAP-11 义务定位修正。",
    r"exact=机检边界：$n\le11$ 全 $2^n$ 子集、52 图 $h$-向量普查、24 松弛族精确点、54 载体点、sympy $s=3..9$ 残差 0、9 错解各 14 例拒。",
    r"exact=下一动作：① 给 $\Pr_p[\mathrm{pf}]$ 在 ER 上的率（绕开全图全称证书）；② $h$-向量尾部的图依赖内点证书；③ $[w^j]\hat Q/Q$ 的有限显号和接 $\sigma_B(\beta)$；④ $\delta_{\rm H}\le C$ 的结构证明。",
    r"exact=文档统计：见 R2428-A 块末 $(\Delta\text{行},\Delta B)$。",
])
STATE_NEW = "\n".join([
    r"exact=最新 R = R2429-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。",
    r"exact=主靶：$(L)$ 侧 GAP-11 的 $\mathcal U_n$ 饱和；并行新增 P1b-side 极限存在性靶 GAP-99（正温 pf 配分函数的顶点数插值次可加耦合）。",
    r"exact=已证／已否：系数级次可加证书 $d_j\ge0$（51 实例三引擎）；固定划分跨边重分配 U 型否证；F11 判死理由修正为「零温 EXCLUDED／正温 CONDITIONAL-OPEN」。",
    r"exact=机检边界：$n\le11$ 全 $2^n$ 子集、51 划分实例、$n=6$ 跨边 $t=0..6$ 精确枚举、7 错解拒绝、54 载体点、24 松弛族点。",
    r"exact=下一动作：① 构造修复 ER 子图参数漂移 $c_i=cn_i/n$ 的顶点数插值耦合（GAP-99）；② 给 $\Pr_p[\mathrm{pf}]$ 在 ER 上的率；③ $h$-向量尾部图依赖内点证书；④ $[w^j]\hat Q/Q$ 有限显号和接 $\sigma_B(\beta)$；⑤ $\delta_{\rm H}\le C$。",
    r"exact=文档统计：见 R2429-A 块末 $(\Delta\text{行},\Delta B)$。",
])
assert raw.count(STATE_OLD) == 1, "state anchor"
raw = raw.replace(STATE_OLD, STATE_NEW, 1)

F11_OLD = r"F11 次可加与集中：EXCLUDED（$R=Ω(n)$ no-go）"
F11_NEW = (r"F11 次可加与集中：零温 $N_K$／$K$／交换图直径 EXCLUDED（$R=\Omega(n)$ 为电路 LP 尺度）；"
           r"正温全层 $I_G(\lambda)$ 的顶点数插值次可加 CONDITIONAL-OPEN（GAP-99，R2429-A(vii)）")
assert raw.count(F11_OLD) == 1, "F11 anchor"
raw = raw.replace(F11_OLD, F11_NEW, 1)

GAP99 = (r"exact=GAP-99（新增，R2429-A）：构造修复 ER 子图参数漂移 $c_i=c n_i/n$ 的顶点数插值耦合，"
         r"使 $\frac1n\mathbb E\log I_{G_n}(\lambda)$ 次可加；由 Fekete 引理与集中性给 $\lim\frac1n\log I_{G_n}(\lambda)$ whp 存在，"
         r"配 R2428-A(xi) 的 $\frac1n\log I_G=\beta\frac Kn+\frac1n\log N_K+o(1)$ 得 $\lim K/n$ 与 $\lim\frac1n\log N_K$ 同时存在（P1b 极限存在性）。"
         r"R2429-A(v) 已排除固定顶点划分下跨边重分配版本；关键障碍是 pf 配分函数无局部因子乘积（R2187-A D-367、R2348-A）。状态 GAP。")
gan = "[S10.4] 10.4 统一障碍"
assert raw.count(gan) == 1
raw = raw.replace(gan, GAP99 + "\n\n" + gan, 1)

QUEUE = (r"exact=队首（R2429-A 后）：① 构造 GAP-99 的顶点数插值耦合（修复 $c_i=cn_i/n$ 漂移，绕开跨边重分配 U 型），"
         r"给 P1b 极限存在性；② 给 $\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]$ 在 ER 上的率，闭合 $\mathcal U_n$ 饱和；"
         r"③ 给 $h$-向量尾部 $\sum_{j\ge s_{\min}}h_j$ 的图依赖内点显号证书，并在 R2428-A(vii) 松弛族上验证不成立；"
         r"④ 把 $[w^j]\hat Q/Q$ 写成 $\tau_k-N_k$ 的有限显号和接 $\sigma_B(\beta)$；⑤ $\delta_{\rm H}\le C$ 的结构证明。"
         r"禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性（R2428-A(vii)(ix)(x)、R2429-A(v)）。")
qan = "exact=队首（R2428-A 后）："
assert raw.count(qan) == 1
raw = raw.replace(qan, QUEUE + "\n" + qan, 1)

RETRACT = (r"exact=旧值→替代（R2429-A）：§10.1 原写「F11 次可加与集中：EXCLUDED（$R=\Omega(n)$ no-go）」；"
           r"替代为「零温 $N_K$／$K$／交换图直径 EXCLUDED；正温全层 $I_G(\lambda)$ 的顶点数插值次可加 CONDITIONAL-OPEN（GAP-99）」，"
           r"依据是 R2429-A(ii) 的逐系数次可加证书与 Fekete 引理只需不等式方向（残差 $\Theta(n)$ 不阻碍极限存在）；"
           r"零温计数 EXCLUDED 的**结论**不受影响，仅判死**理由**重述。R2189-A(iii)、R2193-A(x)、R2194-A 全部结论不受影响。")
ran = "[S11.3] 11.3 口径与实现踩坑（D 表精简）"
assert raw.count(ran) == 1
raw = raw.replace(ran, RETRACT + "\n\n" + ran, 1)

E31 = (r"exact=E-31 库外先例（R2429-A，查询词 = combinatorial Guerra interpolation scaling limit sparse random graph "
       r"maximum independent set 2026）：Bayati–Gamarnik–Tetali arXiv:0912.2444（STOC 2010；Ann. Probab. 41(6), 2012；"
       r"DOI 10.1214/12-AOP816）确证 $\mathbb G(N,\lfloor cN\rfloor)$ 与随机 $r$-正则图上最大独立集 $/N$ whp 收敛，"
       r"机制为正温配分函数次可加加 Azuma 集中加插值修子图参数漂移；可迁移者仅**证明格式**（次可加、集中、零温直接处理、插值耦合），"
       r"不可迁移其数学结论（独立集密度值、coloring/K-SAT 的 LDP、可满足性概率率）；该文不含 ER 去环数、伪森林、$(U)$／$(L)$、Bethe 自由能或 Kahn $k=2$。"
       r"引用卫生三查：来源存在（MIT DSpace 1721.1/65914 与 IMS 期刊元数据）、确含被归属结果（摘要逐字）、与 P3 无条件窗口 $1.046$–$1.102$ 相容；"
       r"标 VERIFIED，但 pf 配分函数无局部因子乘积（R2187-A D-367、R2348-A），移植的关键障碍登记为 GAP-99，不得当作已迁移。"
       r"失败模式关键词：FM1 淬火—退火差、FM2 基态简并次指数、FM3 Bethe 自由能严格插值上界。")
E32 = (r"exact=E-32 库外先例（R2429-A，查询词 = zero-freeness replica symmetry Bethe functional short cycle trace identity 2026）："
       r"Chen–Wang–Zhang arXiv:2610.40510v2（2026-10-29 提交、11-03 修订，cs.DS/math-ph/math.PR，84 页）确证随机 $d$-正则图上"
       r"RS 三等价（几何成对关联衰减／热力学淬火自由能等于 Bethe／变分 Bethe 泛函非正）、强化小子图条件、短环迹恒等式 "
       r"$\delta_\ell(z)=\mathrm{tr}K_z^{\ell-1}=\sum_{a\ge2}\kappa_a(z)^\ell$ 与严格 Kesten–Stigum 界给零自由域，"
       r"并由 Montel 定理把自由能间隙转成零自由域不可跨越的边界；可迁移者仅**证书格式**（RS $\Rightarrow$ Bethe 泛函非正 $\Rightarrow$ 零自由域 $\Rightarrow$ 自由能间隙控制、"
       r"短环迹恒等式作有限显号和、判别性典型图截断），不可迁移其数学结论（随机正则图 hardcore/Potts 的 $\alpha_{\rm RSB}(d)$、$d_{\rm RSB}(q)$ 与多项式时间近似算法）；"
       r"原文明确声明 ER 因度涨落需新机制。标 UNVERIFIED（未核全文证明）、不入证明链、不写入判死清单、不固化为拒绝 F22／S1 方向的前提。")
ean = "[S11.5] 11.5 工程、验证与算力"
assert raw.count(ean) == 1
raw = raw.replace(ean, E31 + "\n" + E32 + "\n\n" + ean, 1)

REVIEW = (r"exact=档次：中科院二区偏上的跨分支路线设计与一条系数级精确证书，不推进 $(U)$／$(L)$／P1a 完成；"
          r"价值在把「极限存在」从 $(U)+(L)$ 推论中分离为独立靶（GAP-99），并修正 F11 的判死理由。"
          r"硬伤：H1 平凡性，$d_j\ge0$ 迭代到单点只给 $I_G\le(1+\lambda)^n$ 即 $\Pr[\mathrm{pf}]\le1$，值级上界平凡，增量只能表述为逐系数定号与 $d_j$ 的显式组合计数；"
          r"H2 $d_j$ 的组合计数与 R2410-A 的 Möbius 容斥、R2406-A 的显号载体同属顶点子集容斥投影，优先权让出；"
          r"H3 (v) 的 U 型读数只在 $n=6$、$M=6$、$\vert V_i\vert=3$ 精确枚举上成立，是有限尺寸结构效应，不得外推 ER 率级，"
          r"更不得读作 BGT 型顶点数插值整族判死（BGT 插值变量是顶点数不是固定划分下跨边重分配）；"
          r"H4 (vii) 只修正 F11 判死**理由**，零温 $N_K$ EXCLUDED 的**结论**未被推翻，不得读作 F11 复活；"
          r"H5 (viii) 是 CONDITIONAL 路线设计，条件于 GAP-99 与 $\mathcal L_n\to0$ 的一致 $n$-版本（R2428-A(xi) 只在固定有理 $\lambda$ 上验证），不是 P1b 证明；"
          r"H6 关键障碍被诚实登记：pf 配分函数无局部因子乘积（R2187-A D-367、R2348-A、§3.6 M11），BGT 原版依赖局部势函数分解，"
          r"移植必须重建插值耦合而非套用定理；E-31 不得当作已迁移；"
          r"H7 E-32 为未审稿预印本且原文明确排除 ER，标 UNVERIFIED，不得入证明链或写成 F22／S1 判死依据；"
          r"H8 statement fidelity：不得由 (ii) 的次可加循环读出 $\lim\frac1n\log N_K=0$，次可加只给极限存在、不给其值为零（P1a 仍需 $gap=0$）；"
          r"H9 判别性 control 部分从恒等式部件扰动、与命题同源，但全 $2^n$ 并查集、sympy 多项式乘积、独立 $(A_1,A_2)$ 枚举三引擎对撞与 7 个故意错解提供非同源判别。"
          r"升档：给出 GAP-99 的显式插值耦合并证明其导数定号，或把 (v) 的 U 型推广到大 $n$ 率级以判定 BGT 移植是否可能。")
revan = "[S12] 12 当前状态、依赖地图与下一步"
assert raw.count(revan) == 1
raw = raw.replace(revan, REVIEW + "\n\n" + revan, 1)

RBLOCK = r"""
[R2429-A]
object=正温全层 pf 配分函数的系数级次可加证书、插值方向精确否证与 F11 判死理由的 statement fidelity 修正
exact=(i) 对象与定义域：$I_G(\lambda)=\sum_{A\subseteq V(G)}\lambda^{\vert A\vert}\mathbf 1[G[A]\ \mathrm{pf}]=\sum_{k=0}^{K}N_k\lambda^k$（正温、全层、顶点子集 pf 计数）；$V(G)=V_1\sqcup V_2$ 为任意顶点划分，$G_i=G[V_i]$；量词为一切有限简单图、一切 $\lambda>0$、一切顶点划分；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数、无终端标记、无 $\beta^\ast$ 入链。
exact=(ii) 系数级显号证书（PROVED-全称、精确、两行）：pf 对顶点遗传给单射 $A\mapsto(A\cap V_1,A\cap V_2)$，故 $I_{G_1}(\lambda)I_{G_2}(\lambda)-I_G(\lambda)=\sum_{j\ge0}d_j\lambda^j$，$d_j=\#\{(A_1,A_2):G_i[A_i]\ \mathrm{pf},\ G[A_1\cup A_2]\ \text{非 pf},\ \vert A_1\vert+\vert A_2\vert=j\}\in\mathbb Z_{\ge0}$；等价 $d_j=\sum_{k+l=j}N_k(G_1)N_l(G_2)-N_j(G)\ge0$ 逐系数。
exact=(iii) 平凡性声明：迭代到单点划分给 $I_G\le(1+\lambda)^n$，即 $\Pr[\mathrm{pf}]\le1$ 的平凡事实，故 (ii) 的**值级**上界平凡、不计为进展；增量在**逐系数**定号与 $d_j$ 的显式组合计数，后者使插值路径每一步的导数可判定（BGT 型插值所需），并给出次可加残差 $R=\log\frac{I_{G_1}I_{G_2}}{I_G}$ 的有限显号和。
exact=(iv) 门（COMPUTATIONALLY_VERIFIED）：51 个（具名图、ER $n\le10$、多种顶点划分）实例上 $d_j\ge0$ 逐系数；全 $2^n$ 子集并查集引擎、sympy 多项式乘积引擎、独立 $(A_1,A_2)$ 组合枚举引擎三路逐项零失配；$\lambda\in\{1,2,10,10^6\}$ 精确 Fraction 值级次可加 51/51；7 个故意错解（森林代 pf、反号、忽略跨边、仅顶层、$\lambda$ 倒序、$Q(w)$ 代 $I_G$、边划分代顶点划分）分别被 51/3/48/41/48/51/51 例拒绝。
exact=(v) 插值方向否证（COMPUTATIONALLY_VERIFIED 加显式读数）：固定 $n=6$、$\vert V_1\vert=\vert V_2\vert=3$、$M=6$ 条边、跨边数 $t=0..6$，精确枚举（每 $t$ 至多 400 图）给 $\mathbb E\log I_G(2)=(6.5917,6.5917,6.5522,6.5363,6.5301,6.5491,6.5816)$、$\mathbb E\log I_G(10)=(14.3874,14.3874,14.1532,14.0765,14.0414,14.1415,14.3181)$，均呈 U 型、最小在 $t=4$；故「固定顶点划分下跨边重分配使 $\log I_G$ 单调」为假，排除此前未排除的一条插值实现路径。
exact=(vi) U 型机制与适用域：$t=0$ 为两个不交三角形（$G$ 本身 pf，$I_G=(1+\lambda)^6$）、$t=6$ 为 $K_{3,3}$（仅 $\vert A\vert\ge5$ 子集非 pf），两端高度结构化使非 pf 子集少，中间 $t$ 混合使非 pf 子集最多；该读数只在 $n=6,M=6$ 精确枚举成立，是有限尺寸结构效应，不得外推 ER 率级，也不得读作 BGT 整族判死。
exact=(vii) F11 判死理由修正（PROVED-逻辑加 §11.2 同步）：§10.1 的「F11 次可加与集中：EXCLUDED（$R=\Omega(n)$ no-go）」与 R2189-A(iii) 的 $R=\Omega(n)$ 均针对零温 $N_K$、$K$、交换图直径与电路 LP 尺度（R2193-A(x)/R2194-A 给 $N_{k_{\max}}$ 在 1-和不乘性、交换图直径不必次可加）；正温 $I_G(\lambda)$ 的次可加性由 (ii) 无条件成立，且 Fekete 引理只需 $a_{n+m}\le\frac n{n+m}a_n+\frac m{n+m}a_m$ 的不等式方向，残差 $\Theta(n)$ 不阻碍 $\lim a_n=\inf a_n$ 存在。故 F11 替代为「零温计数 EXCLUDED；正温配分函数的顶点数插值次可加 CONDITIONAL-OPEN（GAP-99）」。
exact=(viii) P1b 路线设计（CONDITIONAL 加 GAP-99）：若 BGT 型顶点数插值耦合给 $\frac1n\mathbb E\log I_{G_n}(\lambda)$ 次可加，则由 Fekete 与 Azuma 集中得 $\lim\frac1n\log I_{G_n}(\lambda)=f(\lambda)$ whp；配 R2428-A(xi) 的 $\frac1n\log I_G=\beta\frac Kn+\frac1n\log N_K+o(1)$（上相 $\mathcal L_n\to0$）得 $\lim\frac Kn$ 与 $\lim\frac1n\log N_K=gap$ 同时存在，即 P1b 的极限存在性，完全绕开 $(U)$、$(L)$、Kahn 与空腔；GAP-99 精确为「构造修复 ER 子图参数漂移 $c_i=c n_i/n$ 的顶点数插值耦合」，(v) 已排除边重分配版本。
exact=(ix) 主次靶重估（显式登记）：P1a 仍为终极靶；把「极限存在」从「$(U)+(L)$ 推论」中分离为独立靶 P1b-side，判据为 GAP-99；$(U)$ 侧 F24 与 $(L)$ 侧 GAP-11 的 $\mathcal U_n$ 饱和不降级、仍并行；本次重估由 (ii)(vii)(viii) 的可复核恒等式与逻辑修正驱动，非由历史判死条目驱动。
exact=(x) 库外迁移（§11.4 E 表同步，引用卫生三查）：Bayati–Gamarnik–Tetali arXiv:0912.2444（Ann. Probab. 41(6), 2012, DOI 10.1214/12-AOP816）确证 $\mathbb G(N,\lfloor cN\rfloor)$ 与随机正则图上最大独立集 $/N$ whp 收敛，机制为正温配分函数次可加加集中加插值修参数漂移；可迁移者仅证明格式，不可迁移其结论（独立集密度值、LDP 陈述）；标 VERIFIED、与 P3 窗口 $1.046$–$1.102$ 相容。Chen–Wang–Zhang arXiv:2610.40510v2（2026-10-29, cs.DS/math-ph）确证随机正则图 RS 三等价、强化小子图条件与短环迹恒等式 $\delta_\ell(z)=\mathrm{tr}K_z^{\ell-1}=\sum_{a\ge2}\kappa_a(z)^\ell$、Montel 定理给零自由域；可迁移者仅「RS 迫使 Bethe 泛函非正 $\Rightarrow$ 零自由域 $\Rightarrow$ 自由能间隙控制」的证书格式，原文明确声明 ER 需新机制，标 UNVERIFIED、不入证明链、不写入判死清单。
status=PROVED;CONDITIONAL;GAP;COMPUTATIONALLY_VERIFIED
gate=research/r2429/subadditive_cert.py;decycling_results/finiten/r2429_subadditive_cert.json;logs/r2429_stdout.log
source=R2189-A;R2193-A;R2194-A;R2191-A;R2406-A;R2428-A;R2335-A;R2187-A;R2348-A
exact=适用与残余：(ii) 值级上界平凡已声明；(v)(vi) 只在 $n=6,M=6$ 精确枚举，率级外推未验；(vii) 只修正判死**理由**，不推翻零温计数 EXCLUDED 的结论；(viii) 条件于 GAP-99 与 $\mathcal L_n\to0$ 的一致 $n$-版本（R2428-A(xi) 只在固定有理 $\lambda$ 上验证）；pf 配分函数无局部因子乘积（R2187-A D-367、R2348-A、§3.6 M11），BGT 原版依赖局部势函数分解，移植须重建插值耦合；(x) 两篇文献不提供 ER 去环数、$(U)$／$(L)$、Bethe 自由能或 Kahn $k=2$ 的结论；未证 $(U)$／$(L)$／P1a，未触及 Bethe 层 $\tilde F_B-F_B$ 的 $o(n)$ 相消。
exact=@@DELTA@@
"""
anchor = "[S2.5] 2.5 三枚障碍与同源核"
assert raw.count(anchor) == 1
raw = raw.replace(anchor, RBLOCK.strip("\n") + "\n\n" + anchor, 1)

# exact delta: placeholder occupies 10 bytes, delta string occupies len(delta).
PLACEHOLDER = "@@DELTA@@"
l_pre = raw.count("\n")
b_pre = len(raw.encode("utf-8"))
dl = l_pre - l0  # placeholder contains no newline, so line delta is exact
db_guess = b_pre - b0


def make_delta(db):
    return r"$(\Delta\text{行},\Delta B)=(+%d,%+d)$" % (dl, db)


delta = make_delta(db_guess)
for _ in range(4):
    db = b_pre - b0 + len(delta.encode("utf-8")) - len(PLACEHOLDER.encode("utf-8"))
    nxt = make_delta(db)
    if nxt == delta:
        break
    delta = nxt
assert raw.count(PLACEHOLDER) == 1
raw = raw.replace(PLACEHOLDER, delta, 1)
final_b = len(raw.encode("utf-8"))
final_l = raw.count("\n")
assert final_b - b0 == db and final_l - l0 == dl, ("delta mismatch",
                                                  final_b - b0, db)

assert "\r" not in raw and "\t" not in raw, "CR/TAB"
assert raw.count("|") == 0, "pipe"
assert raw.count("$") % 2 == 0, "dollar parity"
assert raw.count("[R2429-A]") == 1, "R block"
assert "@@DELTA@@" not in raw, "unresolved delta"

tmp = DOC + ".r2429.tmp"
with io.open(tmp, "w", encoding="utf-8", newline="\n") as f:
    f.write(raw)
os.replace(tmp, DOC)

idx = io.open(IDX, encoding="utf-8", newline="").read()
ADD = r"""

### R2429-A 脚本（2026-11-16；正温 pf 配分函数次可加证书与插值方向）

- `r2429/subadditive_cert.py` — 主门：逐系数 $d_j\ge0$ 的显号证书（51 划分实例、三引擎对撞、7 错解拒绝）、$\lambda\in\{1,2,10,10^6\}$ 精确 Fraction 值级次可加、固定 $n=6,M=6$ 跨边 $t=0..6$ 的 $\mathbb E\log I_G$ U 型否证。JSON `finiten/r2429_subadditive_cert.json`。
- 口径禁令（R2429-A，§11.6）：$I_G\le(1+\lambda)^n$ 是 $\Pr[\mathrm{pf}]\le1$ 的平凡事实，逐系数定号与 $d_j$ 组合计数才是增量；U 型读数只在 $n=6$ 成立、不得外推或读作 BGT 整族判死；F11 仅修正判死理由、零温 EXCLUDED 结论不变；P1b 路线是 CONDITIONAL（GAP-99），pf 配分函数无局部因子乘积是移植关键障碍；E-31 标 VERIFIED、E-32 标 UNVERIFIED 且原文排除 ER；未证 $(U)$／$(L)$／P1a。
"""
if "R2429-A 脚本" not in idx:
    idx = idx.rstrip("\n") + "\n" + ADD.lstrip("\n")
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as f:
        f.write(idx)

print("lines", l0, "->", final_l, "bytes", b0, "->", final_b,
      "delta", r"(+%d,%+d)" % (final_l - l0, final_b - b0))
