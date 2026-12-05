# -*- coding: utf-8 -*-
"""R2412-A atomic doc update: one Python script, unique prefix anchors, backup first."""
import io, os, sys, shutil, hashlib, datetime

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
DOC = os.path.join(ROOT, "随机图去环数.md")
IDX = os.path.join(ROOT, "research", "README.md")
BAK = os.path.join(ROOT, "logs", "backups")

EXPECT_SHA = "2c5b4bc74678e9a8"   # pre-write fingerprint, 16 hex prefix

R = r'''**R2412-A（零温 Möbius 因式分解、跨模型冻结因子精确消去、$(L)$ 的零点模几何平均恒等式与零-free 域形式化 no-go；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为跨模型口径转换（arboreal 边集森林／独立边参照到 1-定向 site–bond／pf 顶点模型）与顶点／边双分次接口态空间，非同坐标证书扩张；对象为有限简单图 $G$、精确 pf 计数 $N_k$、$K=k_{\max}$、$E_0=n-K$、pf 见证超图 $H=(V,\mathcal W)$、$M_H(w)=\sum_jc_jw^j$、$C_j=\sum_{i\le j}c_i$、$I_H(z)=\sum_{k\le K}N_kz^k$、1-定向 site–bond $\tilde Z_G(\lambda)=\sum_{A\ \mathrm{pf}}\lambda^{\vert A\vert}M(A)$（$M(A)$ 为 F16 定向重数）；量词为一切有限简单图与一切 $p\in(0,1)$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链、无终端标记。

(i) 零温因式分解（`PROVED`，全称有限图、精确）：$M_H(w)=(1-w)^{E_0}Q(w)$，$\mathrm{ord}_{w=1}M_H=E_0$ 恰，$Q(w)=(1-w)^KI_H(w/(1-w))=\sum_{k\le K}N_kw^k(1-w)^{K-k}\in\mathbb Z[w]$，$\deg Q=K-t\le K$（$t=\mathrm{ord}_{z=-1}I_H=n-\deg M_H$），$Q(0)=1$、$Q(1)=N_K>0$、$Q(p)>0$ 于 $[0,1]$（Bernstein 显号正和）；$\Pr_{p}[G[A]\ \mathrm{pf}]=(1-p)^{E_0}Q(p)$、$I_H(\lambda)=(1+\lambda)^KQ(p)$（$p=\lambda/(1+\lambda)$），把 R2409-A(vi) 的「所需截断深度 $\ge n-K$」升级为精确等式并给 $K+1$ 项显式正系数余因子；$N_K=(-1)^{E_0}M_H^{(E_0)}(1)/E_0!$。

(ii) 顶层有限和（`PROVED`）：$N_K=(-1)^{E_0}\sum_jc_j\binom{j}{E_0}=(-1)^{E_0+1}\sum_jC_j\binom{j}{E_0-1}$（$E_0\ge1$），由 (i) 在 $w=1$ 取 $E_0$ 阶导加 Abel 分部求和得；把 R2410-A(v) 的定性必要条件与 R2411-A(i) 的率定位不等式升级为精确恒等式，$(L)\iff E_0=\Theta(n)$ 阶二项矩 $\sum_jC_j\binom{j}{E_0-1}$ 指数相消到 $e^{o(n)}$，这是 §10.4「高阶项精确相消」在 $(L)$ 靶量上的显式坐标。

(iii) 跨模型税精确消去（`PROVED`）：$\tilde Q(p)=(1-p)^K\tilde Z_G(p/(1-p))=\sum_k\big(\sum_{\vert A\vert=k}M(A)\big)p^k(1-p)^{K-k}$，则 $\tilde Z_G(\lambda)/I_H(\lambda)=\tilde Q(p)/Q(p)$ 精确；两模型共享同一冻结因子 $(1+\lambda)^K=(1-p)^{-K}$ 并精确消去，全部模型依赖（定向重数、根化税、口径税）压在两个 $K$ 次 Bernstein 正系数多项式之比；端点 $\lim_{\lambda\to\infty}\tilde Z_G/I_H=\tilde Q(1)/Q(1)=\mathbb E_{A\sim U(\mathrm{PF}_K)}[M(A)]$。这是 §0.0 分支 U-跨模型开放项「Bethe 层税 $\sigma_B(\beta)$ 的 $o(n)$ 相消」的精确有限 $n$ 定位：冻结扇不承载 Bethe 层，该层只能在 $\tilde Q/Q$ 与 $Z_B$ 之比；本条不含 $Z_B$，不证该相消（`GAP`）。

(iv) 零点恒等式与 statement fidelity 修正（`PROVED`）：$I_H(z)=\prod_{\ell\le K}(1-z/z_\ell)$ 给 $\vert\prod z_\ell\vert=1/N_K$ 与 $\frac1n\log N_K=-\frac1n\sum_{\ell\le K}\log\vert z_\ell\vert$；$(L)\iff$ 零点模几何平均 $\to1\iff-\frac1n\sum_{\omega\in Z(Q)}\log\vert\omega/(1-\omega)\vert\to0$。R2411-A(v) 的「$M_H$ 零点几何平均集中于临界线 $\mathrm{Re}(w)=1/2$」按字面须收窄：$M_H$ 有 $E_0=\Theta(n)$ 个零点恰在 $w=1$（$\mathrm{Re}\,w=1$，Möbius 像 $z=\infty$），不在临界线；正确载体是 $Q$ 的 $K-t$ 个有限零点（§11.2 登记）。

(v) 零-free 域形式化 no-go（`PROVED`-obstruction，率级）：$N_0=1$、$N_1=n$ 与 Newton 恒等式给 $\sum_{\ell}z_\ell^{-1}=-n$，故 $n\le K/\min_\ell\vert z_\ell\vert$、$\min_\ell\vert z_\ell\vert\le K/n=\kappa<1$；任何零-free 圆盘 $\vert z\vert<R$ 有 $R\le\kappa$，只给 $N_K\le R^{-K}\ge\kappa^{-K}=e^{\Theta(n)}$（$K=\kappa n$，$0<\kappa\le\kappa_0<1$ 固定时 $\kappa\log\frac1\kappa=\Theta(1)$）。故 Shearer／Scott–Sokal 型硬-core 零-free 域（Shearer 半径 $(\Delta-1)^{\Delta-1}/\Delta^\Delta$、polydisc／LLL 等价 cond-mat/0309352、arXiv:2505.22766 推论 2.1）、Cauchy／Eneström–Kakeya 根界、以及一切仅依赖零点模下界的论证原理上不能交付 $(L)$；$(L)$ 所需唯一零点信息是几何平均 $\sum_\ell\log\vert z_\ell\vert=o(n)$，即带号相消而非零-free 性。这判死 §0.0 下一步② 与 §10.5 队首④ 的「Shearer／Scott–Sokal 给 $C_j$ 全称符号判据／找 $\mathrm{Re}(w)=1/2$ 集中的严格载体」整族，把队首精确收窄为「零点模几何平均 $\to1$ 的显号载体」（R2191-A Jensen 围道、辐角原理、幂平均层级仍存活），并与 R2351-A 相消指数 $\ge\log c$、R2392-A(iii) $\gamma_{\rm alg}=\log c+o(1)$ 同型。

(vi) 平凡性自证（`PROVED`）：Bernstein 正性单独给 $N_K\le\inf_p\big((1-p)^{E_0}p^K\big)^{-1}=\exp(nH(\kappa))$（Legendre 临界点 $p=\kappa$、sympy 残差 0），即平凡 $\binom nK$ 界；故 (i)(iii) 的因式分解与税恒等式本身不构成 $(L)$ 进展，增量只在 (ii)(iv)(v) 的精确有限和、fidelity 修正与 no-go，符合 §0.4(d) 平凡性检验。

门：`research/r2412/zero_temp_mobius.py`、`decycling_results/finiten/r2412_zero_temp_mobius_full.json`、`logs/r2412_zero_temp_mobius_full.log`、`logs/r2412_stdout.log`；1130 图（$n\le5$ 全标号图 1088、18 具名图、24 个 ER 实例 $n=5..8$、$c=3,4$ 各 3 seed），全 $2^n$ 子集双独立引擎（DSU 逐分量 $e_C\le\vert C\vert$ 与 BFS 分量计数）零失配、全 $2^{\vert\mathcal W\vert}$ union-lattice DP、Fraction 精确、sympy `sp.cancel` 在 140 图上 $I_H=(1+z)^KQ(z/(1+z))$ 与 R2411 对偶符号残差 0、整数多项式 $(1-w)^{E_0}$ 精确整除与阶恰性、21 项精确判据 1130/1130、非退化 340 例单独全过、退化类显式计数（$K=n$ 678、$\mathcal W=\varnothing$ 678、$K<s_{\min}$ 790、$n=1$ 1，四类有重叠）；判别性 control 接受 5 个正确恒等式并拒绝 10 个故意错解（$r+1$ 阶整除、$r=K$、$Q(1)=N_{K-1}$、两种错位二项矩、$Q(0)=N_K$、税平凡、全零点在临界线、全有限零点在单位圆外、$\deg Q=n$）；numpy `roots` 仅作零点定标，浮点残差不入证明链。

适用与残余：全部恒等式为有限图全称定理，无 $o(1)$、无空腔、无 surrogate gauge；(ii) 的率级相消与 (iv) 的 $\limsup$ 外延条件于 $K/n\to\kappa$（§2.3 接触仅 `COMPUTATIONALLY_VERIFIED`）；(iii) 不含 $Z_B$，Bethe 层 $o(n)$ 相消未证；(v) 只排除零点模下界型论证，不排除几何平均型、多变量非均匀信息或零点角度分布；(i) 与 R2409-A(vi) 的 $P(p)$ 是同一对象，本条增量是显式 Bernstein 余因子与 $\mathrm{ord}_{w=1}M_H=E_0$ 的精确阶；未证 $(U)$／$(L)$／P1a。改进：甲，把 (ii) 的 $E_0$ 阶二项矩与 R2411-A 的 $j_0$、$\varphi(\kappa)=H(\kappa)$ 率定位引理对表，判定 $\vert C_j\vert$ 指数下界是否被该恒等式饱和；乙，把 (iii) 的 $\tilde Q/Q$ 接真实 BP 不动点 $Z_B$，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；丙，用围道 $\frac1n\log N_K=-\frac{1}{2\pi in}\oint z^{-1}\log I_H(z)dz$ 把 (iv) 写成零点计数，对接 $\gamma_{\rm alg}=\log c+o(1)$；丁，在 $n\le66$ 精确谱定标 $\min_\ell\vert z_\ell\vert$ 与 $\sum_\ell\log\vert z_\ell\vert$。$(\Delta\text{行},\Delta B)$：__DL__, __DB__。
'''

SEC00 = r'''### 0.0 当前前线

最新 R = R2412-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2412-A 证零温 Möbius 因式分解 $M_H(w)=(1-w)^{E_0}Q(w)$（$E_0=n-k_{\max}=\mathrm{ord}_{w=1}M_H$ 恰、$Q(1)=N_K$、$Q$ 为 $K+1$ 项显号正和）、顶层精确有限和 $N_K=(-1)^{E_0+1}\sum_jC_j\binom{j}{E_0-1}$、跨模型税 $\tilde Z_G/I_H=\tilde Q/Q$（冻结因子 $(1+\lambda)^K$ 精确消去）。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED`。

R2412-A 给 $(L)$ 的精确 Lee–Yang 恒等式 $\frac1n\log N_K=-\frac1n\sum_{\ell\le K}\log\vert z_\ell\vert$，并收窄 R2411-A(v)：$M_H$ 有 $E_0=\Theta(n)$ 个零点在 $w=1$（$\mathrm{Re}\,w=1$、像 $z=\infty$），临界线载体只含 $Q$ 的 $K-t$ 个有限零点（§11.2）。

R2412-A 证零-free 域形式化 no-go：$\sum_\ell z_\ell^{-1}=-n$ 给 $\min_\ell\vert z_\ell\vert\le\kappa$，任何零-free 圆盘只给 $N_K\le e^{\Theta(n)}$，不能交付 $(L)$；Shearer／Scott–Sokal 队首整族判死，剩余义务精确为「零点模几何平均 $\to1$ 的显号载体」。

下一步：① 把 $E_0$ 阶二项矩与 R2411-A 率定位引理的 $j_0$、$\varphi(\kappa)=H(\kappa)$ 对表；② 把 $\tilde Q/Q$ 接真实 BP 不动点 $Z_B$ 给 $\sigma_B(\beta)$ 判据；③ 用围道把 $\frac1n\log N_K$ 写成零点计数并对接 $\gamma_{\rm alg}=\log c+o(1)$；④ 在 $n\le66$ 精确谱定标 $\min_\ell\vert z_\ell\vert$ 与 $\sum_\ell\log\vert z_\ell\vert$；⑤ 继续 §10.4 内点显号恒等式全局构造。'''

GAP = r'''GAP-11 七更新（R2412-A）：$N_K=(-1)^{E_0+1}\sum_jC_j\binom{j}{E_0-1}$ 把「构造体现负 $C_j$ 相消的率级证书」精确化为「$E_0=\Theta(n)$ 阶二项矩指数相消到 $e^{o(n)}$」；$\frac1n\log N_K=-\frac1n\sum_\ell\log\vert z_\ell\vert$ 给 Lee–Yang 侧精确恒等式，而 $\min_\ell\vert z_\ell\vert\le\kappa$ 判死全部零-free 域型载体（只给 $e^{\Theta(n)}$）。剩余义务为「零点模几何平均 $\to1$ 的带号相消显号载体」加「$E_0$ 阶二项矩的率级相消」，两者由同一 $Q$ 连接。状态 `GAP`。'''

QUEUE = r'''当前队首（R2412-A 后）：① 在 $Q$ 的零点坐标给「几何平均 $\frac1n\sum_\ell\log\vert z_\ell\vert\to0$」的显号载体（Jensen 围道、辐角原理、幂平均层级；禁止零-free 域，R2412-A(v) 已判死）；② 把 $N_K=(-1)^{E_0+1}\sum_jC_j\binom{j}{E_0-1}$ 与 R2411-A 的 $j_0$、$\varphi(\kappa)=H(\kappa)$ 率定位引理对表，在 $n\le66$ 精确谱定标 $C_j$ 剖面并剔除 $K=n$ 与 $K<\vert S_{\min}\vert$ 退化类；③ 把 $\tilde Q/Q$ 接真实 BP 不动点 $Z_B$ 给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；④ 用围道 $\frac1n\log N_K=-\frac{1}{2\pi in}\oint z^{-1}\log I_H(z)dz$ 把 $(L)$ 写成零点计数并对接 $\gamma_{\rm alg}=\log c+o(1)$；⑤ 继续 §10.4 内点显号精确恒等式的全局构造与真实 BP 不动点唯一性率级分析。禁止再用 Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、纯归一化约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族。'''

ERRATA = r'''口径收窄（R2412-A）：R2411-A(v) 的「$(L)$ 等价于 $M_H$ 零点几何平均集中于临界线 $\mathrm{Re}(w)=1/2$」按字面不成立——$M_H$ 有 $E_0=n-K=\Theta(n)$ 个零点恰在 $w=1$（$\mathrm{Re}\,w=1$，Möbius 像 $z=\infty$），且 $I_H$ 有 $t=n-\deg M_H$ 个零点在 $z=-1$；正确载体是 $Q=M_H/(1-w)^{E_0}$ 的 $K-t$ 个有限零点，精确判据为 $\frac1n\log N_K=-\frac1n\sum_{\ell\le K}\log\vert z_\ell\vert\to0$。R2411-A(v) 的零点计数式 $I_H$ 零点 $=\{-1\}^{n-d}\cup\{\omega/(1-\omega)\}$ 不变（$n-d=t$ 与本条一致）；只收窄「集中」的量词与对象，不撤回率定位引理与对偶恒等式。'''

EXTERNAL = r'''E-22 库外先例（R2412-A，查询词 = Shearer Scott Sokal zero-free disc independence polynomial Lovasz local lemma 与 DeepSeek Tomescu hypergraph 7 vertices 23 maximal cliques）：Shearer 半径 $(\Delta-1)^{\Delta-1}/\Delta^\Delta$ 与 Scott–Sokal 的 LLL／polydisc 等价（cond-mat/0309352、arXiv:2505.22766 推论 2.1、Bencs–Csikvári–Srivastava–Vondrák 左半平面零-free 域）只给零点模下界，与 R2412-A(v) 的 no-go 同型；github.com/DeepMathLLM/DeepSeek-math-exploration 的 Tomescu 猜想反例（$H(3,7)$ 去掉 12 个三元组使任意 4 集含被去三元组、$f(7,3)\ge23>21=\psi(7,3)$）机制为「显式极小 witness 加精确整数核验」，可迁移者仅判别性 control 证书格式（R2412-A 门已实例化），不可迁移其数学结论与小 $n$ 反例范式：P1a 是率级 argument 型，$(L)$ 不可约核为公开 Kahn $k=2$。该库成果组无一涉及 ER 去环数、反馈顶点集、伪森林或 Bethe 自由能；仓库为活动主页与报告而非同行评议来源，标 `UNVERIFIED`，不入证明链。'''

REVIEW = r'''R2412 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区固定图精确证书加一条率级形式化 no-go，不推进 $(U)$／$(L)$／P1a。硬伤：H1 (i)(iii) 的因式分解与 R2409-A(vi) 的 $P(p)$ 是同一对象的 Bernstein 显式化，属定义级重排（平凡），增量只在 (ii)(iv)(v)(vi)；H2 (ii) 的 $E_0$ 阶二项矩恒等式是精确有限图定理，但与 ER whp $(L)$ 的连接条件于 $K/n\to\kappa$（§2.3 接触仅 `COMPUTATIONALLY_VERIFIED`），$C_j$ 的率级行为未定标，不得宣称给出 $(L)$ 的证明路径；H3 (iii) 的 $\tilde Q/Q$ 不含 $Z_B$，Bethe 层 $o(n)$ 相消未被解决只被定位；H4 (v) 的 no-go 只排除「仅依赖零点模下界」型论证，不排除几何平均型、多变量 polydisc 的非均匀信息或零点角度分布，禁止读作「Lee–Yang 路线整体判死」；H5 门为 $n\le8$ 的 1130 图且退化类计数占多数，非退化 340 例单独全过但 $n\le66$ 剖面未做；H6 判别性 control 的正确解与恒等式部分同源，但双引擎全 $2^n$ 枚举、union-DP、整数多项式精确整除与 10 个故意错解提供非同源判别；H7 numpy `roots` 仅作定标，$\mathrm{ord}_{w=1}M_H=E_0$ 与 $\min_\ell\vert z_\ell\vert\le\kappa$ 均由精确整数与 Newton 恒等式给出，无浮点入门；H8 未触及 Kahn／$(L)$ 不可约核本身，只收窄其坐标与排除一条队首。升档路径：甲，$E_0$ 阶二项矩与 $j_0$、$\varphi(\kappa)$ 对表（最高价值）；乙，$\tilde Q/Q$ 接 $Z_B$；丙，围道零点计数接 $\gamma_{\rm alg}=\log c+o(1)$；丁，$n\le66$ 精确谱定标。改进以通过审查为准：H1–H8 已如实标注并写平凡性自证，未把 1130/1130 门全绿或 10 错解全拒读作 $(L)$ 进展；本条实质推进是率级 no-go 加 statement fidelity 修正，不是 P1a 的证明。'''

IDX_ADD = r'''
### R2412-A 脚本（2026-11-13；零温 Möbius 因式分解、跨模型冻结因子消去与零-free 域 no-go）

- `r2412/zero_temp_mobius.py` — 主门：$M_H(w)=(1-w)^{E_0}Q(w)$ 精确因式分解与阶恰性、$N_K=(-1)^{E_0+1}\sum_jC_j\binom{j}{E_0-1}$ 顶层有限和、$\tilde Z_G/I_H=\tilde Q/Q$ 跨模型税消去、$\frac1n\log N_K=-\frac1n\sum_\ell\log\vert z_\ell\vert$ 与 $\min_\ell\vert z_\ell\vert\le\kappa$ 的零-free no-go、Bernstein 平凡性自证；1130 图全 $2^n$ 双引擎、sympy 140 图符号残差 0、Fraction 精确、21 项判据 1130/1130、判别性 control 接受 5 正确解拒绝 10 故意错解。JSON `finiten/r2412_zero_temp_mobius_full.json`，日志 `logs/r2412_zero_temp_mobius_full.log` 与 `logs/r2412_stdout.log`。
- 口径禁令（R2412-A，§11.6）：因式分解属定义级重排，增量在精确有限和、跨模型税、fidelity 修正与 no-go；(ii)(iv) 率级外延条件于 $K/n\to\kappa$；$\tilde Q/Q$ 不含 $Z_B$，Bethe 层 $o(n)$ 相消未证；(v) 只排除零点模下界型论证；门为 $n\le8$，$n\le66$ 剖面未做；空腔读数与浮点残差不入证明链；未证 $(U)$／$(L)$／P1a。
'''


def main():
    raw = io.open(DOC, "rb").read()
    s0 = raw.decode("utf-8")
    assert hashlib.sha256(raw).hexdigest().startswith(EXPECT_SHA), "external writer: sha mismatch"
    orig_lines = len(s0.split("\n"))
    orig_bytes = len(raw)
    assert "\r" not in s0 and "\t" not in s0 and "|" not in s0, "pre-write format violation"

    # backup before any write
    os.makedirs(BAK, exist_ok=True)
    bpath = os.path.join(BAK, "随机图去环数_2026-11-13_pre-r2412.md")
    if not os.path.exists(bpath):
        shutil.copy2(DOC, bpath)
    assert os.path.getsize(bpath) == orig_bytes, "backup size mismatch"

    s = s0
    # 1. R block into §2 (unique anchor)
    a = "\n### 2.5 三枚障碍与同源核\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + R + "\n\n### 2.5 三枚障碍与同源核\n", 1)

    # 2. §0.0 in-place replacement (single state block)
    h, rest = s.split("### 0.0 当前前线\n", 1)
    assert s.count("### 0.0 当前前线\n") == 1
    body, tail = rest.split("### 0.1 对象与目标", 1)
    assert "### " not in body, "§0.0 block contains extra section header"
    s = h + SEC00 + "\n\n### 0.1 对象与目标" + tail

    # 3. §10.3 GAP-11
    a = "\n### 10.4 统一障碍\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + GAP + "\n\n### 10.4 统一障碍\n", 1)

    # 4. §10.5 queue head
    a = "当前队首（R2411-A 后）："
    assert s.count(a) == 1
    s = s.replace(a, QUEUE + "\n\n历史队首（R2411-A 后）：", 1)

    # 5. §11.2 errata
    a = "### 11.2 撤回与勘误（引用旧值前必查）\n\n"
    assert s.count(a) == 1
    s = s.replace(a, a + ERRATA + "\n\n", 1)

    # 6. §11.4 external precedent
    a = "### 11.4 错误案例（E 表）\n\n"
    assert s.count(a) == 1
    s = s.replace(a, a + EXTERNAL + "\n\n", 1)

    # 7. §11.6 review
    a = "\n## 12 当前状态、依赖地图与下一步\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + REVIEW + "\n\n## 12 当前状态、依赖地图与下一步\n", 1)

    # resolve (delta lines, delta bytes) self-consistently
    dl = db = 0
    for _ in range(8):
        t = s.replace("__DL__", "+%d" % dl).replace("__DB__", "+%d" % db)
        b = t.encode("utf-8")
        ndl = len(t.split("\n")) - orig_lines
        ndb = len(b) - orig_bytes
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    s = t
    assert "__DL__" not in s and "__DB__" not in s

    # post-write format assertions
    assert "\r" not in s and "\t" not in s and "|" not in s, "post-write format violation"
    assert s.count("$") % 2 == 0, "unbalanced dollar delimiters"
    assert s.count("### 0.0 当前前线") == 1
    assert s.count("**R2412-A") == 1
    assert s.count("当前队首（R2412-A 后）") == 1
    assert s.startswith("# 随机图去环数")

    b = s.encode("utf-8")
    tmp = DOC + ".r2412.tmp"
    with io.open(tmp, "wb") as f:
        f.write(b)
    os.replace(tmp, DOC)

    # script index (only allowed location)
    raw2 = io.open(IDX, "rb").read()
    s2 = raw2.decode("utf-8")
    assert "### R2412-A 脚本" not in s2
    s2 = s2.rstrip("\n") + "\n" + IDX_ADD
    tmp2 = IDX + ".r2412.tmp"
    with io.open(tmp2, "wb") as f:
        f.write(s2.encode("utf-8"))
    os.replace(tmp2, IDX)

    # verify on-disk
    chk = io.open(DOC, "rb").read()
    cs = chk.decode("utf-8")
    print("ORIG", orig_lines, orig_bytes)
    print("NEW ", len(cs.split("\n")), len(chk))
    print("DELTA", "+%d" % dl, "+%d" % db)
    print("POST lines/bytes/pipes/tabs/CR/$parity",
          len(cs.split("\n")), len(chk), cs.count("|"), cs.count("\t"),
          cs.count("\r"), cs.count("$") % 2)
    print("backup", bpath, os.path.getsize(bpath))
    print("VERDICT OK")


if __name__ == "__main__":
    main()
