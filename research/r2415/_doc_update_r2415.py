# -*- coding: utf-8 -*-
"""R2415-A atomic doc update: one R block covering the five cross-model
arcs R2415..R2419, plus §0.0, §10.3, §10.5, §11.4, §11.6, script index."""
import io, os, shutil, hashlib

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
DOC = os.path.join(ROOT, "随机图去环数.md")
IDX = os.path.join(ROOT, "research", "README.md")
BAK = os.path.join(ROOT, "logs", "backups")

R = r'''**R2415-A（跨模型口径转换的平凡性审计、谱—森林 Cauchy–Binet 恒等式、Mahler–Jensen 双侧分解与零点坐标显式反例族；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为 arboreal gas 边集森林 GF／独立边参照到 1-定向 site–bond／Bethe 口径，以及顶点／边双分次接口态空间；对象为有限简单图、$\mathcal N_G(j,s)=\#\{F\ \text{森林}:\vert F\vert=j,\vert V(F)\vert=s\}$、$\Xi_G(\lambda,u)=\sum_Fu^{\vert F\vert}\lambda^{\vert V(F)\vert}(1+\lambda)^{n-\vert V(F)\vert}$、$I_H(z)=\sum_{k\le K}N_kz^k$、$L_G$ 及其谱 $\mu_j$、$I_H^{(a,b)}(z)=(1+z/a)(1+z/b)^{K-1}$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链。

(i) 双分次森林计数平凡性判定（`PROVED`-no-go 加 `COMPUTATIONALLY_VERIFIED`）：$\Xi_G(\lambda,u)=(1+\lambda)^n\sum_Fu^{\vert F\vert}p^{\vert V(F)\vert}$（sympy 残差 0）；在 2245 图（$n\le5$ 全标号图加 $n=6$ 随机）全 $2^m$ 森林枚举与 Möbius 反演双引擎零失配，按 $(n,\mathcal N_G(j,s))$ 分 170 组、0 组出现多个 $I_H$；R2417 用 networkx 精确同构在 1638 图／145 组上给 0 组含多个同构类。故在普查内**双分次森林计数决定图的同构类**，「$\mathcal N_G$ 决定 $I_H$」是平凡结论（§0.4(d) 平凡性检验），不构成跨模型转换进展；该对象不是压缩接口，队首③的「顶点／边双分次接口态空间」在此坐标关闭。率级版本 `OPEN`。

(ii) 谱—森林精确恒等式（`PROVED`，全称有限图）：$\sum_{A\subseteq V}\lambda^{\vert A\vert}\det(\epsilon I_{\vert A\vert}+L_G[A])=\det(I+\lambda(\epsilon I+L_G))=\prod_{j=1}^n(1+\lambda\epsilon+\lambda\mu_j)$（主子式展开）；all-minors 给 $\det(\epsilon I+L_G[A])=\sum_{F\in\mathcal F_{span}(G[A])}\prod_{C\in\pi(F)}(\vert C\vert\epsilon+e_G(C,A^c))$，故 $\epsilon=0$ 系数是**显号非负整数**（分量无外边时为 0）。80 图 sympy 符号残差 0、双引擎（行列式对森林枚举）全过；谱—计数缺口 $D(\lambda)=\det(I+\lambda L_G)-I_H(\lambda)$ 是有限带号和，正负系数并存。

(iii) 根化税的精确渐近分解与谱侧 no-go（`PROVED`）：对连通图 $\det(I+\lambda L_G)$ 的 $\lambda$ 首项度 $n-1$、首项系数 $\prod_{j\ge2}\mu_j$，故 $D(\lambda)=\det(I+\lambda L_G)/I_H(\lambda)\sim\lambda^{E_0-1}\prod_{j\ge2}\mu_j/N_K$；9 个 $E_0\ge1$ 实例精确验证 $\mathrm{lead\_deg}-K=E_0-1$。于是 $\frac1n\log N_K=\lim_{\beta\to\infty}\big[\frac1n\sum_{j\ge2}\log(1+e^\beta\mu_j)-\beta\kappa-\frac1n\log D(e^\beta)\big]$，任何**只用 Laplacian 谱**（arboreal 有根森林 $\alpha=1$ 侧）的率级论证丢失精确因子 $e^{\beta(E_0-1)}$、税 $\frac{E_0-1}{n}\log\lambda=\Theta(1)$，不能交付 $(L)$。这是 R2366-A(iv) 根化税与 §0.0 分支 U-跨模型「$\sigma_B(\beta)$ 的 $o(n)$ 相消」在 P1a 定义域内的精确有限 $n$ 定位；$\det(I+uL_G)$ 落在 $\alpha=1$，不自动是 $(U)$（statement fidelity）。

(iv) $(L)$ 的 Mahler–Jensen 双侧分解（`PROVED`）：记 $I_H$ 零点 $z_1,\dots,z_K$，$J=\frac1{2\pi}\int_0^{2\pi}\log\vert I_H(e^{it})\vert dt=\sum_{\vert z_\ell\vert<1}\log\frac1{\vert z_\ell\vert}=\log M(I_H)\ge0$（Jensen，$a_0=1$）、$S_-=\sum_{\vert z_\ell\vert>1}\log\vert z_\ell\vert\ge0$，由 Vieta $\vert\prod z_\ell\vert=1/N_K$ 得 $\log N_K=J-S_-$，故 $(L)\iff J/n-S_-/n\to0$。两独立引擎（零点模和；无根 FFT 单位圆 Riemann 和，剥离 Mahler 测度 1 的 $(1+z)^t$ 因子）在 30 图上 30/30 一致，Vieta 残差 $<10^{-6}$。形式化 no-go：$J\ge S_-$、$J\ge0$、$S_-\ge0$，且 $\Vert I_H\Vert_2^2=\sum_kN_k^2\ge(\sum_kN_k)^2/(K+1)=e^{\Theta(n)}$，故只控 $J$（$L^2$／Cauchy 系数界／单位圆）或只控 $S_-$（外零点计数／辐角原理）都是单侧，不能交付 $(L)$；$(L)$ 是两个 $\Theta(n)$ 率级量之差为 $o(n)$，为 (O1) 在 Mahler 坐标的显形式（实测 $J/n\in[0,0.461]$、$S_-/n\in[0,0.316]$，仅 `HEURISTIC` 定标）。

(v) 零点坐标显式反例族（`PROVED`-no-go，率级）：$I_H^{(a,b)}(z)=(1+z/a)(1+z/b)^{K-1}$，参数化 $1/a=n-\epsilon$、$(K-1)/b=\epsilon$（$0<\epsilon<n$），零点全实负（Lee–Yang 型）、系数全正、$N_0=1$、$N_1=n$、$\sum_\ell z_\ell^{-1}=-n$、Vieta、Mahler–Jensen、$\min\vert z_\ell\vert\le\kappa$ 全部精确成立；还满足 $N_k\le\binom nk$、$\mu_k=N_k/\binom nk$ 非增、$\nu_n\ge0$。但 $N_K=(n-\epsilon)(\epsilon/(K-1))^{K-1}$，$\frac1n\log N_K$ 在 $\epsilon$ 上连续可调（30 个精确有理点、$n=20,K=16$ 上精确单调、跨 $N_K<1$ 与 $N_K>1$，$\frac1n\log N_K\in[-3.608,0.177]$）；仅加整数性 $N_K\ge1$ 后合法点仍给 $\frac1n\log N_K\ge0.16>0$。故 R2412-A／R2414-A／R2418-A 的**全部恒等式加系数正性加实根性加归一化密度必要约束**整族不足以交付 $(L)$；缺的正是图依赖的 $N_k$ 全序列（等价零点辐角分布），与 R2409-A(x) 的纯密度约束 no-go 同向但坐标不同。该族非图可实现，是松弛 no-go，不读作 $(L)$ 为假。

(vi) 平凡性与口径自检（`PROVED`）：(ii)(iv) 的恒等式是主子式展开与 Jensen／Vieta 的定义级重排（平凡），增量在 (i) 的平凡性判定、(iii) 的税因子定位、(iv) 的双侧 no-go 与 (v) 的显式反例族，四者都是**删除表观路线**；(i) 的同构完全性是 $n\le6$ 有限门，率级 `OPEN`；(iii) 的 $\Theta(1)$ 税只在 9 个 $E_0\ge1$ 小图验，全称性来自首项度论证；(iv) 的两引擎数值只用 mpmath dps 50 与 FFT 定标，代数恒等式精确；(v) 的族违反 $N_K$ 整数性与图可实现性，故不进证明链作存在性断言；未把门全绿读作 $(U)$／$(L)$ 进展。

门：`research/r2415/bigraded_crossmodel.py`、`r2416/cauchy_binet_spectral.py`、`r2417/crossmodel_audit.py`、`r2418/mahler_jensen.py`、`r2419/zero_witness_family.py`；JSON `decycling_results/finiten/r2415_bigraded_crossmodel_full.json`、`r2416_cauchy_binet_spectral_forest.json`、`r2417_crossmodel_audit_full.json`、`r2418_mahler_jensen_full.json`、`r2419_zero_witness_family.json`；日志 `logs/r2415_stdout.log` 至 `r2419_stdout.log`；sympy 符号残差 0（$\Xi$ 恒等式、主子式、二项反演、$N_1=n$ 参数化）、Fraction／整系数精确、全 $2^m$ 森林与全 $2^n$ 子集双引擎、networkx 精确同构、mpmath dps 50 零点加 Newton 精修、FFT 单位圆 $2^{16}$ 点 Riemann 和；判别性 control 依次接受 5／5／4／6／7 个正确恒等式并拒绝 10／9／5／8／9 个故意错解（含口径混用、符号翻转、平凡域、单侧界、同源伪影）；退化类显式剔除（$K=n$、$E_0=0$、空图、$n$ 不匹配的伪见证）。

适用与残余：全部恒等式与 no-go 无条件、无 $o(1)$、无空腔；(iii) 的率级陈述条件于 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`）；(iv)(v) 不排除含图依赖 $N_k$ 的方法，也不排除 $(U)$ 侧 Jensen 围道（R2191-A）；Bethe 层 $\sigma_B(\beta)$ 的 $o(n)$ 相消未证；未证 $(U)$／$(L)$／P1a。改进：甲，把 (iii) 的 $\lambda^{E_0-1}\prod\mu_j/N_K$ 写成 $\tilde Q/Q$ 与 $Z_B$ 的显式有限和，给 $\sigma_B(\beta)$ 判据（跨模型，最高价值）；乙，用 (iv) 的 $J$ 与 $A(\kappa)$ 平方积分对表，检验双侧量的率是否可分离；丙，在 $n\le66$ 精确谱定标 $J/n$、$S_-/n$ 与 $\frac1n\log N_K$；丁，沿 §10.4 用图依赖 $N_k$ 构造内点显号恒等式（R2409-A(x) 唯一存活方向）。外部来源迁移判定：github.com/DeepMathLLM/DeepSeek-math-exploration 的 Tomescu 反例与本次检索（Shearer 半径、Scott–Sokal LLL／polydisc 等价）只提供「显式 witness 加独立核验」格式，不提供 $(U)$／$(L)$ 不等式，已登记 §11.4 E-22，不入证明链。$(\Delta\text{行},\Delta B)$：__DL__, __DB__。
'''

SEC00 = r'''### 0.0 当前前线

最新 R = R2415-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2412-A 证 $M_H=(1-w)^{E_0}Q$、$N_K=(-1)^{E_0+1}\sum_jC_j\binom j{E_0-1}$、$\tilde Z_G/I_H=\tilde Q/Q$、$\frac1n\log N_K=-\frac1n\sum\log\vert z_\ell\vert$ 与零-free 域 no-go；R2413-A 证矩层级与 $E_0$ 偶时 $\exists C_j<0$；R2414-A 证二项反演并判死矩层级信息量。

R2415-A 对跨模型四类载体逐一判决：双分次森林计数在 $n\le6$ 决定同构类（平凡）；$\sum_A\lambda^{\vert A\vert}\det(\epsilon I+L_G[A])=\det(I+\lambda(\epsilon I+L_G))$ 给谱侧缺口 $\sim\lambda^{E_0-1}\prod\mu_j/N_K$，纯谱论证付 $\Theta(1)$ 根化税；Mahler–Jensen 给 $\log N_K=J-S_-$，$(L)$ 是两 $\Theta(n)$ 双侧量之差为 $o(n)$；显式族 $(1+z/a)(1+z/b)^{K-1}$ 满足全部恒等式加正系数加实根仍可调 $\frac1n\log N_K$。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 把 $\lambda^{E_0-1}\prod\mu_j/N_K$ 写成 $\tilde Q/Q$ 与 $Z_B$ 的显式有限和给 $\sigma_B(\beta)$ 判据；② 用 $J$ 接 §2.4 的 $A(\kappa)$ 平方积分检验双侧率可分离性；③ 在 $n\le66$ 精确谱定标 $J/n$、$S_-/n$ 与 $N_{K-1}/N_K$；④ 沿 §10.4 构造图依赖 $N_k$ 的内点显号恒等式。'''

GAP = r'''GAP-11 十更新（R2415-A）：R2414-A 把义务退回图依赖 $N_k$；R2415-A 给四类跨模型载体的形式化判决——双分次森林计数平凡（决定同构类）、Laplacian 谱侧付 $\Theta(1)$ 根化税 $\lambda^{E_0-1}$、Mahler–Jensen 的 $\log N_K=J-S_-$ 要求两个 $\Theta(n)$ 量精确相消、显式零点族证明全部恒等式加正系数加实根加密度约束整族不足。剩余义务精确为「含图依赖 $N_k$ 全序列（等价零点辐角分布）的内点显号恒等式」，且该恒等式必须同时给出 $J$ 与 $S_-$ 的匹配双侧界；`COMPUTATIONALLY_VERIFIED` 的同构完全性与 30 图率定标不作率级证据。状态 `GAP`。'''

QUEUE = r'''当前队首（R2415-A 后）：① 把 R2415-A(iii) 的 $\lambda^{E_0-1}\prod_{j\ge2}\mu_j/N_K$ 用 R2412-A(iii) 的 $\tilde Q/Q$ 与真实 BP 不动点 $Z_B$ 写成显式有限和，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型，最高价值）；② 用 R2415-A(iv) 的 $J=\log M(I_H)$ 接 §2.4 的 $A(\kappa)=h(\kappa)-2\kappa\int\sinh^2$ 平方积分，检验 $J$ 与 $S_-$ 的率是否可由同一显号结构分离；③ 在 $n\le66$ 精确谱定标 $J/n$、$S_-/n$、$\frac1n\log N_K$ 与 $N_{K-1}/N_K$，剔除 $K=n$ 退化类；④ 沿 §10.4 用图依赖 $N_k$ 全序列构造内点显号恒等式（R2409-A(x) 唯一存活方向），并验证其在 R2415-A(v) 显式族上不成立；⑤ 证 $s_{\min}=o(n)$ whp 去条件化 R2413-A(iv)。禁止再用双分次森林计数作压缩接口、纯 Laplacian 谱率级论证、单侧 $J$／$S_-$ 界、$(C_j)$ 矩层级加纯约束族、Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶、纯归一化密度约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族。'''

KILL = r'''E-24 跨模型载体判死（R2415-A，查询词 = Shearer radius independence polynomial Scott Sokal Lovasz local lemma / DeepMath Tomescu hypergraph counterexample / Cauchy Binet principal minor Laplacian all minors matrix tree）：双分次 arboreal 森林计数 $\mathcal N_G(j,s)$ 在 $n\le6$ 普查内决定图同构类，故以其为「顶点／边双分次压缩接口」平凡（`COMPUTATIONALLY_VERIFIED`，率级 `OPEN`）；纯 Laplacian 谱论证丢失 $\lambda^{E_0-1}$ 因子；只控 Mahler 测度 $J$ 或只控外零点矩 $S_-$ 都是单侧；$I_H^{(a,b)}=(1+z/a)(1+z/b)^{K-1}$ 显式族满足全部已证恒等式加系数正性加实根性加密度必要约束而 $\frac1n\log N_K$ 可调，故「零点坐标恒等式整族」不能交付 $(L)$。该族非图可实现，属松弛 no-go；不得读作 $(L)$ 为假或 $\mathcal G$ 已判否。'''

REVIEW = r'''R2415 弧（含 R2416–R2419）：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区跨模型结构诊断加三条形式化 no-go，不推进 $(U)$／$(L)$／P1a。硬伤：H1 (ii)(iv) 的 Cauchy–Binet 主子式展开与 Jensen／Vieta 是定义级重排（平凡），增量只在 (i) 平凡性判定、(iii) 税因子、(iv) 双侧 no-go、(v) 显式反例族，且四者均为负结果；H2 (i) 的同构完全性是 $n\le6$ 的 1638 图有限门（145 组、0 组多同构类），未给率级或全称证明，不得写成「双分次森林计数是完全不变量」；H3 (iii) 的 $\Theta(1)$ 税只在 9 个 $E_0\ge1$ 小图验，全称性来自 $\mathrm{lead\_deg}-K=E_0-1$ 的符号论证，且 $\det(I+uL_G)$ 属 $\alpha=1$ 有根森林口径，不自动是 $(U)$，statement fidelity 已标注；H4 (iv) 的 $J$ 双引擎含 mpmath 50 位求根与 FFT Riemann 和（浮点），代数恒等式虽精确但率读数仅为 `HEURISTIC` 定标，30 图不能外推 ER；H5 (v) 的显式族违反 $N_K$ 整数性与图可实现性，是松弛 no-go，禁止读作 $(L)$ 的反例或 $\mathcal G$ 判否；H6 判别性 control 的正确解与恒等式部分同源，双引擎（全 $2^m$ 森林对 Möbius、行列式对森林枚举、零点模和对无根 FFT）、sympy 符号残差与每弧 8–10 个故意错解提供非同源判别；H7 五弧连续落在 $(N_k,c_j,C_j,Q,L_G,z_\ell)$ 同一坐标族，虽经 T 校准命中 arboreal／site–bond 与双分次接口，但未产生新的跨模型不等式，$(L)$ 的不可约核（公开 Kahn $k=2$）未被触及；H8 (iv) 的 $J\le\frac12\log\sum N_k^2$ 与 R2409-A(x) 的 $\Vert I_H\Vert_2$ 率上界同源，未给新率函数；H9 外部 GitHub 来源为活动主页，数学结论标 `UNVERIFIED`，只迁移证书格式。升档路径：甲，把 $\lambda^{E_0-1}\prod\mu_j/N_K$ 接 $Z_B$（最高价值，直接对 §0.0 分支 U-跨模型开放项）；乙，$J$ 接 $A(\kappa)$ 平方积分；丙，$n\le66$ 精确谱定标；丁，转向图依赖 $N_k$ 的内点显号恒等式并在 R2415-A(v) 族上验证不成立。改进以通过审查为准：H1–H9 已如实标注，未把 30/30 两引擎一致或 control 全绿读作 $(L)$ 进展；本条实质推进是窗口收窄与四条路线判死，不是 P1a 的证明。'''

IDX_ADD = r'''
### R2415-A 脚本（2026-11-14；跨模型载体平凡性审计、谱—森林恒等式、Mahler–Jensen 与零点坐标反例族）

- `r2415/bigraded_crossmodel.py` — 双分次 arboreal 森林计数 $\mathcal N_G(j,s)$ 与 $I_H$ 的判别：2245 图全 $2^m$ 森林双引擎、$(n,\mathcal N_G)$ 分组 170 组 0 组多 $I_H$。JSON `finiten/r2415_bigraded_crossmodel_full.json`，日志 `logs/r2415_stdout.log`。
- `r2416/cauchy_binet_spectral.py` — $\sum_A\lambda^{\vert A\vert}\det(\epsilon I+L_G[A])=\det(I+\lambda(\epsilon I+L_G))$ 与 all-minors 展开、谱—计数缺口；80 图 sympy 残差 0。JSON `finiten/r2416_cauchy_binet_spectral_forest.json`。
- `r2417/crossmodel_audit.py` — 平凡性审计：networkx 精确同构 1638 图／145 组 0 组多同构类；缺口渐近 $\lambda^{E_0-1}\prod\mu_j/N_K$；9 例符号验证。JSON `finiten/r2417_crossmodel_audit_full.json`。
- `r2418/mahler_jensen.py` — $\log N_K=J-S_-$（Jensen 加 Vieta），双引擎（零点模和／无根 FFT 单位圆 Riemann 和，剥离 $(1+z)^t$）30/30 一致。JSON `finiten/r2418_mahler_jensen_full.json`。
- `r2419/zero_witness_family.py` — 显式族 $(1+z/a)(1+z/b)^{K-1}$：满足全部恒等式加正系数加实根加密度约束，$\frac1n\log N_K$ 在 30 精确有理点可调（$[-3.608,0.177]$）；sympy 残差 0。JSON `finiten/r2419_zero_witness_family.json`。
- 口径禁令（R2415-A，§11.6）：恒等式属定义级重排；同构完全性仅 $n\le6$ 有限门；显式族非图可实现，属松弛 no-go，不得读作 $(L)$ 反例；浮点读数仅 `HEURISTIC` 定标；未触及 Kahn／$(L)$ 不可约核与 Bethe 层 $o(n)$ 相消；未证 $(U)$／$(L)$／P1a。'''


def main():
    raw = io.open(DOC, "rb").read()
    s0 = raw.decode("utf-8")
    orig_lines, orig_bytes = len(s0.split("\n")), len(raw)
    assert "\r" not in s0 and "\t" not in s0 and "|" not in s0
    assert s0.count("**R2414-A") == 1 and "**R2415-A" not in s0
    pre_sha = hashlib.sha256(raw).hexdigest()[:16]

    os.makedirs(BAK, exist_ok=True)
    bpath = os.path.join(BAK, "随机图去环数_2026-11-14_pre-r2415.md")
    if not os.path.exists(bpath):
        shutil.copy2(DOC, bpath)
    assert os.path.getsize(bpath) == orig_bytes

    s = s0
    a = "\n### 2.5 三枚障碍与同源核\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + R + "\n\n### 2.5 三枚障碍与同源核\n", 1)

    h, rest = s.split("### 0.0 当前前线\n", 1)
    body, tail = rest.split("### 0.1 对象与目标", 1)
    assert "### " not in body
    s = h + SEC00 + "\n\n### 0.1 对象与目标" + tail

    a = "\n### 10.4 统一障碍\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + GAP + "\n\n### 10.4 统一障碍\n", 1)

    a = "当前队首（R2414-A 后）："
    assert s.count(a) == 1
    s = s.replace(a, QUEUE + "\n\n历史队首（R2414-A 后）：", 1)

    a = "### 11.4 错误案例（E 表）\n\n"
    assert s.count(a) == 1
    s = s.replace(a, a + KILL + "\n\n", 1)

    a = "\n## 12 当前状态、依赖地图与下一步\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + REVIEW + "\n\n## 12 当前状态、依赖地图与下一步\n", 1)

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
    assert "\r" not in s and "\t" not in s and "|" not in s
    assert s.count("$") % 2 == 0
    assert s.count("### 0.0 当前前线") == 1
    assert s.count("**R2415-A") == 1
    assert s.count("当前队首（R2415-A 后）") == 1
    assert s.startswith("# 随机图去环数")

    tmp = DOC + ".r2415.tmp"
    with io.open(tmp, "wb") as f:
        f.write(s.encode("utf-8"))
    os.replace(tmp, DOC)

    s2 = io.open(IDX, "rb").read().decode("utf-8")
    assert "### R2415-A 脚本" not in s2
    s2 = s2.rstrip("\n") + "\n" + IDX_ADD
    tmp2 = IDX + ".r2415.tmp"
    with io.open(tmp2, "wb") as f:
        f.write(s2.encode("utf-8"))
    os.replace(tmp2, IDX)

    chk = io.open(DOC, "rb").read()
    cs = chk.decode("utf-8")
    print("PRE_SHA", pre_sha)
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
