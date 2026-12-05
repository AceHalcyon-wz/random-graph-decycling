# -*- coding: utf-8 -*-
"""R2421-A 文档更新：单次原子脚本（备份 + 前缀锚点唯一断言 + 一次 os.replace）。
§0.2 五步：追加 1 个 R 块、原位替换 §0.0、改 §10.3/§10.5、§11.2 修正、
§11.4 错误案例、§11.6 审稿、正文 R2408-A(iii) 旧表述收窄、索引同步。
"""
import io, os, sys, shutil, hashlib, datetime
sys.stdout.reconfigure(encoding='utf-8')
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
IDX = os.path.join(ROOT, 'research', 'README.md')
BK = os.path.join(ROOT, 'logs', 'backups')

R_BLOCK = r'''
**R2421-A（共轭复根族修复 R2415-A(v) 的形式化 no-go、R2408-A(iii) 退化类等价链否证与整数性缺口隔离；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为显式多项式族坐标与 $\nu_n$ 影子测度退化类（跨模型／率级对象，非同坐标证书加密）；对象为 $I(z)=(1+az)^m(1+2pz+qz^2)^M$（$m+2M=K$、$q>p^2$）、$I_H(z)=\sum_{k\le K}N_kz^k$、$\mu_k=N_k/\binom nk$、$\nu_n(j)=\mu_j-\mu_{j+1}$、$s_{\min}=\min\{\vert B\vert:e(B)>\vert B\vert\}$；量词为一切有限简单图与显式族参数 $(n,K,m,p,q)$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链。

(i) 共轭复根族（`PROVED`-符号，跨模型／率级实例化）：$I(z)=(1+az)^m(1+2pz+qz^2)^M$ 的 $y$ 根为 $-a$（$m$ 重）、$-p\pm\mathrm i\sqrt{q-p^2}$（各 $M$ 重），$q>p^2$ 保证非实；$N_1=n$、$N_2=\binom n2$、$N_3=\binom n3$ 三约束消去 $a=(n-2Mp)/m$、$q=(ma^2+4Mp^2-n)/(2M)$ 后余关于 $p$ 的三次多项式 $F=-ma^3+3pma^2+4Mp^3-3pn+n$（sympy 符号残差 0）。$N_K=a^mq^M$。三约束给幂和 $p_1=-n$、$p_2=n$、$p_3=-n$，故 R2420-A 平方和 $\sum(y_\ell+1)^2=-E_0$ 在族上自动成立。

(ii) 形式化 no-go（`COMPUTATIONALLY_VERIFIED`，排除此前未排除路线）：$n=20..160$、$\kappa=0.6..0.9$、$m\in\{1,3,K/5,K/2\}$ 的 37 个精确点全部同时满足 C1（三约束残差 $<10^{-25}$）、C2（正系数、$q>p^2$、虚部能量 $2M(q-p^2)\ge nE_0/K$）、C3（$N_k\le\binom nk$、$\mu_k$ 非增）；$\frac1n\log N_K\in[0.167,0.483]$ 跨度 $\Theta(1)$。率级外推至 $n=2560$ 与 Aitken $\Delta^2$ 给严格正极限 $\Lambda(\kappa)$：$\kappa=0.6/0.7/0.8/0.9$ 依次 $0.408/0.343/0.254/0.140$。故 R2420-A 主恒等式加非实零点加低阶刚性加归一化密度约束整族**不足**交付 $(L)$；「补上 $N_2$ 与非实根即排除 R2415-A(v) 松弛族」被否证。

(iii) 整数性缺口隔离（`PROVED`-全称加 `COMPUTATIONALLY_VERIFIED`）：全部 37 点 $N_4\notin\mathbb Z$（$n=60,K=51,m=3$ 给偏差 $0.49$），首个图依赖层恒为 $k=4$；真图侧全 $2^n$ 双独立引擎在 $n\le6$ 共 33856 图给 $N_1=n$、$N_2=\binom n2$、$N_3=\binom n3$ 全称成立（33856/33856）。故 GAP-11 剩余义务由「图依赖 $N_k$ 全序列」精确化为「$N_k$ 整数性（Möbius 见证超图整系数结构）或 $k\ge s_{\min}$ 的高阶图依赖约束」，低阶恒等式与零点定性不承载 $(L)$。族非图可实现，属松弛 no-go，不读作 $(L)$ 为假。

(iv) R2408-A(iii) 等价链否证（`PROVED`-真图反例，修正旧结论）：完全图 $K_t$（$t=4..12$）给 $\nu_n=\delta_3$、$\mu_3=1$、$N_3=\binom t3$、$K=3<t$、$G$ 非伪森林、$N_K\ne1$；$K_4$ 的 $I(z)=(1+z)^4-z^4=1+4z+6z^2+4z^3$ 有 $y$ 根 $\{-2,-1+\mathrm i,-1-\mathrm i\}$，$p_1=-4$、$p_2=4$、$\sum(y+1)^2=-1=-E_0$（sympy 精确）。$n=5,6$ 全标号图中 3252 个 needle 图给 $N_K=1$ 且 $K<n$（见证 $n=5,m=8,K=4,N=[1,5,10,10,1]$）。故 R2408-A(iii) 的 $\nu_n=\delta_K\iff K=n\iff G$ 伪森林 $\iff N_K=1$ 三段为假；正确全称刻画为 $\nu_n=\delta_K\iff\mu_K=1\iff N_K=\binom nK\iff s_{\min}=K+1$（$K<n$），全 $2^n$ 普查 $n=4,5,6$ 共 33856 图、10368 个 $\nu_n=\delta_K$ 图 10368/10368 成立、零反例。§11.2 登记，§10.5 队首③ 剔除条件同轮改为 $\mu_K=1$。

(v) 平凡性与口径自检（`PROVED`）：(i) 的消元与平方和是 Newton–Girard 加 Bernstein 反演的代数重排（平凡）；(iv) 的 $K_4$ 零点由 $(1+z)^4-z^4$ 因式分解直接读出（定义级）。增量在 (ii) 的形式化 no-go 与率极限、(iii) 的整数性缺口隔离、(iv) 的旧结论否证。R2420-A 平方和与 $N_3$ 刚性在这些真图上 13/13 仍成立，R2408-A(i)(ii)(iv)(v) 与 R2407-A 不受影响；被否的是 R2408-A(iii) 的等价链本身。$E_0=0$ 退化类（$G$ 本身伪森林）满足 $\nu_n=\delta_K$ 且 $K=n$，是 (iv) 的真子集，不构成修正后刻画的反例。率极限条件于族参数外推，标 `COMPUTATIONALLY_VERIFIED` 非定理。

(vi) 门：`research/r2421/conjugate_family.py`、`degenerate_counterexample.py`、`rate_and_integrality.py`；JSON `decycling_results/finiten/r2421_conjugate_family.json`、`r2421_degenerate_counterexample.json`、`r2421_smin_equivalence.json`、`r2421_rate_integrality.json`；日志 `logs/r2421_stdout.log`、`r2421b_stdout.log`、`r2421c_stdout.log` 及三个同名 `.log`。sympy 消元三次式与系数恒等式 6/6 符号残差 0、$K_4$ 零点 5/5 符号残差 0；mpmath dps 60 三约束点 37/37 全过、率级外推 $n\le2560$；全 $2^n$ 子集双独立引擎（DSU 与 BFS）$n\le6$ 共 33856 图零失配、$n\le5$ 全标号加 $n=6$ 随机 1200 加 11 具名共 2309 图零失配；判别性 control 三组依次 9/9、9/9、6/6 全判别，含构造性主动错解（$q\mapsto\lambda q$、$\lambda\in\{0.6,0.8,1.2,1.5,2,3\}$ 共 48 次扰动给密度失败 32、虚部失败 11、单调失败 32）与 2 项 mutation；浮点只作筛查。

(vii) 适用与残余：恒等式无条件、有限简单图、无 $o(1)$；率极限与整数性缺口为 `COMPUTATIONALLY_VERIFIED`，不作全称率定理；$N_k$ 整数性的内点显号证书未给，$(L)$ 未证；未接 $Z_B$，Bethe 层 $o(n)$ 相消未触及。改进：甲，把 Möbius 见证超图 $C_j$ 的整系数结构写成 $k\ge s_{\min}$ 带号和的内点显号证书（最高价值）；乙，把 $\Lambda(\kappa)$ 与 R2351-A 相消指数 $\ge\log c$、R2392-A(iii) $\gamma_{\rm alg}=\log c+o(1)$ 对接；丙，在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $L$、$\binom{E_0+L}L$ 与 $\frac1n\sum b_\ell^2$；丁，把共轭族推广到 $M>1$ 个共轭对的整数系数可实现族。未证 $(U)$／$(L)$／P1a。

@@DELTA@@
'''

STATE = r'''### 0.0 当前前线

最新 R = R2421-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2420-A 给零点倒数平方和 $\sum_\ell(y_\ell+1)^2=-E_0$、低阶幂和刚性与实根族全称 no-go；R2421-A 用共轭复根族证明 R2420 主恒等式加非实零点加低阶刚性加归一化密度约束整族仍不足交付 $(L)$。

R2421-A 还否证 R2408-A(iii) 的退化类等价链（完全图 $K_t$ 与 needle 图），给正确全称刻画 $\nu_n=\delta_K\iff\mu_K=1\iff N_K=\binom nK\iff s_{\min}=K+1$，并把 GAP-11 剩余义务隔离为 $N_k$ 整数性或 $k\ge s_{\min}$ 高阶图依赖约束。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 把 $k\ge s_{\min}$ 的带号初等对称和写成 $\tilde Q/Q$ 与 $Z_B$ 的显式有限和，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；② 用 $r-E_0$ 接 R2366-A(iv) 根化税与 R2368-A 口径税；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $L$、$\binom{E_0+L}L$、$\frac1n\sum b_\ell^2$；④ 把 $N_k$ 整数性（Möbius 见证超图）写成内点显号证书；⑤ 证 $s_{\min}=o(n)$ whp 去条件化 R2413-A(iv)。
'''

GAP11 = r'''
GAP-11 十二更新（R2421-A）：R2420-A 把义务退到 $k>L$ 的带号初等对称和；R2421-A 用共轭复根族给形式化 no-go——满足 $N_1=n$、$N_2=\binom n2$、$N_3=\binom n3$、正系数、非实根（$q>p^2$）、虚部能量 $\ge nE_0/K$、$N_k\le\binom nk$、$\mu_k$ 非增的显式族仍有 $\frac1n\log N_K\to\Lambda(\kappa)>0$（$\kappa=0.6/0.7/0.8/0.9$ 给 Aitken 极限 $0.408/0.343/0.254/0.140$），故补上 $N_2$ 与非实根不足交付 $(L)$；剩余义务精确隔离为 $N_k$ 整数性（37 点全部 $N_4\notin\mathbb Z$）或 $k\ge s_{\min}=4$ 的高阶图依赖约束。状态 `GAP`。
'''

QUEUE = r'''当前队首（R2421-A 后）：① 把 $k\ge s_{\min}$ 的带号初等对称和写成 $\tilde Q/Q$ 与真实 BP 不动点 $Z_B$ 的显式有限和，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型，最高价值）；② 用 R2420-A(ii) 的 $r-E_0$ 接 R2366-A(iv) 根化税与 R2368-A 口径税，检验两支是否可由同一显号结构分离；③ 在 $n\le66$ 精确谱定标 $L$、$\binom{E_0+L}L$、$\frac1n\sum b_\ell^2$、$J/n$、$S_-/n$ 与 $N_{K-1}/N_K$，剔除 $\nu_n=\delta_K$ 退化类（R2421-A 修正：剔除条件为 $\mu_K=1$，非 $K=n$）；④ 用 Möbius 见证超图的整系数结构把 $N_k$ 整数性写成内点显号证书，并验证其在 R2421-A 共轭族上不成立；⑤ 证 $s_{\min}=o(n)$ whp 去条件化 R2413-A(iv)。禁止再用双分次森林计数作压缩接口、纯 Laplacian 谱率级论证、单侧 $J$／$S_-$ 界、$(C_j)$ 矩层级加纯约束族、Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶、纯归一化密度约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族、全实根／Lee–Yang 型零点族（R2420-A(vi)）、低阶系数恒等式加非实零点加密度约束族（R2421-A）。

'''

CORR = r'''
退化类等价链修正（R2421-A）：R2408-A(iii) 称 $\nu_n=\delta_K\iff K=n\iff G$ 本身是伪森林 $\iff N_K=1\iff\mu_K=1$；完全图 $K_t$（$t=4..12$）给 $\nu_n=\delta_3$、$\mu_3=1$、$N_3=\binom t3$、$K=3<t$、$G$ 非伪森林，3252 个 needle 图（$n=5,6$）给 $N_K=1$ 且 $K<n$，故前四段等价为假；正确全称刻画 $\nu_n=\delta_K\iff\mu_K=1\iff N_K=\binom nK\iff s_{\min}=K+1$（$K<n$），全 $2^n$ 普查 $n=4,5,6$ 共 33856 图、10368 个 $\nu_n=\delta_K$ 图 10368/10368 成立。R2408-A(i)(ii)(iv)(v) 与 R2407-A 不受影响；§10.5 队首③ 剔除条件同轮改为 $\mu_K=1$。
'''

E26 = r'''
E-26 低阶刚性充分性误判（R2421-A）：以「补上 $N_2=\binom n2$ 与非实零点即可排除 R2415-A(v) 松弛族」为推断是错的；共轭复根族满足 $N_1=n$、$N_2=\binom n2$、$N_3=\binom n3$、$q>p^2$、虚部能量 $\ge nE_0/K$、$N_k\le\binom nk$、$\mu_k$ 非增全部条件，仍给 $\frac1n\log N_K\to\Lambda(\kappa)>0$；判死的是「低阶系数恒等式加非实零点加密度约束」整族，不是某一族。
'''

REVIEW = r'''
R2421 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区显式反例构造加一条旧结论否证，不推进 $(U)$／$(L)$／P1a 完成；价值在把 R2420-A 的 no-go 强度收窄、把 GAP-11 剩余义务隔离到整数性／高阶图依赖层，并修正 R2408-A(iii) 的全称错误。硬伤：H1 平凡性（消元三次式与 $K_4$ 零点因式分解是 Newton–Girard 加二项展开的定义级重排，优先权让出；增量只能表述为 no-go、缺口隔离与旧结论否证）；H2 定义域（共轭族 $N_k\notin\mathbb Z$，非图可实现，是松弛 no-go，不得读作 $(L)$ 反例；真图反例 $K_t$ 是 $c$ 固定 ER 的零测集，$\kappa=3/t\to0$ 不落在 P1a 的 $\kappa=\kappa_q$ 工作点，故只否证 R2408-A(iii) 的全称等价链，不触及 $(L)$ 在 ER 上 whp 成立）；H3 率级（$\Lambda(\kappa)$ 由 $n\le2560$ 外推加 Aitken，标 `COMPUTATIONALLY_VERIFIED`，不得写成解析定理；$\kappa$ 与 ER 的 $c$ 未对接）；H4 必要非充分（整数性隔离是排除法结论，未给「整数性 $\Rightarrow(L)$」的证书，(iv) 的 $s_{\min}=K+1$ 等价在 $K<n$ 时给 $N_K=\binom nK=e^{H(\kappa)n}$ 反与 $(L)$ 冲突，但这类图在 ER 上 whp 不存在，须显式区分全称与 whp）；H5 口径（顶点 pf 计数 $N_k$ 与边森林计数 $I_j$ 未混用；$E_0=0$ 退化类显式剔除；$K_t$ 的 $\kappa\to0$ 与 §2.3 的 $\kappa\to\kappa_q$ 是不同极限，禁止迁移）；H6 门覆盖（构造性主动错解 48 次扰动给密度／虚部／单调失败 32/11/32，判别力由主动反例而非全绿承担；全 $2^n$ 双引擎 33856 图以 $n\le6$ 为主，率级未验）；H7 statement fidelity（(ii) 的 no-go 只在显式族参数域成立，不是「任何方法不足」；(iv) 否证的是等价链前四段，$\nu_n=\delta_K\iff\mu_K=1$ 段保留；未由对称化恒等式循环读出 $(L)$ 已证）；H8 文献（本轮未做库外检索，沿用 R2420-A 的 E-25 登记，未把任何检索判断固化为前提）。升档路径：甲，把 Möbius 见证超图的整系数结构写成 $k\ge s_{\min}$ 带号和的内点显号证书（最高价值）；乙，把 $\Lambda(\kappa)$ 接 R2351-A $\ge\log c$ 与 R2392-A(iii) $\gamma_{\rm alg}$；丙，在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后去条件化；丁，构造 $M>1$ 个共轭对且 $N_k\in\mathbb Z$ 的图可实现族以检验整数性是否充分。改进以通过审查为准：H1–H8 已如实标注，未把 37/37 门全绿、24 项 control 判别或 10368/10368 普查一致读作 $(L)$ 进展；本弧实质推进是形式化 no-go、瓶颈隔离与旧结论否证，不是 P1a 的证明。
'''

IDX_ADD = r'''

### R2421-A 脚本（2026-11-15；共轭复根族 no-go、R2408-A(iii) 否证与整数性隔离）

- `r2421/conjugate_family.py` — 主门：$N_1=n,N_2=\binom n2,N_3=\binom n3$ 三约束消元为三次式、37 点共轭复根族全部满足低阶恒等式加非实根加密度约束而 $\frac1n\log N_K\in[0.167,0.483]$；构造性主动错解 48 次扰动、判别性 control 9/9。JSON `finiten/r2421_conjugate_family.json`，日志 `logs/r2421_stdout.log` 与 `logs/r2421_conjugate_family.log`。
- `r2421/rate_and_integrality.py` — 率级外推至 $n=2560$ 与 Aitken $\Delta^2$ 给 $\Lambda(0.6/0.7/0.8/0.9)=0.408/0.343/0.254/0.140$、整数性缺口（$N_4\notin\mathbb Z$）、已证恒等式清单 13 项逐条核对。JSON `finiten/r2421_rate_integrality.json`，日志 `logs/r2421c_stdout.log` 与 `logs/r2421_rate_integrality.log`。
- `r2421/degenerate_counterexample.py` — 真图反例否证 R2408-A(iii)：完全图 $K_t$（$t=4..12$）给 $\nu_n=\delta_3$ 但 $K=3<t$、$N_K=\binom t3$，3252 个 needle 图给 $N_K=1$ 且 $K<n$；正确刻画 $\nu_n=\delta_K\iff\mu_K=1\iff N_K=\binom nK$；全 $2^n$ 普查 33856 图（另存 `finiten/r2421_smin_equivalence.json`）。日志 `logs/r2421b_stdout.log` 与 `logs/r2421_degenerate_counterexample.log`。
- 口径禁令（R2421-A，§11.6）：共轭族非图可实现，属松弛 no-go，不得读作 $(L)$ 反例；$\Lambda(\kappa)$ 是 `COMPUTATIONALLY_VERIFIED` 外推、非解析定理；$K_t$ 的 $\kappa\to0$ 与 P1a 的 $\kappa\to\kappa_q$ 是不同极限，禁止迁移；整数性隔离是排除法结论、未给充分性证书；未证 $(U)$／$(L)$／P1a。
'''

OLD_R2408 = (r'''(iii) 退化类（`PROVED` 加显式见证）：$\nu_n=\delta_K\iff K=n\iff G$ 本身是伪森林 '''
             r'''$\iff N_K=1\iff\mu_K=1$；此时 $\mathcal L_n\equiv0$、$\mathcal U_n=\Sigma_n$、$(L)$ 平凡成立，'''
             r'''而 $\kappa=1$ 使 R2407-A(iv) 的 $\kappa<1$ 前提、R2250-A 天花板与两相位率定理全部失效。'''
             r'''精确门中 $n=10,m=8$ 与 $n=12,m=10$ 两例（均为森林）命中；'''
             r'''ER 2-核 whp 该退化类概率 $\to0$，但任何 $n\le16$ 有限谱定标 $\frac1n\log\nu_n(K)$ '''
             r'''或斜率读数必须显式剔除该类，否则被退化点污染。这是 R2260-A 读法 (A) 裁决的影子测度版补漏。''')

NEW_R2408 = (r'''(iii) 退化类（`PROVED` 加显式见证；等价链已由 R2421-A 收窄）：'''
             r'''$\nu_n=\delta_K\iff\mu_K=1\iff N_K=\binom nK\iff s_{\min}=K+1$（$K<n$ 时）；'''
             r'''森林子类另有 $K=n$、$N_K=1$、$\kappa=1$，此时 $\mathcal L_n\equiv0$、$\mathcal U_n=\Sigma_n$、'''
             r'''$(L)$ 平凡成立而 $\kappa=1$ 使 R2407-A(iv) 的 $\kappa<1$ 前提、R2250-A 天花板与两相位率定理失效。'''
             r'''原等价链 $\nu_n=\delta_K\iff K=n\iff G$ 伪森林 $\iff N_K=1$ 三段由完全图 $K_t$（$t\ge4$，'''
             r'''$\kappa=3/t\to0$）与 3252 个 needle 图否证，见 §11.2；对一般 $\nu_n=\delta_K$ 类 $(L)$ 是否平凡成立'''
             r'''须逐类验证，不由 $\nu_n=\delta_K$ 单独推出。精确门中 $n=10,m=8$ 与 $n=12,m=10$ 两例（均为森林）命中；'''
             r'''ER 2-核 whp 该退化类概率 $\to0$，但任何 $n\le16$ 有限谱定标 $\frac1n\log\nu_n(K)$ '''
             r'''或斜率读数必须显式剔除该类（剔除条件为 $\mu_K=1$，非 $K=n$），否则被退化点污染。'''
             r'''这是 R2260-A 读法 (A) 裁决的影子测度版补漏。''')

def main():
    os.makedirs(BK, exist_ok=True)
    raw0 = io.open(DOC, 'rb').read()
    txt0 = raw0.decode('utf-8')
    stamp = datetime.datetime.now().strftime('%Y-%m-%d')
    bak = os.path.join(BK, '随机图去环数_%s_pre-R2421.md' % stamp)
    shutil.copy2(DOC, bak)
    assert io.open(bak, 'rb').read() == raw0, 'backup mismatch'
    assert hashlib.sha256(io.open(bak, 'rb').read()).hexdigest() == hashlib.sha256(raw0).hexdigest()

    lines0 = txt0.count('\n'); bytes0 = len(raw0)
    t = txt0

    # 1) §0.0 原位替换
    a = t.index('### 0.0 当前前线'); b = t.index('### 0.1 对象与目标')
    assert t.count('### 0.0 当前前线') == 1 and t.count('### 0.1 对象与目标') == 1 and a < b
    t = t[:a] + STATE + '\n' + t[b:]

    # 2) R 块追加到 §2.4 节末
    anchor = '### 2.5 三枚障碍与同源核'
    assert t.count(anchor) == 1
    t = t.replace(anchor, R_BLOCK.strip('\n') + '\n\n' + anchor, 1)

    # 3) §10.3 GAP-11 十二更新
    a4 = '### 10.4 统一障碍'
    assert t.count(a4) == 1
    t = t.replace(a4, GAP11.strip('\n') + '\n\n' + a4, 1)

    # 4) §10.5 队首
    old_head = '当前队首（R2420-A 后）：'
    assert t.count(old_head) == 1
    t = t.replace(old_head, QUEUE.rstrip('\n') + '\n\n历史队首（R2420-A 后）：', 1)

    # 5) 正文 R2408-A(iii) 收窄
    assert t.count(OLD_R2408) == 1, 'R2408-A(iii) anchor count %d' % t.count(OLD_R2408)
    t = t.replace(OLD_R2408, NEW_R2408, 1)

    # 6) §11.2 修正
    a5 = '### 11.3 口径与实现踩坑（D 表精简）'
    assert t.count(a5) == 1
    t = t.replace(a5, CORR.strip('\n') + '\n\n' + a5, 1)

    # 7) §11.4 错误案例
    a6 = '### 11.5 工程、验证与算力'
    assert t.count(a6) == 1
    t = t.replace(a6, E26.strip('\n') + '\n\n' + a6, 1)

    # 8) §11.6 审稿
    a7 = '## 12 当前状态、依赖地图与下一步'
    assert t.count(a7) == 1
    t = t.replace(a7, REVIEW.strip('\n') + '\n\n' + a7, 1)

    # 9) 差分回填（迭代位数自洽）
    ph = '@@DELTA@@'
    assert t.count(ph) == 1
    dl = t.count('\n') - lines0
    db_with_ph = len(t.encode('utf-8')) - bytes0
    base = db_with_ph - len(ph.encode('utf-8'))
    db = base
    for _ in range(6):
        line = '$(\\Delta\\text{行},\\Delta B)$：+%d, +%d。' % (dl, db)
        db_new = base + len(line.encode('utf-8'))
        if db_new == db: break
        db = db_new
    line = '$(\\Delta\\text{行},\\Delta B)$：+%d, +%d。' % (dl, db)
    t = t.replace(ph, line, 1)
    assert ph not in t

    # 格式四查
    enc = t.encode('utf-8')
    assert b'\r' not in enc and b'\t' not in enc and b'\x0b' not in enc
    assert not enc.startswith(b'\xef\xbb\xbf')
    assert '|' not in t, 'forbidden pipe'
    bad = [i+1 for i, L in enumerate(t.split('\n')) if L.count('$') % 2]
    assert not bad, 'unbalanced dollars on lines %s' % bad[:10]
    assert t.count('### 0.0 当前前线') == 1 and t.count('**R2421-A') == 1
    assert t.count('当前队首（R2421-A 后）') == 1

    tmp = DOC + '.r2421.tmp'
    with io.open(tmp, 'wb') as f: f.write(enc)
    os.replace(tmp, DOC)

    # 索引同步
    itxt = io.open(IDX, 'rb').read().decode('utf-8')
    assert 'R2421-A 脚本' not in itxt and itxt.count('### R2420-A 脚本') == 1
    assert '|' not in IDX_ADD and all(L.count('$') % 2 == 0 for L in IDX_ADD.split('\n'))
    itxt = itxt.rstrip('\n') + IDX_ADD
    itmp = IDX + '.r2421.tmp'
    with io.open(itmp, 'wb') as f: f.write(itxt.encode('utf-8'))
    os.replace(itmp, IDX)

    raw1 = io.open(DOC, 'rb').read()
    print('BACKUP', bak)
    print('DOC lines %d -> %d (delta %+d), bytes %d -> %d (delta %+d)' % (
        lines0, raw1.count(b'\n'), raw1.count(b'\n')-lines0,
        bytes0, len(raw1), len(raw1)-bytes0))
    print('sha256', hashlib.sha256(raw1).hexdigest())
    print('pipes', raw1.count(b'|'), 'CR', raw1.count(b'\r'), 'TAB', raw1.count(b'\t'))
    print('REPORTED_DELTA', line)
    print('IDX lines', itxt.count('\n'), 'bytes', len(itxt.encode('utf-8')))

if __name__ == '__main__':
    main()
