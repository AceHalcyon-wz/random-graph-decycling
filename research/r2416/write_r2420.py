# -*- coding: utf-8 -*-
"""R2420-A 文档更新：单次原子脚本（备份 + 前缀锚点唯一断言 + 一次 os.replace）。
严格 §0.2 五步：追加 1 个 R 块、原位替换 §0.0、改 §10.3/§10.5、§11.2 勘误、
§11.6 审稿、§11.4 文献登记、正文 R2415-A(v) 口径收窄、research/README.md 索引同步。
UTF-8 无 BOM、LF、无 tab/CR；禁竖线。
"""
import io, os, sys, shutil, hashlib, datetime
sys.stdout.reconfigure(encoding='utf-8')
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
IDX = os.path.join(ROOT, 'research', 'README.md')
BK = os.path.join(ROOT, 'logs', 'backups')

R_BLOCK = r'''
**R2420-A（零点倒数平方和恒等式、低阶幂和刚性、实根族全称 no-go 与 $(L)$ 尾部显号载体定位；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `CONDITIONAL` 加 `GAP`）**：T 校准为顶点／边双分次零点倒数坐标（跨模型，非同坐标证书扩张）；对象为有限简单图、$I_H(z)=\sum_{k\le K}N_kz^k=\prod_{\ell=1}^K(1-y_\ell z)$（$y_\ell=z_\ell^{-1}$）、$E_0=n-K$、$Q(t)=(1-t)^KI_H(t/(1-t))=\prod_\ell(1+w_\ell t)$（$w_\ell=-1-y_\ell$）、$L=\min(K,s_{\min}-1)$、$Z^{\rm edge}_G(w)=\sum_{F\ \text{forest}}w^{\vert F\vert}$；量词为一切有限简单图、一切 $1\le r\le L$、一切 $0\le k\le K$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链。

(i) 内点显号平方和恒等式（`PROVED`，全称、精确、无 $o(1)$）：任意 $n\ge2$ 有限简单图有 $K\ge2$、$N_1=n$、$N_2=\binom n2$（任意二点诱导子图是森林），Newton 给 $p_1=\sum_\ell y_\ell=-n$、$p_2=\sum_\ell y_\ell^2=n$，故 $\sum_{\ell=1}^K(y_\ell+1)^2=p_2+2p_1+K=-E_0$；等价 $Q$ 侧 $\sum_\ell w_\ell=E_0$、$\sum_\ell w_\ell^2=-E_0$、$Q(1)=\prod_\ell(1+w_\ell)=N_K$。

(ii) 跨模型孪生（`PROVED`，全称、精确）：边分次 $Z^{\rm edge}_G(w)=\prod_{\ell=1}^{d}(1-Y_\ell w)$（$d=n-\mathrm{comp}$）在简单图上 $[w^1]=m$、$[w^2]=\binom m2$，故 $p_1(Y)=-m$、$p_2(Y)=m$、$\sum_\ell(Y_\ell+1)^2=d-m=-r(G)$，$r(G)=m-n+\mathrm{comp}=\dim H_1(G;\mathbb Z)$ 为第一 Betti 数；由命题 C 与 $\varphi\ge E_0$ 得 $E_0\le r$ 全称成立（94 例一致）。顶点侧 $-E_0$ 与边侧 $-r$ 是同一平方和恒等式在两种分次上的读数，差 $r-E_0=\Theta(n)$ 是 R2366-A(iv) 根化税与 R2368-A 口径税在零点坐标的对应量；两侧定义域不同，不给跨侧不等式（§0.4(d)）。

(iii) 低阶幂和刚性与有限显号和（`PROVED`，全称、精确）：$N_k=\binom nk$ 对 $k<s_{\min}$，故 $p_r(y)=(-1)^rn$ 对 $1\le r\le L$ 与图无关；Newton 递推算 $p_r(w)=(-1)^{r+1}E_0$ 对 $r\le L$，$e_k(w)=\binom{E_0+k-1}k$ 对 $0\le k\le L$，hockey-stick 给 $N_K=\sum_{k=0}^Ke_k(w)=\binom{E_0+L}L+\sum_{k=L+1}^Ke_k(w)$，且 $e_k(w)=\sum_{j\le k}(-1)^{k-j}\binom{K-j}{k-j}N_j$（Bernstein 反演）。这是 R2362-A(i) 的 $\prod(1+u_i)-(1+\sum u_i)=\sum_{\vert S\vert\ge2}\prod u_i\succeq_{\rm coeff}0$ 范式在率级对象上的精确有限显号主项版：前 $L+1$ 项完全图无关。

(iv) $(L)$ 尾部显号载体定位（`PROVED`-恒等式加 `CONDITIONAL`-率）：$E_0=\Theta(n)$、$L=O(\log_\kappa n)$ 时 $\binom{E_0+L}L=e^{O(L\log n)}=e^{o(n)}$，故 $(L)\iff\big\vert\sum_{k>L}e_k(w)\big\vert=e^{o(n)}$；图无关刚性主项自动满足界，$(L)$ 全部义务落在 $k>L$ 的 $\Theta(n)$ 个带号初等对称多项式上。条件于 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`）与 $s_{\min}=\Theta(\log_\kappa n)$ whp（R2189-A(ii)）；这是 R2401-A(viii) 零点幂和载体在 P1a 定义域内的有限多项式版，绕开其级数收敛 `GAP`。

(v) 非实零点必然性与虚部能量下界（`PROVED`，全称、精确）：$E_0\ge1$ 时 $\sum(y_\ell+1)^2=-E_0<0$ 排除全实 $y_\ell$，故 $I_H$ 必有非实零点；写 $y_\ell=a_\ell+\mathrm i b_\ell$，由 $\sum a_\ell=-n$、$\sum(a_\ell^2-b_\ell^2)=n$ 与 Cauchy–Schwarz 得 $\sum_\ell b_\ell^2\ge\frac{n^2}K-n=\frac{nE_0}K$，率级 $\frac1n\sum b_\ell^2\ge\frac{1-\kappa}\kappa-o(1)$（`CONDITIONAL` 于接触）。这给 R2415-A 所指零点辐角分布义务第一个全程定量必要条件。

(vi) 实根族全称 no-go（`PROVED`-obstruction）：任何满足 $N_0=1$、$N_1=n$、$N_2=\binom n2$、$K<n$ 的多项式必非全实根；证：全实根给 $p_2\ge p_1^2/K=n^2/K>n$（Cauchy–Schwarz），与 $p_2=n$ 矛盾。故 R2411-A(v)／R2415-A(v) 的实根／Lee–Yang 型零点族整族不落在 P1a 定义域，不能作 $(L)$ 的反例或证书载体；这判死一条此前未排除的路线（实根性假设）。

(vii) R2415-A(v) 显式族口径收窄（`PROVED`-no-go，修正旧结论）：$I_H^{(a,b)}(z)=(1+z/a)(1+z/b)^{K-1}$、$1/a=n-\epsilon$、$(K-1)/b=\epsilon$ 有 $N_2=\binom n2-D(\epsilon)$，$D(\epsilon)=\frac{n(n-1)}2-n\epsilon+\frac K{2(K-1)}\epsilon^2$，$\min_{\epsilon\in(0,n)}D=\frac{n(n-K)}{2K}=\frac{nE_0}{2K}>0$ 于 $\epsilon^\ast=\frac{n(K-1)}K$；该点 $1/a=1/b=n/K$ 即等根配置、Cauchy–Schwarz 取等（20/20 exact）。故该族偏离 (i) 恰 $2D\ge\frac{nE_0}K=\Theta(n)$，其 $\frac1n\log N_K$ 可调的自由度全部来自违反最低阶图依赖恒等式 $N_2=\binom n2$；R2415-A(v) 的「全部恒等式加正系数加实根加密度约束整族不足」应读作「不含 $N_2=\binom n2$ 的恒等式族不足」，§11.2 登记。

(viii) 平凡性与口径自检（`PROVED`）：(i)(ii)(iii) 是 Newton–Girard 加 $N_2=\binom n2$ 的定义级重排（平凡），$Q(1)=N_K$ 是 Bernstein 变换定义；库外先例（查询词 = power sums of zeros independence polynomial Newton identities rigidity of low coefficients／forest generating function zeros squared displacement Betti number cycle rank identity）：arXiv:2603.28828（截断 plethystic 保持前 $n$ 个幂和，2026-08 未审稿）与 arXiv:1807.09129（Holant 由前 $k$ 系数算前 $k$ 个逆幂和）确含该代数格式，$r=m-n+\mathrm{comp}=\dim H_1$ 为标准事实；三者只提供格式、与 P1a 无数学结论重叠，标 `UNVERIFIED`、不入证明链、不固化为长期前提。增量在 (iv) 的图无关刚性主项与尾部定位、(v) 的非实零点与 $\Theta(n)$ 虚部能量、(vi)(vii) 的实根族排除与 $D$ 闭式、(ii) 的 Betti 数孪生；率级陈述条件于 $K/n\to\kappa$ 与 $s_{\min}=\Theta(\log_\kappa n)$，$n\le6$ 门不验证 $\Theta(n)$ 分离；$E_0=0$ 退化类（$G$ 本身伪森林）下 $I_H=(1+z)^n$ 全实根且 (i) 取等 0，是无余量点，不得读作 (v)(vi) 的反例。

(ix) 门：`research/r2416/zero_point_square_sum.py`、`imaginary_energy_probe.py`；JSON `decycling_results/finiten/r2416_zero_point_square_sum.json`、`r2416_imaginary_energy.json`；日志 `logs/r2416_stdout.log`、`r2416_imag_stdout.log` 及同名 `.log`。sympy 1.14 十三项符号残差 0（含 $D_{\min}$ 闭式、hockey-stick、Bernstein 反演、$Q(1)=N_K$、低阶幂和刚性、$e_k(w)$ 递推、边侧孪生）；Fraction 精确 140 显式族点与 96 偏离点全过（$D\ge\frac{nE_0}{2K}$ 140/140、偏离 $=2D$ 96/96、等根紧性 20/20）；全 $2^n$ 子集双独立引擎（DSU 与 BFS）在 2309 图（$n\le5$ 全标号 1099、$n=6$ 随机 1200、11 具名）零失配，$N_1,N_2,N_3$ 与 $p_1,p_2,p_3$ 各 2309/2309、2309/2309、2307/2307（余 2 例 $K<3$ 退化类显式剔除），平方和 2309/2309、$Q$ 系数和 2309/2309、$N_K$ 分拆 2309/2309、低阶幂和刚性 9529/9529、$p_r(w)$ 刚性 9529/9529、$e_k(w)$ 刚性 7220/7220；全 $2^m$ 边子集在 500 图给 $\sum(Y+1)^2=-r$ 500/500、$p_1,p_2$ 496/496 与 477/477（余为 $d<1,2$ 退化类）；mpmath dps 60 加 numpy.roots 加 sympy nroots 三求根引擎在 13 具名图给 $\sum b_\ell^2\ge\frac{nE_0}K$ 13/13（$K_4$ 为 2 对 $\frac43$、$K_6$ 为 8.488 对 6）；判别性 control 接受 1 组正确恒等式、拒绝 8 个故意错解（$p_2=n^2$、$N_2=\binom n2-1$、平方和 $=+E_0$、实根族满足 $N_2=\binom n2$、多重图 $[w^2]=\binom m2$、边侧右端 $-E_0$、$\sum z_\ell=-n$、刚性外推到 $k\le K$）并含 2 项 mutation（$N_2\mapsto N_2+1$ 破平方和、$Q(1)=N_K$ 不受影响），11/11 判别；显式实根族 3 个 $(n,K)$ 点全被虚部下界拒绝。浮点只作筛查，无空腔读数入门。

(x) 适用与残余：全部恒等式无条件、有限简单图、无 $o(1)$；率级条件于 $K/n\to\kappa$ 与 $s_{\min}=\Theta(\log_\kappa n)$；$\big\vert\sum_{k>L}e_k(w)\big\vert$ 的显号证书未给，$(L)$ 未证；Betti 侧未接 $Z_B$，Bethe 层 $o(n)$ 相消未触及。改进：甲，把 $\sum_{k>L}e_k(w)$ 写成 $\tilde Q/Q$ 与 $Z_B$ 的显式有限和给 $\sigma_B(\beta)$ 判据（队首①，最高价值）；乙，把 $\frac{1-\kappa}\kappa$ 与 R2351-A 相消指数 $\ge\log c$、R2392-A(iii) $\gamma_{\rm alg}=\log c+o(1)$ 对接；丙，在 $n\le66$ 精确谱定标 $L$、$\binom{E_0+L}L$ 与 $\frac1n\sum b_\ell^2$；丁，把 $r-E_0$ 写成 $L_G$ 谱与 $N_k$ 的显式有限和。未证 $(U)$／$(L)$／P1a。

@@DELTA@@
'''

STATE = r'''### 0.0 当前前线

最新 R = R2420-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2415-A 给四类跨模型载体的平凡性／双侧／显式族判决；R2420-A 证 $I_H$ 零点倒数平方和 $\sum_\ell(y_\ell+1)^2=-E_0$、边分次孪生 $\sum_\ell(Y_\ell+1)^2=-r(G)$、低阶幂和刚性 $p_r(y)=(-1)^rn$ 对 $r\le L$，并给 $N_K=\binom{E_0+L}L+\sum_{k>L}e_k(w)$ 的有限显号主项分拆。

R2420-A 还证 $E_0\ge1$ 时 $I_H$ 必有非实零点且 $\sum b_\ell^2\ge nE_0/K=\Theta(n)$；任何 $N_1=n$、$N_2=\binom n2$、$K<n$ 的多项式必非全实根，故 R2415-A(v) 显式实根族不在 P1a 定义域（$N_2$ 缺口 $\ge nE_0/(2K)$），其「全部恒等式」表述已按 §11.2 收窄。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `CONDITIONAL` 加 `GAP`。

下一步：① 把 $\sum_{k>L}e_k(w)$ 写成 $\tilde Q/Q$ 与 $Z_B$ 的显式有限和，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型，最高价值）；② 用 $r-E_0$ 在零点坐标的恒等式接 R2366-A(iv) 根化税与 R2368-A 口径税，检验两支是否可分离；③ 在 $n\le66$ 精确谱定标 $L$、$\binom{E_0+L}L$、$\frac1n\sum b_\ell^2$、$J/n$、$S_-/n$ 与 $N_{K-1}/N_K$，剔除 $K=n$ 退化类；④ 沿 §10.4 把 $k>L$ 的带号和写成内点显号平方和或给形式化 no-go；⑤ 证 $s_{\min}=o(n)$ whp 去条件化 R2413-A(iv)。
'''

GAP11 = r'''
GAP-11 十一更新（R2420-A）：由 $N_K=\binom{E_0+L}L+\sum_{k>L}e_k(w)$ 与前 $L+1$ 阶初等对称函数的图无关刚性（$e_k(w)=\binom{E_0+k-1}k$），且 $\binom{E_0+L}L=e^{o(n)}$ 于 $E_0=\Theta(n)$、$L=O(\log_\kappa n)$，剩余义务精确化为「$k>L$ 的带号初等对称多项式之和为 $e^{o(n)}$」；同时 $E_0\ge1$ 时 $I_H$ 必有非实零点、$\sum b_\ell^2\ge nE_0/K=\Theta(n)$，判死实根／Lee–Yang 型零点族整族（$N_2=\binom n2$ 与全实根在 $K<n$ 不相容）。R2415-A(v) 显式族被证不在 P1a 定义域（$N_2$ 缺口 $\ge nE_0/(2K)$），其松弛 no-go 本身不受影响。状态 `GAP`（尾部证书未给），率级条件于 $K/n\to\kappa$ 与 $s_{\min}=\Theta(\log_\kappa n)$。
'''

QUEUE = r'''当前队首（R2420-A 后）：① 把 $\sum_{k>L}e_k(w)$ 写成 $\tilde Q/Q$ 与真实 BP 不动点 $Z_B$ 的显式有限和，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型，最高价值）；② 用 R2420-A(ii) 的 $r-E_0$ 零点平方和差接 R2366-A(iv) 根化税与 R2368-A 口径税，检验两支是否可由同一显号结构分离；③ 在 $n\le66$ 精确谱定标 $L$、$\binom{E_0+L}L$、$\frac1n\sum b_\ell^2$、$J/n$、$S_-/n$ 与 $N_{K-1}/N_K$，剔除 $K=n$ 退化类；④ 沿 §10.4 把 $k>L$ 的带号初等对称和写成内点显号平方和或给形式化 no-go，并验证其在 R2420-A(vi) 已排除的实根族上不成立；⑤ 证 $s_{\min}=o(n)$ whp 去条件化 R2413-A(iv)。禁止再用双分次森林计数作压缩接口、纯 Laplacian 谱率级论证、单侧 $J$／$S_-$ 界、$(C_j)$ 矩层级加纯约束族、Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶、纯归一化密度约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族、全实根／Lee–Yang 型零点族（R2420-A(vi) 已判死）。

'''

CORR = r'''
口径收窄（R2420-A）：R2415-A(v) 的显式族 $I_H^{(a,b)}$ 被称「满足全部恒等式加系数正性加实根加密度约束」；R2420-A(vii) 证其 $N_2=\binom n2-D(\epsilon)$、$D\ge nE_0/(2K)>0$，故该族不在 P1a 定义域、违反最低阶图依赖恒等式 $N_2=\binom n2$；旧表述「全部恒等式」应读作「不含 $N_2=\binom n2$ 的恒等式族」，R2415-A(v) 的松弛 no-go 结论（不足以交付 $(L)$）本身不受影响，但不得再以实根族作定义域内反例或证书载体。
'''

REVIEW = r'''
R2420 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区跨模型精确恒等式加一条全称 no-go，不推进 $(U)$／$(L)$／P1a 完成；价值在把 R2415-A(v) 的「显式实根族」从定义域内反例降格为域外松弛族，并把 $(L)$ 义务收窄到 $k>L$ 的带号初等对称和。硬伤：H1 平凡性（主恒等式是 Newton–Girard 加 $N_2=\binom n2$ 的两行重排，库外先例 arXiv:2603.28828／arXiv:1807.09129 确含该格式，优先权让出；不得称新引理，增量只能表述为应用、no-go 与瓶颈定位）；H2 定义域（$N_2=\binom n2$ 与边侧 $[w^2]=\binom m2$ 都只在有限简单图成立，多重图由平行边破坏，control 5 显式见证；$E_0=0$ 退化类全实根且 (i) 取等，是无余量点而非反例）；H3 率级（$E_0=\Theta(n)$、$L=O(\log_\kappa n)$、$K/n\to\kappa$ 条件于 §2.3 接触与 R2189-A(ii)，$n\le6$ 门不验证 $\Theta(n)$ 分离，$\frac{1-\kappa}\kappa$ 不得写成无条件定理）；H4 必要非充分（$\sum b_\ell^2\ge nE_0/K$ 与 $\sum(y+1)^2=-E_0$ 都不给 $\log N_K$ 的显号上界，不得循环读出 $(L)$）；H5 口径（顶点分次 $-E_0$ 与边分次 $-r$ 是不同定义域的两个读数，$r-E_0$ 与根化税／口径税的对应是构造性对照、未给精确税恒等式，禁止跨侧迁移不等式）；H6 门覆盖（正解 control 与精确引擎同源，判别力由 2 项 mutation、11 个错解与 DSU／BFS 双引擎对撞承担；2309 图以 $n\le6$ 为主，率级未验）；H7 文献（两条 arXiv 与 circuit rank 标准事实只提供格式，标 `UNVERIFIED`、不入链、不固化为长期判死依据）；H8 statement fidelity（(iv) 的 $(L)\iff$ 是**条件于** $K/n\to\kappa$ 与 $L=O(\log_\kappa n)$ 的率级等价，非全称定理；(vi) 的 no-go 只排除全实根族，不排除含非实零点的其他松弛族）。升档路径：甲，给 $\sum_{k>L}e_k(w)$ 的显号平方和或 Cauchy–Binet 证书（最高价值，直接对准唯一剩余义务）；乙，把 $D$ 闭式与 $r-E_0$ 接 R2366-A(iv)／R2368-A 给跨模型税的精确恒等式；丙，在 $n\le66$ 精确谱去条件化 $\frac1n\sum b_\ell^2$ 与 $\binom{E_0+L}L$；丁，把实根 no-go 推广到「零点辐角集中在有限条射线」族。改进以通过审查为准：H1／H2／H3／H4／H5／H6／H7／H8 已如实标注，未把 2309/2309 门全绿、11/11 control 判别或 13/13 三引擎一致读作 $(L)$ 进展；本弧实质推进是全称 no-go 与瓶颈精确定位，不是 P1a 的证明。
'''

E25 = r'''
E-25 库外先例（R2420-A，查询词 = power sums of zeros independence polynomial Newton identities rigidity of low coefficients／forest generating function zeros squared displacement Betti number cycle rank identity）：arXiv:2603.28828（Truncated Plethystic Exponentials Preserve Power Sum Constraints，2026-08 预印本）证 degree-$n$ 截断使 $\sum_i\rho_i^{-k}=\alpha_k$ 对 $k\le n$ 精确；arXiv:1807.09129（Zeros of Holant problems）以 Newton 恒等式 $k c_k=-\sum_{i<k}c_ip_{k-i}$ 由前 $k$ 个系数算前 $k$ 个零点逆幂和；$r(G)=m-n+\mathrm{comp}=\dim H_1(G;\mathbb Z)$ 为图论标准事实。三者只可迁移「由低阶系数精确决定低阶零点幂和」的证书格式，不可迁移其数学结论（与 ER 去环数、$(U)$／$(L)$、Bethe 自由能无交集）；两篇预印本未核原文标 `UNVERIFIED`，不入证明链，不得写入判死清单或固化为拒绝某方向的依据。
'''

IDX_ADD = r'''

### R2420-A 脚本（2026-11-14；零点倒数平方和恒等式、低阶幂和刚性、实根族 no-go）

- `r2416/zero_point_square_sum.py` — 主门：$\sum_\ell(y_\ell+1)^2=-E_0$、边侧孪生 $\sum_\ell(Y_\ell+1)^2=-r(G)$、$p_r(y)=(-1)^rn$ 对 $r\le L$、$p_r(w)=(-1)^{r+1}E_0$、$e_k(w)=\binom{E_0+k-1}k$ 对 $k\le L$、$N_K=\binom{E_0+L}L+\sum_{k>L}e_k(w)$、显式族 $N_2$ 缺口 $D$ 的闭式 $\min D=nE_0/(2K)$ 与等根紧性；sympy 十三项符号残差 0、2309 图全 $2^n$ 双引擎、Fraction 140+96 点、全 $2^m$ 边子集 500 图、判别性 control 11/11。JSON `finiten/r2416_zero_point_square_sum.json`，日志 `logs/r2416_stdout.log` 与 `logs/r2416_zero_point_square_sum.log`。
- `r2416/imaginary_energy_probe.py` — 补充门：$\sum b_\ell^2\ge nE_0/K$ 的 mpmath dps 60 加 numpy.roots 加 sympy nroots 三引擎筛查，13 具名图 13/13；显式实根族 3 个 $(n,K)$ 点全部被拒绝。JSON `finiten/r2416_imaginary_energy.json`，日志 `logs/r2416_imag_stdout.log` 与 `logs/r2416_imaginary_energy.log`。
- 口径禁令（R2420-A，§11.6）：恒等式属 Newton–Girard 定义级重排，优先权让出；实根 no-go 只排除全实根族且限有限简单图；率级陈述条件于 $K/n\to\kappa$ 与 $s_{\min}=\Theta(\log_\kappa n)$；$k>L$ 尾部无显号证书，$(L)$ 未证；$r-E_0$ 与跨模型税的对应是构造性对照、不算精确税恒等式；未证 $(U)$／$(L)$／P1a。
'''

def main():
    os.makedirs(BK, exist_ok=True)
    raw0 = io.open(DOC, 'rb').read()
    txt0 = raw0.decode('utf-8')
    stamp = datetime.datetime.now().strftime('%Y-%m-%d')
    bak = os.path.join(BK, '随机图去环数_%s_pre-R2420.md' % stamp)
    shutil.copy2(DOC, bak)
    assert io.open(bak, 'rb').read() == raw0, 'backup mismatch'
    assert hashlib.sha256(io.open(bak, 'rb').read()).hexdigest() == hashlib.sha256(raw0).hexdigest()

    lines0 = txt0.count('\n'); bytes0 = len(raw0)
    t = txt0

    # 1) §0.0 原位替换（唯一前缀断言）
    a = t.index('### 0.0 当前前线')
    b = t.index('### 0.1 对象与目标')
    assert t.count('### 0.0 当前前线') == 1 and t.count('### 0.1 对象与目标') == 1
    assert a < b
    t = t[:a] + STATE + '\n' + t[b:]

    # 2) R 块追加到 §2.4 节末（§2.5 之前），唯一锚点
    anchor = '### 2.5 三枚障碍与同源核'
    assert t.count(anchor) == 1
    t = t.replace(anchor, R_BLOCK.strip('\n') + '\n\n' + anchor, 1)

    # 3) §10.3 GAP-11 十一更新（插在 §10.4 之前）
    a4 = '### 10.4 统一障碍'
    assert t.count(a4) == 1
    t = t.replace(a4, GAP11.strip('\n') + '\n\n' + a4, 1)

    # 4) §10.5 队首：旧当前队首降为历史，插入新队首
    old_head = '当前队首（R2415-A 后）：'
    assert t.count(old_head) == 1
    t = t.replace(old_head, QUEUE.rstrip('\n') + '\n\n历史队首（R2415-A 后）：', 1)

    # 5) §11.2 勘误
    a5 = '### 11.3 口径与实现踩坑（D 表精简）'
    assert t.count(a5) == 1
    t = t.replace(a5, CORR.strip('\n') + '\n\n' + a5, 1)

    # 6) §11.4 错误案例
    a6 = '### 11.5 工程、验证与算力'
    assert t.count(a6) == 1
    t = t.replace(a6, E25.strip('\n') + '\n\n' + a6, 1)

    # 7) §11.6 审稿结论（插在 §12 之前）
    a7 = '## 12 当前状态、依赖地图与下一步'
    assert t.count(a7) == 1
    t = t.replace(a7, REVIEW.strip('\n') + '\n\n' + a7, 1)

    # 8) 正文 R2415-A(v) 口径收窄（唯一长子串）
    old_claim = '故 R2412-A／R2414-A／R2418-A 的**全部恒等式加系数正性加实根性加归一化密度必要约束**整族不足以交付 $(L)$'
    new_claim = '故 R2412-A／R2414-A／R2418-A 的**不含 $N_2=\\binom n2$ 的恒等式加系数正性加实根性加归一化密度必要约束**整族不足以交付 $(L)$（R2420-A(vii) 收窄：该族 $N_2\\ne\\binom n2$，不在 P1a 定义域）'
    assert t.count(old_claim) == 1, 'R2415-A(v) claim anchor count %d' % t.count(old_claim)
    t = t.replace(old_claim, new_claim, 1)

    # 9) 差分回填
    delta_lines = t.count('\n') - lines0
    delta_bytes_probe = len(t.encode('utf-8')) - bytes0
    delta_line_text = '$(\\Delta\\text{行},\\Delta B)$：+%d, +%d。' % (delta_lines, delta_bytes_probe)
    t = t.replace('@@DELTA@@', delta_line_text, 1)
    assert '@@DELTA@@' not in t

    # 格式四查
    enc = t.encode('utf-8')
    assert b'\r' not in enc and b'\t' not in enc and b'\x0b' not in enc
    assert not enc.startswith(b'\xef\xbb\xbf')
    assert '|' not in t, 'forbidden pipe'
    bad = [i+1 for i, L in enumerate(t.split('\n')) if L.count('$') % 2]
    assert not bad, 'unbalanced dollars on lines %s' % bad[:10]
    assert t.count('### 0.0 当前前线') == 1
    assert t.count('**R2420-A') == 1

    # 单次原子写
    tmp = DOC + '.r2420.tmp'
    with io.open(tmp, 'wb') as f:
        f.write(enc)
    os.replace(tmp, DOC)

    # 索引同步（独立文件，一次写）
    itxt = io.open(IDX, 'rb').read().decode('utf-8')
    assert itxt.count('### R2415-A 脚本') == 1
    itxt = itxt.rstrip('\n') + IDX_ADD
    assert '|' not in itxt
    bad2 = [i+1 for i, L in enumerate(itxt.split('\n')) if L.count('$') % 2]
    assert not bad2, 'idx unbalanced dollars %s' % bad2[:10]
    itmp = IDX + '.r2420.tmp'
    with io.open(itmp, 'wb') as f:
        f.write(itxt.encode('utf-8'))
    os.replace(itmp, IDX)

    raw1 = io.open(DOC, 'rb').read()
    print('BACKUP', bak)
    print('DOC lines %d -> %d (delta %+d), bytes %d -> %d (delta %+d)' % (
        lines0, raw1.count(b'\n'), raw1.count(b'\n')-lines0,
        bytes0, len(raw1), len(raw1)-bytes0))
    print('sha256', hashlib.sha256(raw1).hexdigest())
    print('pipes', raw1.count(b'|'), 'CR', raw1.count(b'\r'), 'TAB', raw1.count(b'\t'))
    print('REPORTED_DELTA', delta_line_text)
    print('IDX lines', itxt.count('\n'), 'bytes', len(itxt.encode('utf-8')))

if __name__ == '__main__':
    main()
