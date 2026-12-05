# -*- coding: utf-8 -*-
"""Append R2166-A, rewrite §0.0 block in place, add E-21 line; report deltas."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2166.md')

R = r'''
R2166-A（$T_{\rm c}$ 的 CP 统一、割点同块因子化与文献定标（Kahn 猜想）；PROVED 加文献加门）：四项。

(i) CP 统一（PROVED）：记 CP$(K,x,y)$ 为 $B(z(K),z(K/(x\sim y)))\succeq0$，其中 $x,y$ 至多一个终端、$K/(x\sim y)$ 为粘合 $x,y$ 并去自环。则 CP$(K,x,y)$ 与 DC$(K+\{xy\},xy)$ 逐字等价：取 $K=H-e$ 得 DC$(H,e)$ 是 CP 实例，取 $K=H$ 得 CCP$(H,xy)$ 是 CP 实例。故 R2164-A 的归纳义务、R2163-A 的树耳义务与 DC 是同一条不等式，$T_{\rm c}$ 全图证明只剩 CP 一条义务。

(ii) 割点同块因子化（PROVED-两行，补 R2150-A 的"不分离"支）：设 $v$ 为 $H$ 的割点、$H=H_1\cup_vH_2$（两块交于 $v$）。若 $u,w$ 在不同侧，$T_{\rm c}\equiv0$（R2150-A）。若 $u,v,w$ 全在同一侧 $H_1$，则任一森林 $F=F_1\sqcup F_2$ 的五类由 $F_1$ 决定，故逐类 $Z_P(H)=Z_P(H_1)\,Z(H_2)$；$Q$ 二次齐次给出
$$T_{\rm c}(H)=Z(H_2)^2\,T_{\rm c}(H_1).$$
于是证明义务整体收缩到无割点的 $H$（$2$-连通核），"$v$ 是割点但不分离 $u,w$"这一此前未覆盖的情形闭合。

(iii) 文献定标（检索式 "negative correlation arboreal gas / forest edge indicators"，arXiv math.PR 与 math.CO）：$T_{\rm c}\succeq0$ 系数级即 Kahn 猜想（亦见 Winkler 提法、Grimmett–Winkler 系统研究；一般图加权版本仍 OPEN）。2026 年新增：Altar Çiçeksiz–Ravichandran（arXiv:2610.00549，2026-09-30）对 $R_{ef}(Z^{\mathcal F}_G)=H_0\lambda^{2n-4}+H_1\lambda^{2n-5}+O(\lambda^{2n-6})$ 给出 $H_0=\tau(G)^2u_e(f)^2\ge0$，$H_0=0$ 时 $H_1=\tau(G)^2\sum_{g=xy\in E(G)}(\tilde v_e(x)\tilde v_f(y)-\tilde v_e(y)\tilde v_f(x))^2\ge0$，以等势分解刻画 $H_0=H_1=0$，并在 $\lambda>C_G$ 时得负相关；同文 Thm 1.9 闭合 $K_n$ 上 $q<1$ 随机簇（权重 $\ge1$、全 $q$、$q$ 幂级数逐系数非负），$K_n$ 均匀森林全 $n$ 另见 arXiv:2609.26134，series-parallel 的 SOS 证书为 Erickson（arXiv:1008.3660），一般拟阵版被 Seymour–Welsh $\mathcal S_8$ 否证。度数对齐：$z$ 分量次数 $\le n-1$，$T_{\rm c}$ 的 $t^{2n-2}$ 与 $t^{2n-3}$ 两壳恒零，故最高非零壳正是 $t^{2n-4}$，与文献顶壳同指标；该对齐尚未核对 $H_0$ 的数值。

(iv) 单侧分解全否（COMPUTATIONALLY_VERIFIED）：$B$ 的正负块不存在可单独支付的子块——$P_2=(y_a+y_c)(x_b+x_c)-y_n(x_e-x_c)$ 在 $11\,044$ 例零违例，镜像 $P_1=(x_a+x_c)(y_b+y_c)-x_n(y_e-y_c)$ 失败 $4\,324/11\,044$（最小见证星 $K_{1,3}$、终端为三叶、$e$ 为叶边，$P_1=-t^2-t^3$）；交叉块 $W_1=x_Ay_B+y_Ax_B-x_ny_e-y_nx_e$ 失败 $1\,911/8\,977$（同星 $W_1=-t^2$，三棱柱含 $-t^3$ 项）。故 $B$ 与 $T_{\rm c}$（R2152-A）同型：证书必须同时用到全部九格，任何代数重分组都不更强。

(v) 文献 Remark 1.6 的口径修正（计算见证）：该文记相邻对（$e=ab$、$f=bc$）的 $H_0=0$ 当且仅当"$b$ 是割点"并断言此时两指示变量独立。取 $H$ 为边 $uw$ 加三角形 $\{v,a,b\}$、终端 $(u,v,w)$：$v$ 是割点但不分离 $u,w$，实测 $T_{\rm c}=t(1+t)(1+3t+3t^2)^2$（$t^6$ 系数 $9$，$2n-4=6$），非零。故"割点"须读作"分离 $a,c$ 的割点"，与 R2150-A 的零点定理同域；此修正不影响该文任何定理，只固定口径。

门：CP $42\,124$ 例（$n\le4$ 全部图含断图与重边、$n=5,6$ 抽样、具名 $K_4,K_5,W_4,C_5,K_{3,3}$,三棱柱,$\theta_{222},\theta_{223},Q_3$）零违例；DC $11\,042+11\,842$ 例零违例；割点因子化 $120/120$、分离零点 $120/120$、见证式逐项相等。脚本 `research/finiten/r2166_cp.py`、`r2166_dcprobe.py`、`r2166_dcprobe2.py`、`r2166_splits.py`、`r2166_cutfactor.py`、`r2166_witness.py`；JSON `r2166_cp.json`。与旧结论关系：DC 与 CCP 合并为 CP；"割点不分离"情形闭合；顶两壳归文献、中间壳（次数 $\le 2n-6$）成为 $2$-连通核上唯一剩余系数级缺口；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`（与 R1551-B 一致）。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2166-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP（$B(z(K),z(K/(x\\sim y)))\\succeq0$，统一 DC 与 CCP）为主线，P1a 主链 $(U)$ 的 GAP-4 与 $(L)$ 并行。',
 '净结论：$T_{\\rm c}\\succeq0$ 系数级即 Kahn 猜想（加权森林边负相关，OPEN）；2026-09-30 arXiv:2610.00549 只覆盖顶两壳 $H_0=\\tau^2u_e(f)^2$、$H_1$ 显号与大 $\\lambda$（逐图非有效阈值，$\\lambda=e^{\\beta^*}$ 处不可用）。新证：CP 与 DC 等价；割点同块因子化 $T_{\\rm c}(H)=Z(H_2)^2T_{\\rm c}(H_1)$，故义务只剩 $2$-连通核；$t^{2n-2},t^{2n-3}$ 两壳恒零、最高非零壳为 $t^{2n-4}$（与文献顶壳同指标，待逐例核对）。',
 '单侧分解全否：正负块无任何子块可单独支付（$P_1$ 失败 $4\\,324/11\\,044$、$W_1$ 失败 $1\\,911/8\\,977$，$P_2$ 全过），与 R2152-A 同型。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP-SOS（Erickson）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、割点因子化 $120/120$ 零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$ 加具名族；真类标号多元门 $64+128$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① $2$-连通核的中间壳（次数 $\\le 2n-6$）证书化；② $(U)$ 的 F24 GAP-4 小 $n$ 判定；③ $(L)$ 的 value-level 单点加硬核族（R1551-B 合规重定标）；④ 顶壳 $H_0=\\tau^2u_e(f)^2$ 的逐例核对。文档统计见 §12 末。',
])
i0 = s.find('最新 R = ')
assert s.count('最新 R = ') == 1
j0 = s.find('下一动作：', i0)
assert s.count('下一动作：') == 1
assert 0 < j0 - i0 < 1200
j1 = s.find('\n', j0)
s = s[:i0] + NEW00 + s[j1:]

E = ('E-21 $(BL)$ 系数级与 Kahn 猜想的同一性（含 2026 文献）：$T_{\\rm c}\\succeq0$ 即加权森林的边负相关'
     '（Kahn；Grimmett–Winkler），一般图仍 OPEN；arXiv:2610.00549 只给顶两壳显号与大 $\\lambda$（阈值逐图非有效），'
     'arXiv:2609.26134 只覆盖 $K_n$ 均匀森林，arXiv:1008.3660 只覆盖 series-parallel；一般拟阵版被 Seymour–Welsh $\\mathcal S_8$ 否证。'
     '故不得把大 $\\lambda$ 定理当 $(BL)$ 的闭合依据（$\\lambda=e^{\\beta^*}=\\Theta(1)$ 不在其域内）；活路为 value-level 单点加硬核族与中间壳证书。')
AN115 = '\n### 11.5 工程、验证与算力\n'
assert s.count(AN115) == 1
s = s.replace(AN115, '\n' + E + '\n' + AN115, 1)

assert '\r' not in s and '\t' not in s
tmp = s.replace('@@DELTA@@', 'TMPDELTA')
io.open(P, 'w', encoding='utf-8', newline='\n').write(tmp)
n1 = len(tmp.encode('utf-8')); l1 = tmp.count('\n')
dl = l1 - l0; db = n1 - n0
s = tmp.replace('TMPDELTA', 'Δ行 $+%d$，ΔB $+%d$' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n2 = len(s.encode('utf-8')); l2 = s.count('\n')
print('bytes %+d lines %+d (after delta insertion: bytes %+d lines %+d)' % (n2 - n0, l2 - l0, n2 - n0, l2 - l0))
print('pipes %d dollars_even %s' % (s.count('|'), s.count('$') % 2 == 0))
