# -*- coding: utf-8 -*-
"""Append R1856-A, R1857-A, R1857-B, R1858-A, R1858-R."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1

b1 = r'''**R1856-A（$N$ 的逐壳账本与秩法则；`COMPUTATIONAL`）**：把 R1854-A 的 $N$ 按 $t$-幂次分壳。记四项为 $P_1=D\cdot BB'$、$P_2=D(BE+B'E)$、$P_3=BB'E$、$P_4=-AD^2$。**秩法则**：森林按 $\{u,v,w\}$ 的分割型有分量数 $3,2,2,2,1$，故
$$\deg A=n-3,\quad \deg B=\deg B'=\deg E=n-2,\quad \deg D=n-1,$$
于是 $\deg P_1=\deg P_2\le 3n-5$、$\deg P_3\le 3n-6$、$\deg P_4\le 3n-5$；而 $\min\deg P_3=3$、$\min\deg P_1=\min\deg P_4=4$（$\deg D\ge2$、$\deg A\ge0$）。$K_4$（$A=1+3t$，$B=B'=E=t+4t^2$，$D=3t^2+16t^3$）的逐壳账本 $(t^k;\ P_1,P_2,P_3,P_4;\ N)$：
$$t^3:(0,0,1,0;1),\quad t^4:(3,6,12,-9;12),\quad t^5:(40,80,48,-123;45),\quad t^6:(176,352,64,-544;48),\quad t^7:(256,512,0,-768;0).$$
$K_{3,3}$ 的首个负壳是 $t^6$，该壳 $(0,0,27,-9;18)$；Petersen 首负壳 $t^4$：$(1,0,0,-1;0)$——**在该壳上 $P_1$ 与 $P_4$ 精确对消**；$K_4+$耳 首负壳 $t^4$：$(3,6,12,-9;12)$。**三条读法**：（i）顶壳 $t^{3n-5}$ 在全部 $94$ 个测试图（$14$ 具名 $+$ $80$ 随机，$n\le10$）上恒为 $0$——这不是秩法则强制的（$P_1$ 与 $P_4$ 都能取到该壳），见 R1857-A 的证明；（ii）首负壳的位置由「$P_1$ 的最低非零壳」决定：$K_4$ 与 $K_4+$耳 是 $4$，Petersen 是 $4$，$K_{3,3}$ 是 $6$（无三角、终端两两不相邻）；（iii）低壳（$k=3$）上唯一正项是 $P_3$，故「逐壳支配」不可能由单一分项完成（D-303）。

**D-303（逐壳单分项支配：否证）**：在 $120$ 个随机图（$n\le7$，终端随机三元组）上检验「$P_1$ 单独覆盖 $-P_4$」（即每个壳 $[t^k]P_1\ge[t^k]A D^2$）：仅 $20/120$ 通过，最大缺口 $512$（$K_4$，$k=7$）；「$P_3$ 在首负壳上是唯一非零正项」的情形 $7/120$；「$P_2$ 在首负壳非零」$82/120$。**结论**：$N\succeq_{\rm coeff}0$ 的任何证明都必须是**联合**论证（三正项合起来吞掉 $-AD^2$），不能化简为「某一项对所有壳占优」；这条否证与 R1855-A 的「正性非低阶现象」互补——既非单项支配，也非低阶主导。

'''

b2 = r'''**R1857-A（顶壳恒等式：证明；`PROVED`）**：**定理**。设 $G$ 连通，$u,v,w$ 为三个不同顶点，$n=|V|$。则
$$[t^{3n-5}]N=0,\qquad\text{等价地}\qquad BB'+BE+B'E=A\tau ,$$
其中全部量取**极大秩**（无权计数）：$\tau$ 为生成树数，$A$ 为把 $u,v,w$ 分入三个不同分量的生成 3-森林数，$B$ 为「$u,v$ 同分量、$w$ 独立分量」的生成 2-森林数，$B',E$ 同理。更一般地令
$$P=B+B',\quad Q=B+E,\quad R=B'+E\qquad(\text{即分别以 }\{u,w\},\{v,w\},\{u,v\}\text{ 为根集的 }2\text{-森林数})$$
则
$$2(PQ+QR+RP)-(P^2+Q^2+R^2)=4A\tau .$$
**证明三步**。（1）**矩阵-森林定理**：对 Laplacian $L$ 与 $S\subseteq V$，$\det L[V\setminus S]$ 等于以 $S$ 为根集的生成森林数（每个分量恰含一个 $S$ 中元素）。故 $P=\det L[V\setminus\{u,w\}]$、$Q=\det L[V\setminus\{v,w\}]$、$R=\det L[V\setminus\{u,v\}]$、$A=\det L[V\setminus\{u,v,w\}]$、$\tau=\det L[V\setminus\{z\}]$。（2）**Schur 余**：令 $T=\{u,v,w\}$、$R_0=V\setminus T$、$Y=L[T]-L[T,R_0]L[R_0]^{-1}L[R_0,T]$，则 $Y=Y^{\mathsf T}$、$Y\mathbf 1=0$，且对每个 $S\subseteq T$ 有 $\det L[R_0\cup S]=\det L[R_0]\det Y[S]$；取 $S$ 为单点得 $Y_{uu}=Q/A$、$Y_{vv}=P/A$、$Y_{ww}=R/A$。（3）**秩 2 恒等式**：对称 $3\times3$ 且 $Y\mathbf 1=0$ 时三个 $2\times2$ 主子式相等（记公共值 $\kappa$），且 $2(Y_{uu}Y_{vv}+Y_{vv}Y_{ww}+Y_{ww}Y_{uu})-(Y_{uu}^2+Y_{vv}^2+Y_{ww}^2)=4\kappa$；取 $S=\{u,v\}$ 得 $A\kappa=\det L[V\setminus\{w\}]=\tau$。把 (2) 的 $Y_{ii}$ 代入 (3) 并乘 $A^2$ 即得。**恒等延拓**：两端都是边权的多项式，在 $\det L[R_0]\ne0$ 的开集上成立即恒等成立；$n=3$（$R_0=\varnothing$）单独验证。最后 $[t^{3n-5}]N=\tau\,(BB'+BE+B'E-A\tau)$（$P_3$ 的最高次只有 $3n-6$，故不入该壳），得顶壳为零。$\square$
**推论（$\sqrt{\ }$-三角不等式，无条件）**：由
$$(\sqrt P+\sqrt Q+\sqrt R)(-\sqrt P+\sqrt Q+\sqrt R)(\sqrt P-\sqrt Q+\sqrt R)(\sqrt P+\sqrt Q-\sqrt R)=4A\tau\ge0$$
知 $\sqrt{B+B'},\sqrt{B+E},\sqrt{B'+E}$ 是某个（可退化）三角形的三边长，其面积平方为 $A\tau/4$。这是森林计数之间的**新不等式**，不依赖任何猜想；$K_4$：$P=Q=R=8$、$A=3$、$\tau=16$，面积平方 $=12$；Petersen：$P=1558$、$Q=R=1102$、$A=615$、$\tau=1805$，面积平方 $=615\cdot1805/4$；$C_5$：$6,4,4$，$A\tau/4=15/4$（$3{:}4{:}4$ 三角形，退化程度低）。
**门**：`r1857_top_shell.py`（$14$ 具名 $+$ $80$ 随机，顶壳全 $0$；$\deg N\le3n-6$ 全成立）；`r1858_schur_top.py`（$15$ 具名 $+$ $20$ 交替终端三元组 $+$ $46/46$ 可用随机图，每例 $8$ 项检查全真：Schur 恒等式、$Y\mathbf 1=0$、三主子式相等、$A\kappa=\tau$、Heron 恒等式、顶壳消失、乘积分解、极大秩-主子式匹配）。JSON：`r1857_top_shell.json`、`r1858_schur_top.json`。**适用条件**：连通图；极大秩计数；不涉及任何 $t$ 的函数不等式。**局限**：这是**等式**，只处理最高壳，对中低壳的符号问题零信息（见 R1857-R）。

'''

b3 = r'''**R1857-B（$N$ 与 $\Delta$ 的线性化；两条一行恒等式 $+$ 两条否证；`PROVED`）**：
$$N=(D+E)\,\Delta-ZE^2,\qquad \Delta=(B+D)(B'+D)-Z(D-E).$$
（第二式由四量闭式取 $C_{uw}=E+D$、$C_{uvw}=D$ 直接得；第一式由第一式与 $N=(B+D)(B'+D)(E+D)-ZD^2$ 消去 $(B+D)(B'+D)$ 得。）于是
$$\text{三事件不等式 }N\ge0\iff\Delta\ge\frac{ZE^2}{D+E}\iff(B+D)(B'+D)(D+E)\ge ZD^2 .$$
**三条读法**：（i）这给出「三事件 $\Rightarrow$ Kahn $k=2$」的**代数**证明（消元，不用 AM–GM），且把三事件不等式精确刻画为「Kahn $k=2$ $+$ 一项显式松弛 $ZE^2/(D+E)$」；（ii）树上 $N=0$（R1852-A 的零点刻画），故三事件不等式在**每棵树**上取等——它是一条**紧**不等式，而 $\Delta\ge0$ 在树上（$\beta>0$ 时）**有余量**（R1846-A 的 $((1+t)^\beta-t^\beta)^2$ 因子）；这就是三事件路线长期攻不下的结构性原因：它比目标本身强；（iii）把 $N$ 写成**单负项**形式
$$\Delta=BB'+BE+B'E+E(A+E)-AD,$$
负项只有 $-AD$ 一项，与 $N$ 的 $-AD^2$ 同型——两条不等式的困难同源。
**D-304（两条否证）**：(a) $\Delta$ 只有两个「单减项」形式，即上式与 R1831-A 的 $(B+E)(B'+E)-A(D-E)$；把被减量换成 $D-B'$ 或 $D-B$ 的对称伙伴 $(B+D)(B+E)-Z(D-B')$ 与 $(B'+D)(B'+E)-Z(D-B)$ 都**不**等于 $\Delta$（随机 $0/40$，两端非同次数）；被减量必为 $D-E$，即 $u,w$ 的对称性是本质的。(b) 行列式表述的**边界**：$F(x)=\det(tL+\mathrm{diag}(x_u,x_v,x_w))$ 只在**极大秩**上复现五个量（$A=[x_ux_vx_w]F$、$B+B'=[x_ux_w]F$、$B'+E=[x_ux_v]F$、$B+E=[x_vx_w]F$、$D=[x_u]F$ 在极大秩成立，R1857-A 用的正是这一点），一般秩上**失败**（随机 $0/40$ 的 $A$ 系数；仅 $K_{1,3}$ 这类「非终端顶点度为全终端」的图例外）——原因是该行列式只计「每个分量都含终点」的森林，而 $A,B,B',E,D$ 不设此限制。故**不能**把 $N\succeq0$ 直接化成 $tL$ 的 PSD 不等式。
**门**：`r1859_identities.py`（$9$ 具名 $+$ $10$ 交替三元组 $+$ $40/40$ 随机：F1 $40/40$、F2 $40/40$、$N=(D+E)\Delta-ZE^2$ $40/40$、$BB'+BE+B'E=\Delta-E(A+E)+AD$ $40/40$、F3/F4 $0/40$、行列式表述仅 $K_{1,3}$ 通过）。JSON：`r1859_identities.json`。

'''

b4 = r'''**R1858-A（$(M1)$ 的系数级强化：$400/400$；`COMPUTATIONAL`）**：R1843-A 的边加法单调性 $(M1)$ 只在 $t\in\{1/2,1,2,4\}$ 上做过点态比对。本轮把它提升为**系数级**：对随机 $n\le7$、$m\le n+3$ 的图、随机终端三元组与随机增边 $g$（可接终端），检验
$$\Delta(G+g)-\Delta(G)\ \succeq_{\rm coeff}\ 0\qquad\text{与}\qquad \Delta(G)\ \succeq_{\rm coeff}\ 0,$$
$400$ 例**零违例**（两者各 $0/400$ 失败）。同时得到一条**一行证明**的结构事实：加边**不删除**任何森林、也不改变旧森林的型，故五个计数全部系数级单调
$$n_\tau(G+g)=n_\tau(G)+\#\{F\in\tau(G):\ g\text{ 的两端在 }F\text{ 中不连通}\}\ \succeq_{\rm coeff}\ n_\tau(G)\quad(\tau=A,B,B',E,D).$$
**读法**：（i）$(M1)\succeq$ 与树基例（R1846-A：$\Delta(T)$ 为精确平方）合起来即得 $\Delta(G)\succeq_{\rm coeff}0$ 对**一切图**，从而（经 R1220-A 的协方差恒等式）得 Kahn $k=2$ 的**系数级**版本——这是目前最短的证明骨架：只用两件东西，树闭式 $+$ 加边单调性；（ii）$(M1)\succeq$ 的增量可写成增量恒等式
$$\Delta(G+g)-\Delta(G)=C_{uv}\,\delta C_{vw}+C_{vw}\,\delta C_{uv}+\delta C_{uv}\delta C_{vw}+Z\,\delta E+\delta Z\,\delta E-Z\,\delta D-D\,\delta Z-\delta Z\,\delta D,$$
其中 $\delta X:=X(G+g)-X(G)\succeq0$——右端**混合符号**，故 $(M1)\succeq$ 不能由「全单调」自动得到；它是一个**定量吸收**（新森林对 $\delta D$ 的增长必须被 $\delta C_{uv},\delta C_{vw},\delta E$ 的增长吞掉），与 R1832-A 的 $\Xi$ 吸收、R1843-A 的 $(H_2)(G,g)\ge-t\Delta(G/g)$ 是同一机制；（iii）**$(D-E)$ 不是单调量**：$K_4$ 的 $(D-E)$ 系数为 $[0,-1,-1,16]$、$K_{3,3}$ 为 $[0,0,-3,-15,9,81]$，有负壳，故「$D\le E$ 时 $\Delta\ge0$ 自动」这条捷径不能按壳拼接（对本轮全部 $400$ 例，$-AD$ 的负壳总被其余五项联合压过）。
**门**：`r1860_m1_coeffwise.py`（系数级 $(M1)$ $0/400$ 违例、系数级 $\Delta\ge0$ $0/400$ 违例；含 $6$ 个「树 $+$ 一弦」的完整增量多项式，例如 $n=5$、树 $(0,3)(2,3)(1,3)(1,4)$、$g=(0,4)$、终端 $(4,1,0)$：$\Delta(T)=0$、$\Delta(T+g)=t+7t^2+19t^3+25t^4+16t^5+4t^6$）。

'''

b5 = r'''**R1858-R（对抗审查：新路线；顶刊审稿人视角，只写增量）**：**档次**。R1857-A 是一条**无条件定理**（非猜想），证明只用矩阵-森林定理 $+$ Schur 补的秩 2 结构，半页可复现，且附带一条与任何猜想无关的新不等式（$\sqrt{\ }$-三角不等式）。以「森林计数恒等式」的既有文献尺度，这是可发表的小定理；但**它不足以**升档到 P1a 的任何一步。**硬伤清单**：(1) 顶壳恒等式是**等式**，只处理 $N$ 的最高壳，对中低壳零信息；把它当作「$N\succeq0$ 的第一步」是错的（D-303 已证单项支配不可能）。(2) 行列式表述在一般秩失败（D-304(b)），所以「把 $N\succeq0$ 化成 PSD 不等式」这条路被**掐断**；任何声称「由 Schur 补即得」的写法都是硬伤。(3) R1857-B 显示三事件不等式 $\iff$ Kahn $k=2$ $+$ 松弛 $ZE^2/(D+E)$，且它在树上取等——**三事件路线严格强于目标**；若把它当主靶，等于自加难度，必须在 §10.5 里显式降级。(4) $(M1)\succeq$ 的增量公式（R1858-A）是混合符号的，不能由单调性自动得到——把它写成「显然」是硬伤。(5) R1857-A 的恒等延拓依赖 $\det L[R_0]\ne0$ 仅在开集上成立；正式写作必须显式给出多项式恒等延拓，否则审稿人会当作漏洞。**升档路径**：(1) **主靶改为 $(M1)\succeq$**（$+$ 树闭式），这是最短骨架，且已被本轮 $400/400$ 与 R1843-A $2000/2000$ 双重门支撑；(2) 对 $(M1)\succeq$ 攻其**最小情形**：$G$ 为树、$g$ 为一弦（单圈），此时增量 $=\Delta(T+g)\succeq0$ 且 R1845-A 给出 $\Delta(T+g)=t(H_2)(T,g)$，故该情形等价于 $(H_2)(T,g)\succeq0$——这是可攻的有限命题；(3) 若 $(M1)\succeq$ 的最小情形拿下，再用「$+$ 一弦」的归纳（每加一条边只加一个基本圈）推广；(4) 三事件路线降级为「结构说明」（$N=(D+E)\Delta-ZE^2$ 解释了两条不等式的强弱关系），不再作为主攻方向。

'''

s = s.replace(anchor, b1 + b2 + b3 + b4 + b5 + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1857.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1856$-$R1858 本轮差分**：$%d$ 行 / $%d$ B（相对 R1855 后基线 $3083$ 行 / $660\\,425$ B）；'
        '增量 $=$ §9.8 的 R1856-A（逐壳账本 $+$ 秩法则）、D-303、R1857-A（顶壳恒等式 `PROVED` $+$ $\\sqrt{\\ }$-三角不等式）、'
        'R1857-B（$N=(D+E)\\Delta-ZE^2$）、D-304、R1858-A（$(M1)\\succeq$ 的 $400/400$）、R1858-R（对抗审查）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1856-A)** $N$ 的秩法则 $\deg A=n-3,\deg B=\deg B'=\deg E=n-2,\deg D=n-1$；$K_4$ 逐壳账本全列出；顶壳 $t^{3n-5}$ 在 $94/94$ 图为零。"""
       r"""**(D-303)** 逐壳单分项支配否证（$P_1$ 单独覆盖 $-AD^2$ 仅 $20/120$）。"""
       r"""**(R1857-A)** 顶壳恒等式 `PROVED`：$[t^{3n-5}]N=0$ 等价于 $BB'+BE+B'E=A\tau$，经矩阵-森林定理 $+$ Schur 余 $Y$（$Y\mathbf1=0$、秩 $\le2$）$+$ $2\Sigma Y_{ii}Y_{jj}-\Sigma Y_{ii}^2=4\kappa$ 三步行；推论 $\sqrt{B+B'},\sqrt{B+E},\sqrt{B'+E}$ 满足三角不等式（面积平方 $A\tau/4$）。"""
       r"""**(R1857-B)** $N=(D+E)\Delta-ZE^2$ 与 $\Delta=(B+D)(B'+D)-Z(D-E)$（均 `PROVED`），故三事件 $\iff$ Kahn $k=2$ $+$ 松弛 $ZE^2/(D+E)$，树上取等（三事件严格更强）。"""
       r"""**(D-304)** $\Delta$ 只有 $D-E$ 型单减形式（$D-B'$/$D-B$ 伙伴 $0/40$）；行列式 $\det(tL+\mathrm{diag}(x_T))$ 只在极大秩复现五个量（一般秩 $0/40$），PSD 路线掐断。"""
       r"""**(R1858-A)** $(M1)$ 系数级 $400/400$ 零违例、$\Delta\succeq_{\rm coeff}0$ $400/400$；五个计数对加边系数级单调（一行证明）；$(M1)\succeq+$树闭式 $\Rightarrow$ $\Delta\succeq0$ 对一切图。""")
if 'R1857-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1856（逐壳账本）**：`r1856_shell_ledger.py`（$K_4,K_{3,3}$,Petersen,$K_{1,3}$ 逐壳 $+$ $120$ 随机；D-303）。"""
       r"""\n**R1857（顶壳恒等式）**：`r1857_top_shell.py`（$\deg N\le3n-6$，顶壳 $94/94$ 为零）、`r1858_schur_top.py`（Schur 证明 $8$ 项检查，$46/46$）。"""
       r"""\n**R1859（恒等式门）**：`r1859_identities.py`（$N=(D+E)\Delta-ZE^2$ $40/40$；F3/F4 $0/40$；行列式表述仅极大秩）。"""
       r"""\n**R1860（$(M1)$ 系数级）**：`r1860_m1_coeffwise.py`（$400/400$ 零违例）。""")
if 'R1860（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1856-A / D-303**：$N$ 的秩法则与 $K_4$ 逐壳账本；顶壳 $t^{3n-5}$ 在 $94/94$ 图为零；逐壳单分项支配否证（$20/120$）。\n'
        '- **R1857-A**：**顶壳恒等式 `PROVED`**：$[t^{3n-5}]N=0\\iff BB\'+BE+B\'E=A\\tau$，用矩阵-森林定理 $+$ Schur 余 $Y$（$Y1=0$、秩 $\\le2$）$+$ 秩 2 恒等式三步证；推论 $\\sqrt{B+B\'},\\sqrt{B+E},\\sqrt{B\'+E}$ 满足三角不等式（面积平方 $A\\tau/4$）。门 $46/46\\times8$ 项。\n'
        '- **R1857-B / D-304**：$N=(D+E)\\Delta-ZE^2$，$\\Delta=(B+D)(B\'+D)-Z(D-E)$；三事件 $\\iff$ Kahn $k=2$ $+$ 松弛 $ZE^2/(D+E)$，树上取等。行列式表述只在极大秩成立（PSD 路线掐断）；$D-B\'$/$D-B$ 型伙伴 $0/40$。\n'
        '- **R1858-A**：$(M1)$ 系数级 $400/400$ 零违例；$\\Delta\\succeq_{\\rm coeff}0$ $400/400$；五个计数对加边系数级单调（一行证明）；主靶定为 $(M1)\\succeq$ $+$ 树闭式。\n'
        '- **R1858-R**：对抗审查（顶壳等式零信息、行列式路线掐断、三事件严格更强、$(M1)$ 增量混合符号、恒等延拓需显式）。\n')
if 'R1858-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
