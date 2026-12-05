# -*- coding: utf-8 -*-
"""Append R1861-A, R1862-A (+compact review), update queue head marker."""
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

b1 = r'''**R1861-A（收缩递推与双线性归约：$(M1)$ 的精确瓶颈；`PROVED`-递推 $+$ 门）**：设边 $g$ 的端点中**至多一个**是终端。则 $G+g$ 的森林分成两类：不含 $g$ 的（$=$ $G$ 的森林）与含 $g$ 的（$=$ $G/g$ 的森林经收缩，权 $\times t$，且 $\{u,v,w\}$ 上的分割**不变**）。故
$$n_\tau(G+g)=n_\tau(G)+t\,n_\tau(G/g)\qquad(\tau=A,B,B',E,D),$$
门 $229/229$。记 $Q$ 为计数向量 $c=(A,B,B',E,D)$ 上的二次型 $Q(c)=BB'+BE+B'E+E^2+AE-AD$（即 $\Delta$），则有**精确分解**
$$\Delta(G+g)-\Delta(G)=2t\,\mathrm{polar}_Q\!\big(c(G),c(G/g)\big)+t^2\Delta(G/g).$$
**归约**：令 $(BL)$ 表示 $\mathrm{polar}_Q(c(G),c(G/g))\succeq_{\rm coeff}0$。则由 $n-1$ 点图的归纳假设 $\Delta(G/g)\succeq0$（R1846-A 的树闭式给了归纳起点 $T$）得
$$(BL)\ \Longrightarrow\ \Delta(G)\succeq\Delta(T)\succeq0\quad\text{对一切 }G,$$
**终端对边另由 R1862-A 处理**（不增）。即：**Kahn $k=2$ 的系数级版本只需 $(BL)$**。
**显式形式**：记 $c(G)=(A,B,B',E,D)$、$c(G/g)=(a,b,b',e,d)$，则
$$\mathrm{polar}_Q=Bb'+bB'+Be+bE+B'e+b'E+2Ee+Ae+aE-Ad-aD,$$
且 $0\preceq c(G/g)\preceq c(G)$——收缩计数恰是「$g$ 两端在 $F$ 中不连通」这一**子族**的计数，故逐型被支配。
**读法**：（i）$(BL)$ 是**双线性**的（比 $\Delta$ 低一阶），且只涉及两张图 $(G,G/g)$，是 $(H_2)$ 与 Lemma C 之外的**第三条**等价瓶颈，比二者都弱；（ii）$(BL)$ 的唯一负项仍是 $A$–$D$ 交叉（$-Ad-aD$），与 $\Delta$ 的 $-AD$、$N$ 的 $-AD^2$ 同源——三条路线的困难是同一个；（iii）$(BL)$ 的验证面比 $(M1)$ 更宽：它不需要 $\Delta(G)\succeq0$ 为前提，故可在 $n\le8$ 的稠密图上独立设门。
**门**：`r1861_bilinear_reduction.py`（递推 $229/229$；$(BL)$ $0/229$ 违例）、`r1862_invariance_bl.py`（$(BL)$ $0/310$ 违例，含 $K_5,K_6,K_{3,3}$、正八面体与随机 $n\le8$；$\Delta(G)\succeq\Delta(T)$ $0/22$ 违例）。JSON：`r1861_bilinear_reduction` 无独立 JSON（终端输出即记录），`r1862_invariance_bl` 同。

'''

b2 = r'''**R1862-A（终端对边的跳变引理：两对精确不变、第三对显式增量；`PROVED`）**：设 $g$ 的两端都是终端。新森林只有 $F+g$，其中 $F$ 使 $g$ 的两端不连通；**型跳变是确定的**（因为 $F+g$ 的类型只由「$F$ 的型 $+$ 新连上的一对终端」决定）。三种情形：
$$g=(u,v):\ c(G+g)=c(G)+t\,(0,\,A,\,0,\,0,\,B'+E)\ \Longrightarrow\ \Delta(G+g)=\Delta(G)\ \text{（精确不变）};$$
$$g=(v,w):\ c(G+g)=c(G)+t\,(0,\,0,\,A,\,0,\,B+E)\ \Longrightarrow\ \Delta(G+g)=\Delta(G)\ \text{（精确不变）};$$
$$g=(u,w):\ c(G+g)=c(G)+t\,(0,\,0,\,0,\,A,\,B+B')\ \Longrightarrow\ \Delta(G+g)-\Delta(G)=tA\big(2E+(1+t)A\big)\ \succeq_{\rm coeff}0 .$$
**证明**：以 $g=(u,v)$ 为例——$A$ 型森林里 $u,v$ 必不连通，$F+g$ 连通 $u,v$ 而 $w$ 仍独立，故型为 $B$；$B'$ 型（$v\sim w$，$u$ 独立）与 $E$ 型（$u\sim w$，$v$ 独立）里 $u,v$ 亦不连通，$F+g$ 三终端全连通，故型为 $D$；$B$ 型与 $D$ 型里 $u,v$ 已连通，$F+g$ 含圈，不是森林。于是 $c\mapsto c+t(0,A,0,0,B'+E)$，代入 $\Delta=BB'+BE+B'E+E^2+AE-AD$ 得 $tAB'+tAE-tA(B'+E)=0$。另两情形同法（$(u,w)$ 的增量含 $E^2\to(E+tA)^2$ 与 $AE\to A(E+tA)$ 两个二次项，故为 $2tAE+t^2A^2+tA^2$）。$\square$
**推论**：（i）加终端对边**永不降低** $\Delta$；（ii）三对中有两对使 $\Delta$ **精确不变**，故「生成树 $+$ 逐边增边」的策略里只有**非终端对边**需要 $(BL)$；（iii）$\Delta$ 只有 $u\leftrightarrow w$ 对称、不是三终端全对称（$C_{uv}C_{vw}$ 破了 $u\leftrightarrow v$），这正是 $(u,w)$ 为**例外对**的原因；（iv）数值核对：$4$ 点图边集 $(2,3),(0,1),(1,2)$、终端 $(u,v,w)=(1,0,3)$、$g=(1,3)=(u,w)$，$A=1+2t$、$E=t^2$，实测增量 $t+5t^2+10t^3+8t^4$ 与 $tA(2E+(1+t)A)$ 精确相符。
**本轮自查（勘误记录）**：初稿曾把三对都写成「精确不变」，$90$ 个随机终端对边例中 $27$ 个给出非零增量（抽查全为 $(u,w)$ 对），据此改为上式；这是一次**先猜后证**的修正，公式已按上文给出证明。
**R1862-R（审查，三行）**：档次 $=$ 一条两行可复现的无条件引理 $+$ 一条精确不变性（后者在文献里应属已知的「$t$-加权型计数」恒等式，需检索核对后才能在论文中当作新结果）；硬伤 $=$ $(BL)$ 仍未证，且 $0\preceq c(G/g)\preceq c(G)$ 只是必要条件、不足以推出 $(BL)$（$Q$ 的矩阵不是 PSD：$c=(1,0,0,0,1)$ 给出 $Q=-1$）；升档路径 $=$ 用「$g$-分裂二分」把 $(BL)$ 的 $A$–$D$ 负项与 $B,B',E$ 正项逐壳配对，先攻「$G$ 为树、$g$ 为弦」的最小情形。

'''

s = s.replace(anchor, b1 + b2 + anchor, 1)

# queue head marker
q_old = '0☆. **系数级 Kahn（R1748-A，2026-10-28，当前最优先）**：'
q_new = (q_old +
         r'''**(R1862 后，最新队首改写)**：主靶改为 $(BL)$：$\mathrm{polar}_Q(c(G),c(G/g))\succeq_{\rm coeff}0$（等价于 $\Delta(G+g)-\Delta(G)-t^2\Delta(G/g)\succeq0$，门 $310/310$；R1861-A）。终端对边已由 R1862-A 关闭（两对精确不变、第三对增量 $tA(2E+(1+t)A)$）。$(BL)\ +$ 树闭式 $\Longrightarrow$ $\Delta(G)\succeq0$（一切图）$\Longrightarrow$ Kahn $k=2$。首动作 $=$ 在「$G$ 为树、$g$ 为弦」上把 $(BL)$ 的 $-Ad-aD$ 与 $B,B',E$ 正项逐壳配对。''')
assert s.count(q_old) == 1
s = s.replace(q_old, q_new, 1)

stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1862.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1861$-$R1862 本轮差分**：$%d$ 行 / $%d$ B（相对 R1858 后基线 $3126$ 行 / $672\\,718$ B）；'
        '增量 $=$ §9.8 的 R1861-A（收缩递推 $+$ 双线性归约 $(BL)$）、R1862-A（终端对边跳变引理 $+$ 勘误 $+$ 三行审查）$+$ §10.5 队首改写；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1861-A)** 收缩递推 $n_\tau(G+g)=n_\tau(G)+t n_\tau(G/g)$（门 $229/229$）给出精确分解 $\Delta(G+g)-\Delta(G)=2t\,\mathrm{polar}_Q+t^2\Delta(G/g)$；故 $(M1)\succeq$ 归约到 $(BL)$：$\mathrm{polar}_Q(c(G),c(G/g))\succeq0$（门 $310/310$），配树闭式即得 $\Delta\succeq0$ 对一切图。"""
       r"""**(R1862-A)** 终端对边跳变引理 `PROVED`：$g=(u,v)$ 与 $g=(v,w)$ 使 $\Delta$ **精确不变**，$g=(u,w)$ 使 $\Delta$ 增 $tA(2E+(1+t)A)\succeq0$；$\Delta$ 只有 $u\leftrightarrow w$ 对称。初稿「三对皆不变」已按 $27/90$ 反例改正。""")
if 'R1862-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n**R1861（收缩递推与 $(BL)$）**：`r1861_bilinear_reduction.py`（递推 $229/229$、$(BL)$ $0/229$）。"""
       r"""\n**R1862（终端对边跳变）**：`r1862_invariance_bl.py`（$(BL)$ $0/310$；$\Delta(G)\succeq\Delta(T)$ $0/22$；终端对边 $27/90$ 非零，全为 $(u,w)$）。""")
if 'R1862（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1861-A**：收缩递推 $n_\\tau(G+g)=n_\\tau(G)+t n_\\tau(G/g)$（$229/229$）$\\Rightarrow$ $\\Delta(G+g)-\\Delta(G)=2t\\,\\mathrm{polar}_Q+t^2\\Delta(G/g)$；$(M1)\\succeq$ 归约到 $(BL)$：$\\mathrm{polar}_Q(c(G),c(G/g))\\succeq0$（$310/310$）。\n'
        '- **R1862-A**：终端对边跳变引理（`PROVED`）：$(u,v)$、$(v,w)$ 使 $\\Delta$ 精确不变；$(u,w)$ 增 $tA(2E+(1+t)A)$。初稿「三对皆不变」被 $27/90$ 反例推翻并改正（全为 $(u,w)$）。队首改为 $(BL)$。\n')
if 'R1862-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
