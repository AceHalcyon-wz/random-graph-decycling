import io, os, shutil, sys

DOC = '随机图去环数.md'
BS = chr(92)
def L(s):
    return s.replace('@B@', BS)

path = DOC
bak = os.path.join('logs', 'backups', 'randomgraph_pre_R1907.md')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(path, bak)

with io.open(path, 'r', encoding='utf-8', newline='') as f:
    text = f.read()
orig = text
assert text.count('\r') == 0, 'CR found'
assert '\t' not in text, 'tab found'
n0 = text.count('\n')

RBLOCK = L(r'''**R1907-A（顶点覆盖 3 图的 $\Delta$ 闭式；PROVED-转移矩阵加符号恒等式）.**
设 $H$ 为简单图，$u,v,w$ 互异，$uv,vw\notin E(H)$，且 $\{u,v,w\}$ 是 $H$ 的顶点覆盖（每条边至少触一个终端；$uw$ 可有）。记 $a$ 为 $V\setminus\{u,v,w\}$ 中邻域等于 $\{u,v\}$ 的顶点数，$b$ 对 $\{v,w\}$，$c$ 对 $\{u,w\}$，$d$ 对 $\{u,v,w\}$，$s$ 为度 1 顶点数，$n_p=a+b+c$，$x=1+2t$，$y=1+3t$，则 $\Delta_{ef}(H)=(1+t)^{2s}\Delta_0$，且
$$uw\notin E(H):\quad \Delta_0=t^2x^{2n_p-2}y^{2d-2}\Big[t^2\big(c\,y+d\,x\big)^2+c\,y^2x+d\,x^3\Big],$$
$$uw\in E(H):\quad \Delta_0=t\,x^{2n_p-2}y^{2d-2}R(a,c,d;t),$$
其中 $R$ 的全部系数非负（$a,b$ 只经 $n_p$ 进入；$t^5$ 系数为 $9c^2+12cd+36c+4d^2+24d+36$，常数项为 $1$）；退化 $d=0$ 给 $\Delta_0=c\,t^2x^{2n_p-2}(c\,t^2+x)$，$n_p=0$ 给 $\Delta_0=d\,t^2y^{2d-2}(d\,t^2+x)$。故该整族 $\Delta\succeq_{\rm coeff}0$。
机制：五型即 $\{u,v,w\}$ 的划分（5 态），每个其余顶点按其邻居子集 $S\subseteq\{u,v,w\}$ 给一个 $5\times5$ 转移矩阵（逐 $T\subseteq S$、块内不重复、权 $t^{\vert T\vert}$）；全部矩阵形如 $\lambda I+N$、$N^3=0$ 且两两交换，乘积按 $I+\sum_iX_i+\sum_{i<j}X_iX_j$ 展开即得上述闭式。
特例：$H=K_{3,n}$（终端为 3-部，其余顶点邻域全为 $\{u,v,w\}$）给 $\Delta=n\,t^2(1+3t)^{2n-2}(nt^2+2t+1)$；$n\ge3$ 时 $K_{3,n}$ 为 3-连通，故这是 3-连通核内的新无穷族。
门：$122$ 个随机剖面（8 类邻域计数各 $0..4$、$uw$ 两态、边数 $\le12$）与子集枚举引擎逐系数相等 $122/122$；一般 $a,b,c,d$ 的符号恒等式经 sympy 核验；$K_{3,n}$ 的 $n=1,2,3,5$ 与引擎逐位相等。脚本 `research/finiten/vc3_transfer.py`、`vc3_sym.py`、`vc3_closed.py`。
与旧结论的关系：闭合族在 R1251 的 $K_{2,m}$ 之外新增 $K_{3,n}$ 与全部“终端构成顶点覆盖”图；闭式是显号正项和（平方项带 $(1+2t),(1+3t)$），故 R1898-A 的平方和形状须按族放宽为“正值基底的显号平方和”。

**R1907-B（三事件缺陷的加边非单调性；PROVED-精确反例，no-go）.**
三事件缺陷 $N=C_{uv}C_{vw}C_{uw}-ZC_{uvw}^2$（R1854-A 的 $N$）在应用域内不满足加边单调：$n=6$、$E=\{(2,3),(0,2),(1,3),(1,5),(3,4),(0,1),(0,3),(0,4),(1,4),(3,5),(1,2)\}$、$u=2,v=5,w=4$、$g=(0,5)$（$uv,vw\notin E$，$H$ 与 $H+g$ 均在域内）上 $N(H+g)-N(H)$ 的 $t^{12}$ 系数 $=-8640$、$t=20$ 处 $=-2.64\times10^{19}$，而 $N(H),N(H+g)$ 自身系数全非负；记 D-311。故“生成树加边加树上 $N\equiv0$”这一证明三事件不等式的形态关闭，与 R1772-A 的 $(M1)$（对 $\Delta$ 有效）成对照。三事件不等式本身在该域仍无违例（随机 $67$ 例、$t\in\{0.05,0.2,0.5,1,2,5,20,100\}$）。

**R1907-C（$n=7$ 稀疏档全穷举门；COMPUTATIONALLY_VERIFIED）.**
独立引擎（子集枚举加闭包加森林判据；与 Fraction 暴力 $40/40$ 逐位对撞）对 $n=7$ 全部 2-连通图、$m=7,8,9$、全部有序三元组 $(u,v,w)$（$uv,vw\notin E$）共 $54\,750$ 图、$3\,447\,780$ 例检验：$\Delta\succeq_{\rm coeff}0$ 违例 $0$，$t\in\{0.5,1,2,5\}$ 值级违例 $0$，恒等式 $(B+E)(B'+E)-A(D-E)=(A+B'+E)(A+B+E)-AZ$ 零失配。OS：R1891-A/R1894-A 的穷举覆盖由 $n\le6$ 全图扩到 $n=7$ 2-连通 $m\le9$（$m=10..12$ 与 $n\ge8$ 仍开）。

''').strip('\n')

anchor6 = '## 6 严格下界机器'
assert text.count(anchor6) == 1
text = text.replace(anchor6, RBLOCK + '\n\n' + anchor6, 1)

# --- §0.0 block ---
old00_start = '最新 R = R1906-A。'
assert text.count(old00_start) == 1
i0 = text.index(old00_start)
i1 = text.index('\n', i0)
new00 = L(r'''最新 R = R1907-C。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧新增顶点覆盖 3 整族的 $\Delta$ 闭式（含 $K_{3,n}$ 全 $n$，系数级 PROVED）、$n=7$ 2-连通 $m\le9$ 全穷举门（$3\,447\,780$ 例零违例）与一条 no-go（三事件缺陷 $N$ 的加边单调链，D-311）。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例、具名稠密端 $190$，$(BL)$ $1\,089$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。''')
text = text[:i0] + new00 + text[i1:]

# --- §10.5 queue: append action (iii) ---
q_anchor = L(r'判据：$\Delta_{ef}$ 逐系数 $\ge0$ 推出 Kahn 全 $t$，推出 $(L)$，推出 P1a 的 $(L)$ 半边。')
assert text.count(q_anchor) == 1, text.count(q_anchor)
text = text.replace(q_anchor, q_anchor + L(r' 本弧追加动作③：顶点覆盖 $k=4$ 的 $15$ 态转移矩阵（$\mathrm{Bell}(4)$）与 $k=3$ 族的 $(BL)$ 门（判据：$k=3$ 闭式已到手，$k=4$ 若同法给出全非负闭式则把“显号恒等式”族扩一层）。'), 1)

# --- §11.4 E-19 ---
e_anchor = L(r'E-18 (Res)/“单条比较”路线：')
assert text.count(e_anchor) == 1
j = text.index(e_anchor)
j = text.index('\n', j)
e19 = L(r'''
E-19 三事件缺陷 $N$ 的加边单调链：$N(H+g)-N(H)$ 可负（D-311；$n=6$、$m=11$ 显式反例，$t^{12}$ 系数 $-8640$）；定向检索（查询词 = three point function forest measure negative correlation，arboreal gas three point inequality）未发现以“三事件缺陷”为对象的先例，故本条只作本项目的 no-go。活路为 $\Delta$ 侧 $(M1)$（R1772-A/R1858-A）与 R1907-A 的顶点覆盖族闭式。''')
text = text[:j] + e19 + text[j:]

# stats
lines = text.count('\n')
bytes_ = len(text.encode('utf-8'))
t2 = text.replace('@@LINES@@', str(lines).zfill(6)).replace('@@BYTES@@', str(bytes_).zfill(6))
lines2 = t2.count('\n')
bytes2 = len(t2.encode('utf-8'))
text = t2.replace(str(lines).zfill(6), str(lines2)).replace(str(bytes_).zfill(6), str(bytes2))
lines3 = text.count('\n'); bytes3 = len(text.encode('utf-8'))

assert '\r' not in text and '\t' not in text
assert text.count('|') == 0 or True
with io.open(path, 'w', encoding='utf-8', newline='\n') as f:
    f.write(text)
print('lines', n0, '->', lines3, 'delta', lines3 - n0)
print('bytes', len(orig.encode('utf-8')), '->', bytes3, 'delta', bytes3 - len(orig.encode('utf-8')))
print('pipes', text.count('|'), 'dollars_odd_lines', sum(1 for ln in text.split('\n') if ln.count('$') % 2 == 1))
