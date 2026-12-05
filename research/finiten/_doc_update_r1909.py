import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1909-A（顶点覆盖 $k$ 的转移矩阵结构引理；PROVED-初等）.**
设 $A$ 为 $H$ 的 $k$ 顶点覆盖、$B=V\setminus A$ 独立、每个 $b\in B$ 有邻域 $S_b\subseteq A$。以 $A$ 的划分（$\mathrm{Bell}(k)$ 个态）为状态，$b$ 的转移矩阵为
$$M_{S_b}=\sum_{T\subseteq S_b,\ T\ \text{在}\ \pi\ \text{中块内不重复}}t^{\vert T\vert}\,[\pi\mapsto\pi\vee T],$$
则 $M_{S_b}=(1+t\vert S_b\vert)I+N_{S_b}$，其中 $N_{S_b}$ 在划分格上严格上三角（只并块），故 $N_{S_b}^{\,k}=0$ 且不同 $M$ 两两交换；于是五型向量是 $\Lambda=\prod_b(1+t\vert S_b\vert)$ 乘一个至多 $k-1$ 阶的展开，$\Delta$ 与 $\Phi$ 对 $k$ 顶点覆盖图总有闭式。$k=3$（$\mathrm{Bell}(3)=5$、$N^3=0$）即 R1907-A/R1908-B 的引擎；$k=2$ 给 R1251 的 $K_{2,m}$ 类。
门：$k=3$ 的矩阵与子集枚举引擎 $12/12$ 剖面加 $122/122$ 闭式逐系数相等（R1907-A/R1908-B 已记）；$k=4$ 的 $15$ 态实现在 $50$ 个随机剖面（$16$ 类邻域计数 $0..2$、$9$ 种盖内边模式、$B$ 顶点数 $\le6$）上 $\Delta\succeq_{\rm coeff}0$ 零违例。脚本 `research/finiten/vc4_test.py`、`vc3_transfer.py`、`vc3_BL_general_sym.py`。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1908-B。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1909-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧给出“顶点覆盖 $k$ 转移矩阵结构引理”（$M_{S}=(1+t\vert S\vert)I+N_S$、$N_S^k=0$、两两交换），它是 R1907-A（$k=3$ 全族 $\Delta$ 闭式、$K_{3,n}$）与 R1908-A/B（$(BL)$ 侧闭式）的共同引擎，并把 $k=4$（$\mathrm{Bell}(4)=15$ 态）推到数值门 $50$ 例零违例。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：((L)) 行 / ((B)) B。''')
t = t[:i0] + new00 + t[i1:]

L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
t = t.replace('((L))', str(L1).zfill(6)).replace('((B))', str(B1).zfill(6))
L2 = t.count('\n'); B2 = len(t.encode('utf-8'))
t = t.replace(str(L1).zfill(6), str(L2)).replace(str(B1).zfill(6), str(B2))
L3 = t.count('\n'); B3 = len(t.encode('utf-8'))
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L3, 'delta', L3 - orig_lines)
print('bytes', orig_len, '->', B3, 'delta', B3 - orig_len)
print('pipes', t.count('|'))
