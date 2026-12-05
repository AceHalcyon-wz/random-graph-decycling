import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1912-A（$\Delta$ 在 $K_{6,n}$ 全族；PROVED；阶梯 $m=3,4,5,6$ 的指数律）.**
设 $H=K_{6,n}$，终端为六部中三点 $u,v,w$。则对 $n\ge4$
$$\Delta_{ef}=n\,t^2(1+6t)^{2n-8}\cdot B_6(n,t),$$
$B_6$ 为 $34$ 项整系数多项式（首项 $46656n^7t^{14}$、常数项 $1$，全部系数为正；完整式由 `research/finiten/Kmn_delta.py 6` 复跑输出），故 $\Delta\succeq_{\rm coeff}0$；$n\ge6$ 时 $K_{6,n}$ 为 $6$-连通。
机制：$\mathrm{Bell}(6)=203$ 态转移、$N^6=0$；只需 $v_j=e_A N^j$（$j\le5$）的向量乘矩阵，$c=\lambda^n\sum_{j\le5}\binom{n}{j}v_j/\lambda^j$（$\lambda=1+6t$），再限制到 $\{u,v,w\}$ 的划分读五型。门：$n=3$ 处符号式与子集枚举引擎逐系数相等（$\Delta$ 的 $t^2..t^{14}$ 系数为 $3,96,1476,14400,99162,507384,1979316,5944752,13684059,23602104,28973376,22674816,8503056$）；$N^6=0$ 符号核验；$n=3$ 处 $(1+6t)^{-2}$ 精确相消（多项式除尽、余式 $0$）。脚本 `research/finiten/Kmn_delta.py`、`K6n_verify.py`。
与旧结论的关系：R1907-A（$m=3$）、R1910-A（$m=4$）、R1911-A（$m=5$）与本条（$m=6$）四族共同确认指数律 $\Delta=n\,t^2(1+mt)^{2(n-m+2)}\cdot B_m(n,t)$（$B_m$ 系数全正），且四条均为 $m$-连通核内的无穷族；主靶不变。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1911-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1912-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧把转移引理推到 $k=6$（$203$ 态、$N^6=0$），得 $K_{6,n}$ 全族 $\Delta$ 闭式（系数全正，PROVED；$n\ge6$ 为 $6$-连通）；$m=3,4,5,6$ 四族确认指数律 $\Delta=n\,t^2(1+mt)^{2(n-m+2)}B_m$。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
t = t[:i0] + new00 + t[i1:]

L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
Ln = len(str(L1)); Bn = len(str(B1))
for _ in range(3):
    Bfin = B1 - 7 - 7 + Ln + len(str(Bn))
    if len(str(Bfin)) == len(str(Bn)):
        Bn = Bfin; break
    Bn = Bfin
t = t.replace('{{LNN}}', str(L1)).replace('{{BNN}}', str(Bn))
B2 = len(t.encode('utf-8')); L2 = t.count('\n')
assert B2 == Bn, (B2, Bn)
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L2, 'delta', L2 - orig_lines)
print('bytes', orig_len, '->', B2, 'delta', B2 - orig_len)
print('pipes', t.count('|'))
