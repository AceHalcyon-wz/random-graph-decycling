import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1911-A（$\Delta$ 在 $K_{5,n}$ 全族；PROVED）.** 设 $H=K_{5,n}$（五部 $u,v,w,z_1,z_2$ 与另一侧 $n$ 个顶点），终端取 $u,v,w$。则对 $n\ge3$
$$\Delta_{ef}=n\,t^2(1+5t)^{2n-6}\cdot B_5(n,t),$$
$$B_5=625n^5t^{10}+4250n^4t^9+775n^4t^8+11750n^3t^8+4440n^3t^7+419n^3t^6+16480n^2t^7+9634n^2t^6+1862n^2t^5+119n^2t^4+11693nt^6+9344nt^5+2756nt^4+356nt^3+17nt^2+3350t^5+3415t^4+1364t^3+268t^2+26t+1,$$
其系数全非负，故 $\Delta\succeq_{\rm coeff}0$；$n\ge5$ 时 $K_{5,n}$ 为 $5$-连通。与 R1907-A（$m=3$，因子 $(1+3t)^{2n-2}$）及 R1910-A（$m=4$，$(1+4t)^{2n-4}$）合并得指数律 $(1+mt)^{2(n-m+2)}$（$m=3,4,5$ 逐字成立）。
机制：$\mathrm{Bell}(5)=52$ 态转移、$N^5=0$，只需 $v_j=e_A N^j$（$j\le4$）的向量乘矩阵，$c=\lambda^n\sum_{j\le4}\binom{n}{j}v_j/\lambda^j$，再限制到 $\{u,v,w\}$ 的划分读五型。门：$n=3$ 与子集枚举引擎逐系数相等（$\Delta$ 的 $t^k$ 系数 $k=2..12$ 为 $3,78,957,7296,38262,144420,399294,804600,1140075,1032750,455625$）；$N^5=0$ 符号核验。脚本 `research/finiten/K5n_delta.py`。
与旧结论的关系：把 R1909-A 的结构引理推到 $k=5$（$52$ 态），并在 $m=3,4,5$ 三个族上确认同一指数律；主靶不变。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1910-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1911-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧把 R1909-A 的转移引理推到 $k=5$（$52$ 态、$N^5=0$），得 $K_{5,n}$ 全族 $\Delta$ 闭式（系数全非负，PROVED；$n\ge5$ 为 $5$-连通），与 $K_{3,n}$（R1907-A）、$K_{4,n}$（R1910-A）合并确认指数律 $(1+mt)^{2(n-m+2)}$。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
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
