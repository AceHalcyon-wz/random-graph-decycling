import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1910-A（$\Delta$ 在 $K_{4,n}$ 全族：闭式；PROVED）.** 设 $H=K_{4,n}$（四部 $u,v,w,z$ 与另一侧 $n$ 个顶点），终端取 $u,v,w$（$uv,vw\notin E$）。则对 $n\ge2$
$$\Delta_{ef}=n\,t^2(1+4t)^{2n-4}\Big(16n^3t^6+72n^2t^5+(19n^2+110n)t^4+(60n+56)t^3+(8n+46)t^2+12t+1\Big),$$
系数全非负，故 $\Delta\succeq_{\rm coeff}0$；$n\ge4$ 时 $K_{4,n}$ 为 $4$-连通，故这是 $4$-连通核内的第二个无穷族（第一个是 R1907-A 的 $K_{3,n}$）。
机制：顶点覆盖 $4$（终端三点加第四点 $z$）给 $\mathrm{Bell}(4)=15$ 态转移 $M=(1+4t)I+N$、$N^4=0$，故 $M^n=\sum_{j\le3}\binom{n}{j}(1+4t)^{n-j}N^j$；五型由限制到 $\{u,v,w\}$ 的划分读出。门：$n=2,3$ 与子集枚举引擎逐系数相等；$N^4=0$ 符号核验。脚本 `research/finiten/K4n_delta.py`、`K4n_verify.py`。
与旧结论的关系：把 R1907-A 的 $k=3$ 族扩到 $k=4$ 的一个无穷子族（$4$-连通），同时验证 R1909-A 的结构引理在 $k=4$ 可用；主靶不变。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1909-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1910-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧用 R1909-A 的 $k=4$ 转移（$15$ 态、$N^4=0$）给出 $K_{4,n}$ 全族的 $\Delta$ 闭式，系数全非负（PROVED；$n\ge4$ 为 $4$-连通无穷族）。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
t = t[:i0] + new00 + t[i1:]

L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
# placeholders '{{LNN}}' and '{{BNN}}' are 7 chars each; final length:
Ln = len(str(L1))
Bn = len(str(B1))
for _ in range(3):
    Bfin = B1 - 7 - 7 + Ln + len(str(Bn))
    if len(str(Bfin)) == len(str(Bn)):
        Bn = Bfin
        break
    Bn = Bfin
t = t.replace('{{LNN}}', str(L1)).replace('{{BNN}}', str(Bn))
B2 = len(t.encode('utf-8')); L2 = t.count('\n')
assert B2 == Bn, (B2, Bn)
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L2, 'delta', L2 - orig_lines)
print('bytes', orig_len, '->', B2, 'delta', B2 - orig_len)
print('pipes', t.count('|'))
