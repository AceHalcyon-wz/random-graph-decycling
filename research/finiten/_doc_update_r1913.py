import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1913-A（$(BL)$ 在 $K_{4,n}$ 全族；PROVED）.** 设 $H=K_{4,n}$，终端为四部中的三点 $u,v,w$（第四点记 $z$），$g=(x,b)$ 为与盖点 $x\in\{u,v,w,z\}$ 相连的边，$\lambda=1+4t$。四种 $x$ 的 $\Phi$ 闭式：
$$x\in\{u,w\}:\ \Phi=t\lambda^{2n-5}P_0,\qquad P_0=32n^4t^7+96n^3t^7+184n^3t^6+38n^3t^5+360n^2t^6+450n^2t^5+156n^2t^4+16n^2t^3+448nt^5+498nt^4+205nt^3+35nt^2+2nt+184t^4+198t^3+82t^2+15t+1;$$
$$x=v:\ \Phi=2t^2(n-1)\lambda^{2n-5}\big(16n^3t^6+76n^2t^5+19n^2t^4+124nt^4+64nt^3+8nt^2+68t^3+53t^2+13t+1\big);$$
$$x=z:\ \Phi=2t^2\lambda^{2n-5}\big(16n^4t^6+48n^3t^6+92n^3t^5+19n^3t^4+148n^2t^5+213n^2t^4+77n^2t^3+8n^2t^2+116nt^4+172nt^3+84nt^2+16nt+n-4t^3-5t^2-t\big),$$
第三式按 $t$ 幂合并后系数为 $16n^4+48n^3$、$92n^3+148n^2$、$19n^3+213n^2+116n$、$77n^2+172n-4$、$8n^2+84n-5$、$16n-1$、$n$，对 $n\ge1$ 全非负。故 $(BL)$ 在全 $K_{4,n}$ 上系数级成立（$x=v$ 型 $n=1$ 时 $\Phi=0$）。
门：$n=1,2,3$ 乘四种 $x$ 共 $12$ 组与子集枚举引擎逐系数相等（$12/12$；例 $n=2$、$x=u$：$\Phi=t+15t^2+92t^3+304t^4+588t^5+648t^6+320t^7$）。脚本 `research/finiten/Kmn_BL.py`、`K4n_BL_verify.py`、`K4n_BL_check.py`。
与旧结论的关系：R1908-A 给 $K_{3,n}$ 的 $(BL)$，本条给 $K_{4,n}$（$n\ge4$ 为 $4$-连通）；与 R1907-A/R1910-A 的 $\Delta$ 合起来，$K_{3,n}$ 与 $K_{4,n}$ 上「$\Delta\succeq0$」与「$(BL)$」两通道同时齐备。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1912-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1913-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧补齐 $(BL)$ 侧：$K_{3,n}$（R1908-A）与 $K_{4,n}$（本条，四种 $g$ 型闭式、系数级非负，$n\ge4$ 为 $4$-连通）两族双通道齐备；$\Delta$ 侧有 $K_{m,n}$（$m=3,4,5,6$）指数律 $\Delta=n\,t^2(1+mt)^{2(n-m+2)}B_m$。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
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
