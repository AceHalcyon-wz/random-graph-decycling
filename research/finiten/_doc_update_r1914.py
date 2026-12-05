import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1914-A（孪生加点的单调律与其边界；PROVED-两行加门）.**
设 $c$ 为顶点覆盖 3 的 $5$ 态计数向量、$M_S$ 为邻域 $S\subseteq\{u,v,w\}$ 的转移矩阵。对一切**可达** $c$（某个 VC-3 图的计数向量）与一切 $S$：$\Delta(cM_S)\succeq_{\rm coeff}\Delta(c)$。证明：R1907-A 的闭式给 $\Delta=t^2x^{2n_p-2}y^{2d-2}P(c,d)$（$x=1+2t$、$y=1+3t$）；加对型顶点乘 $x^2$、加三重顶点乘 $y^2$、加单点乘 $(1+t)^2$，三者均 $\succeq1$，且 $P$ 对 $(c,d)$ 逐项单调不减（系数全非负），故 $\Delta$ 不减。
边界（两条）：① 对任意 $c\succeq0$ 该律为假——$400$ 个随机 $c$ 中 $77$ 个违例（例 $c=(2+t+2t^2,\ 2+2t+2t^2,\ t,\ 2,\ t+t^2)$、$S=\{v,w\}$ 给 $\Delta(c)=[12,8,7,-1,-2]$，$\Delta(cM_S)-\Delta(c)$ 的 $t^5,t^6$ 系数 $-12,-8$）；② $\Delta(cM_S)-\Delta(c)$ 不能写成「非负系数多项式加 $\lambda(t)\Delta(c)$，$\lambda\succeq0$」，LP（$\deg\lambda\le6$）四型全不可行，故该律只能借闭式在可达锥上证明，不能当纯代数量词使用。附带读数：条件版（$c\succeq0$ 且 $\Delta(c)\succeq0$）的 $400$ 个随机点零违例。
门：可达 $1200/1200$、随机 $c$ 违例 $77/400$、条件版 $400/400$、LP 四型不可行。脚本 `research/finiten/twin_mono_vc3.py`、`twin_lemma_lp.py`。
与旧结论的关系：给出 R1907-A 的“孪生加点归纳”读法（终端基例加逐点加点），并否定其作为一般代数引理的推广；对 VC-4 的一般族，该读法要求直接证孪生步（未达）。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1913-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1914-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧给出孪生加点单调律（可达锥上 PROVED，借 R1907-A 闭式）及其两条边界（任意 $c\succeq0$ 为假 $77/400$；LP 证书四型不可行），故“加点归纳”只能在可达锥上用闭式实现。此前：$(BL)$ 在 $K_{3,n}$ 与 $K_{4,n}$ 闭式齐备，$\Delta$ 侧 $K_{m,n}$（$m=3,4,5,6$）指数律成立。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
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
