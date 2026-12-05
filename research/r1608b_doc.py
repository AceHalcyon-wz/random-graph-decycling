# -*- coding: utf-8 -*-
# r1608b_doc.py : document R1608 (O(1) saddle bookkeeping, Delta>0 growing).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1608_' + ts + '.md')

E1 = ('**R1608（鞍点 $O(1)$ 记账：$\\Delta(n)$ 的数值变分评估；`COMPUTATIONALLY_VERIFIED`）** '
 '在均场核模型（$F=k\\psi(\\mu_0+2x/k)$、三项分裂熵、$d{=}4$、$k=2n/3$）上数值求 $\\inf_{(n_S,n_T)}$。'
 '读数：鞍点确在平衡分裂附近（$(8,8),(13,13),(17,18),(33,33),(68,68)$ @ $n=12..96$——R1606 引理的'
 '数值确认）；$\\Delta=\\big[\\mathrm{Ent}+F_1+F_2\\big]_{\\rm saddle}-\\big[\\mathrm{Ent}_{\\rm typ}+2\\Phi_1\\big]'
 '=\\ -0.38,\\ +3.81,\\ +8.64,\\ +15.23,\\ +41.81$（$n=12..96$）——**$\\Delta>0$ 且随 $n$ 增长**'
 '（$n{=}12$ 的微负系小 $n$ 有限熵修正；趋势与 R1596 实测 $\\rho_{\\rm center}$ 随 $n$ 单调降一致）。'
 '**含义**：中间重叠区联合率 $>$ 两倍单副本率 + 典型熵 ⟹ 该区对 $E[X^2]$ 的贡献相对 $E[X]^2$ '
 '被压制（$\\rho<1$ 的率级来源）；结合翼区率占优（R1596/1597 权重压制）与 R1599 率重合推论——'
 '**(A4) 二阶矩不等式的全部率级组件已就位**。**剩余（诚实）**：(i) 均场核模型的 $S$–$S$/$T$–$T$ 边'
 '一阶修正（$x$-仿射 $\\mu$ 的二阶项）；(ii) $\\Delta(n)$ 的增长阶标定（数值呈 $\\sim c\\sqrt n$ 或 $c\\log n$？'
 '——须大 $n$ 外推）；(iii) 从率级不等式到 $E[X^2]\\le(1{+}o(1))E[X]^2$ 的 Laplace 换元（含 Stirling 前因子）。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1608a_o1.py`')

i = find1(lambda l: l.startswith('**R1607（$F$ 的显式式 + 强化凸性'), 'R1607 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1608 | 鞍点数值变分：平衡分裂确认（$n{=}12..96$）；$\\Delta=-0.38\\to+41.8$ 随 $n$ 增长 ⟹ '
 '中区率级压制（$\\rho<1$ 来源）——(A4) 率级组件全就位 | $S$–$S$ 边一阶修正；$\\Delta$ 增长阶；'
 'Laplace 前因子换元 |')
i2 = find1(lambda l: l.startswith('| R1607 | $F(x)=k\\psi(\\mu_0+2x/k)$ 显式'), 'milestone R1607')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1607 | 见正文（F 显式 + 强化凸性）'), 'A.4 R1607 row')
lines[i3+1:i3+1] = ['| R1608 | 见正文（O(1) 记账） | `COMPUTATIONALLY_VERIFIED｜research/r1608a_o1.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1608' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1608_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1607（F 显式 + 强化凸性）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1608（鞍点 O(1) 记账）**：`r1608a_o1.py`（均场核变分：鞍点在平衡分裂（n=12..96）；Δ=−0.38→+41.8 随 n 增长 ⟹ 中区率级压制 ρ<1；(A4) 率级组件全就位，剩 S–S 边一阶修正 + Δ 增长阶 + Laplace 前因子换元）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
