# -*- coding: utf-8 -*-
# r1617b_doc.py : document R1617 (independent-pair negative control).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1617_' + ts + '.md')

E1 = ('**R1617（独立对阴性对照：超额反相关是重叠局域的而非图全局；`COMPUTATIONALLY_VERIFIED`）** '
 '对**独立**随机 $k$-子集对（$A_1\\perp A_2$、无重叠约束）在同样的 circulant+swap 图族上测条件超额律：'
 '$P(\\mathrm{exc}_2\\mid\\mathrm{exc}_1{=}1)\\approx P(\\mathrm{exc}_2)$ **逐桶成立**（比值 $0.95$–$1.02$、'
 '均值平移 $-0.011\\to+0.003$，$n=12/15/18$ 各 $2.4\\times10^4$ 样本；$n{=}18$ 的 $\\mathrm{exc}{=}1$ 桶比值 '
 '$1.42$ 系稀桶噪声）。**对照结论**：无重叠时 $\\mathrm{rel}_{\\rm indep}(1)\\approx0.99$ vs 重叠对的 $\\mathrm{rel}(1)\\approx0.44$–$0.54$ '
 '——**整个 $\\rho<1$ 压制由重叠中介**，与图级涨落（度偏差、圈含量等）无关；机制与 R1604 的消元结论'
 '闭合（载体 = 共享 $R$-块的接线）。**(A4) 解析式的最简载体定型**：'
 '$\\mathrm{rel}(1)=1-\\Delta_R+O(\\text{噪声})$，$\\Delta_R$ = 共享 $R$-块在「$A_1$ 侧近无圈」条件下的'
 '超额增量——只须推导 $R$-块条件接线律（$\\Theta(r)$ 个 stub 对的条件配对），无需全图结构。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1617a_excprof.py`、logs/r1617a_excprof.log')

i = find1(lambda l: l.startswith('**R1616（锚定增强 $\\mathrm{rel}(1)$ 测量'), 'R1616 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1617 | 独立对阴性对照通过：无重叠时逐桶比值 $\\approx1$、平移 $\\approx0$ ⟹ 压制全部重叠中介；'
 '(A4) 解析式最简载体 = $R$-块条件接线律（$\\Theta(r)$ 规模） | $R$-块条件接线律的封闭式未导出；'
 '$n{=}18$ 稀桶噪声 |')
i2 = find1(lambda l: l.startswith('| R1616 | 锚定增强'), 'milestone R1616')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1616 | 见正文（锚定增强 + 三点闭合）'), 'A.4 R1616 row')
lines[i3+1:i3+1] = ['| R1617 | 见正文（独立对阴性对照） | `COMPUTATIONALLY_VERIFIED｜research/r1617a_excprof.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1617' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1617_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1616（锚定增强 rel(1) 三点闭合）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1617（独立对阴性对照）**：`r1617a_excprof.py`（独立 k-子集对：P(exc₂|exc₁=1)≈P(exc₂) 逐桶成立（比值 0.95–1.02、平移 ≈0）vs 重叠对 rel(1)≈0.5 ⟹ 压制全部重叠中介、与图级涨落无关；(A4) 解析载体定型 = R-块条件接线律（Θ(r) 规模））。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
