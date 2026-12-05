# -*- coding: utf-8 -*-
# r1600b_doc.py : document R1600 (mixture-ansatz no-go) into main doc + README.
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1600_' + ts + '.md')

E1 = ('**R1600（(A4) 共享密度混合 ansatz 否证；no-go + 机制锐化）** 构造 $N_{RR}$-混合模型：'
 '$p(r)=\\mathbb E_{N_{RR}}\\big[P_{\\rm pf}(k,\\mu_1(N))\\,P_{\\rm pf}(k,\\mu_2(N))\\big]$'
 '（$\\mu_i$ = 预算算术下的诱导平均度、$P_{\\rm pf}\\sim e^{-k\\psi(\\mu)}$、R1070 $\\psi$-率；$N_{RR}$ 取 CM 分布）。'
 '**判决**：模型给 $\\rho_{\\rm center}=0.998/1.032/1.041/1.050$（$n=12/15/18/21$，$d4$、$k=2n/3$）vs 实测 $0.535/0.549/0.568/0.618$——'
 '**方向相反、族被否证**。一般性原因（Jensen）：$P_{\\rm pf}$ 对数凸递减 ⟹ 密度混合恒给 $\\rho\\ge1$（共享密度涨落只会产生**正**相关）'
 '⟹ R1598 的中部抑制（边数协方差 $\\approx0$ 时仍有 $\\rho\\approx0.6$）**必须来自给定全部密度统计后仍为负的条件依赖**——'
 '即分量拓扑级机制（候选：两个巨分量需共用 $R$-顶点的连通槽位、$R$-部生成森林结构的竞争）。'
 '**下一诊断**：在精确引擎数据上条件化 $R$-块的生成森林结构，测 $P[A_2\\,{\\rm pf}\\mid A_1\\,{\\rm pf},\\,R\\text{-结构}]$。'
 '｜`no-go｜research/r1600a_mixture.py`、logs/r1600a_mixture.log')

i = find1(lambda l: l.startswith('**R1599（(A4) 中部抑制的率重合推论'), 'R1599 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1600 | 共享密度混合 ansatz 否证（预测 $\\rho\\ge1$ vs 实测 $0.6$；Jensen 一般性 ⟹ 密度涨落只能正相关）'
 '⟹ 中部抑制 = 给定密度统计后的分量拓扑级条件负依赖 | 负依赖的精确载体未识别（$R$-部森林结构竞争为候选）；'
 '$P[A_2\\mid A_1,R\\text{-结构}]$ 诊断未做 |')
i2 = find1(lambda l: l.startswith('| R1599 | 率重合推论'), 'milestone R1599')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1599 | 见正文（率重合推论 + 标度表）'), 'A.4 R1599 row')
lines[i3+1:i3+1] = ['| R1600 | 见正文（混合 ansatz 否证） | `no-go｜research/r1600a_mixture.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1600' in l and l.count('$') % 2]
print('parity bad:', len(bad))

# README
P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1600_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1599（(A4) 率重合推论）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1600（(A4) 混合 ansatz 否证）**：`r1600a_mixture.py`（N_RR-混合模型预测 ρ_center≈1.0–1.05 vs 实测 0.54–0.62；Jensen 一般性 ⟹ 密度混合只能正相关 ⟹ 中部抑制 = 分量拓扑级条件负依赖；下一诊断 = R-块森林结构条件化）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
