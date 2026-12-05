# -*- coding: utf-8 -*-
# r1614b_doc.py : document R1614 (random-pair exc law: conditional P2 mass
# concentrates at exc1 ~ k/2; sparse tails suppressed -> sign inversion vs
# fixed-pair).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1614_' + ts + '.md')

E1 = ('**R1614（随机对 $(\\mathrm{exc}_1,\\mathrm{exc}_2)$ 律的 $n$-标度：质量集中带与符号反转；`COMPUTATIONALLY_VERIFIED`）** '
 '随机 $k$-子集对（重叠 $r^\\ast$，引擎图 circulant+swap，$n=12/15/18/21$，$3600$–$2400$ 对/点）'
 '按 $\\mathrm{exc}_1$ 分桶测 $P[\\mathrm{pf}_2\\mid\\mathrm{exc}_1]$。**读数**：(i) $P_2$ 随 $n$ 陡降'
 '（$0.0211\\to0.00083$——随机对联合事件的稀疏化）；(ii) 条件质量**集中带** $\\mathrm{exc}_1\\approx k/2$——'
 '$n{=}18$：仅 $\\mathrm{exc}_1\\in\\{4,6\\}$ 桶有联合事件（$\\mathrm{rel}\\approx2.0$）、其余桶全零；'
 '$n{=}21$：**全部质量集中于 $\\mathrm{exc}_1{=}6$（$\\mathrm{rel}{=}3.76$）、七个相邻桶全零**；'
 '(iii) 低 $\\mathrm{exc}_1$（$\\le3$）桶联合恒 $0$——**与固定对（R1612）方向相反**：随机对下'
 '$A_1$ 稀（低超额）反而使联合不可能，联合只在「两条独立随机路的超额各自落在窄带」时发生。'
 '**机制综合（R1612+R1614）**：预算守恒把联合事件压进 $\\mathrm{exc}_1$ 的**窄带**（其宽度 $\\sim$'
 '两条超额剖面的卷积支），带内 $\\mathrm{rel}>1$（正相关）、带外恒 $0$（硬压制）——总体 $\\rho<1$ 由'
 '**带的窄度**决定。**(A4) 的 $\\Phi_2$ 剖面式定型**：$\\Phi_2=2\\Phi_1^{\\rm typ}+\\log\\big['
 'P(\\mathrm{exc}_1\\in\\text{band})\\cdot P(\\mathrm{exc}_2\\in\\text{band}\\mid\\mathrm{exc}_1)/'
 'P(\\mathrm{exc}_1{=}1)^2\\big]$，带宽的 $n$-标度（数值上 $\\to$ 窄于 $\\sqrt n$）是剩余的'
 '唯一量。统计警示：$n{=}21$ 的联合仅 $\\sim4$ 事件（每桶 $0$–$3$），读数是**存在性级**，'
 '带宽定量须 $\\ge10^2$ 倍样本。｜`COMPUTATIONALLY_VERIFIED｜research/r1614a_randpairs.py`、logs/r1614a_randpairs.log')

i = find1(lambda l: l.startswith('**R1613（$n$-标度设计 no-go'), 'R1613 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1614 | 随机对 exc 律：联合质量集中带（$n{=}21$ 全部在 $\\mathrm{exc}_1{=}6$、邻桶全零）+ 低超额桶恒零'
 '（与固定对符号相反）⟹ $\\rho<1$ 由带宽窄度决定；$\\Phi_2$ 剖面式定型 | 带宽 $n$-标度未定量'
 '（$n{=}21$ 仅 $\\sim4$ 事件，需 $10^2\\times$ 样本） |')
i2 = find1(lambda l: l.startswith('| R1613 | 固定连续对的 $n$-标度设计 no-go'), 'milestone R1613')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1613 | 见正文（标度设计 no-go）'), 'A.4 R1613 row')
lines[i3+1:i3+1] = ['| R1614 | 见正文（随机对 exc 律 + 带结构） | `COMPUTATIONALLY_VERIFIED｜research/r1614a_randpairs.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1614' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1614_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1613（n-标度设计 no-go）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1614（随机对 exc 律 + 带结构）**：`r1614a_randpairs.py`（随机 k-子集对按 exc₁ 分桶：n=21 联合质量全部集中于 exc₁=6、七个邻桶全零、低超额桶恒零（与固定对符号相反）⟹ ρ<1 由带宽窄度决定；Φ₂ 剖面式定型 = 带概率 × 条件带概率 / 单点²；警示：n=21 仅 ~4 联合事件，带宽定量需 10²× 样本）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
