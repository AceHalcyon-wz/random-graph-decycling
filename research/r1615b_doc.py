# -*- coding: utf-8 -*-
# r1615b_doc.py : document R1615 (40x band measurement: narrow-band reading
# overturned; smooth monotone rel curve; rel(1) matches engine rho_center).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1615_' + ts + '.md')

E1 = ('**R1615（$40\\times$ 大样本带宽测量：窄带读数被推翻，光滑单调 $\\mathrm{rel}$ 曲线；`COMPUTATIONALLY_VERIFIED`）** '
 '随机对按 $\\mathrm{exc}_1$ 分桶（$n=12/15/18$，$1.2\\times10^5$–$2.4\\times10^5$ 对/点）。**推翻 R1614 窄带读数**：'
 '大样本下 $\\mathrm{rel}(e):=P[\\mathrm{pf}_2\\mid\\mathrm{exc}_1{=}e]/P_2$ 是**光滑单调升曲线**'
 '（$n{=}12$：$0.47\\to1.84$；$n{=}15$：$0.58\\to1.94$），非窄带——R1614 的「带」系 $\\sim4$ 事件伪象。'
 '**定量闭合**：$\\mathrm{rel}(1)=0.471$（$n{=}12$，$2399$ 桶样本、$\\sim23$ 联合事件）与引擎口径'
 '$\\rho_{\\rm center}(n{=}12)=0.535$ **一致**（$\\mathrm{pf}_1\\iff\\mathrm{exc}_1{=}1$）；$n{=}15$ 的 $\\mathrm{rel}(1)=0.91$'
 '（$611$ 样本、$\\sim3$ 事件，CI 宽）；$n{=}18$ 端点桶噪声伪影（$\\mathrm{rel}(1)=14.6$ 系 $2/88$ 事件，弃用）。'
 '**机制定型（最终形态）**：负依赖 = $\\mathrm{rel}$ 曲线在 $e{=}1$ 处于底部——$A_1$ 近无圈（$\\mathrm{exc}_1{=}1$）'
 '使 $A_2$ pf 概率压至 $\\sim0.5\\times$，随 $\\mathrm{exc}_1$ 升至典型值恢复 $1$、更高转正；'
 '$\\rho_{\\rm center}=\\mathrm{rel}(1)$。**(A4) 显式式（可写）**：'
 '$\\rho=\\mathrm{rel}(1)=P(\\mathrm{exc}_2{=}1\\mid\\mathrm{exc}_1{=}1)/P(\\mathrm{exc}_2{=}1)$——预算守恒下的**同一剖面的平移比**；'
 '二阶矩不等式化为 $\\mathrm{rel}(1)\\le1+O(1/n)$，即联合超额剖面的 $1$-平移占优（下一样本：'
 '$n{=}15,18$ 端点桶 $\\ge10^3$ 事件级测量）。｜`COMPUTATIONALLY_VERIFIED｜research/r1615a_band.py`、logs/r1615a_band.log')

i = find1(lambda l: l.startswith('**R1614（随机对 $(\\mathrm{exc}_1,\\mathrm{exc}_2)$ 律'), 'R1614 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1615 | $40\\times$ 样本推翻窄带（光滑单调 $\\mathrm{rel}$ 曲线）；$\\mathrm{rel}(1)=0.471\\approx\\rho_{\\rm center}=0.535$（$n{=}12$）'
 '⟹ $\\rho=\\mathrm{rel}(1)$、(A4) 化为「联合超额剖面 $1$-平移占优 $\\mathrm{rel}(1)\\le1{+}O(1/n)$」 | '
 '$n{\\ge}15$ 端点桶仍噪声级；剖面平移比的解析式 |')
i2 = find1(lambda l: l.startswith('| R1614 | 随机对 exc 律'), 'milestone R1614')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1614 | 见正文（随机对 exc 律 + 带结构）'), 'A.4 R1614 row')
lines[i3+1:i3+1] = ['| R1615 | 见正文（推翻窄带 + rel(1) 闭合） | `COMPUTATIONALLY_VERIFIED｜research/r1615a_band.py` |']

# erratum marker on R1614
i4 = find1(lambda l: l.startswith('**R1614（随机对'), 'R1614 head')
lines[i4] = lines[i4].replace('**R1614（随机对 $(\\mathrm{exc}_1,\\mathrm{exc}_2)$ 律的 $n$-标度：质量集中带与符号反转；`COMPUTATIONALLY_VERIFIED`）**',
 '**R1614（随机对 $(\\mathrm{exc}_1,\\mathrm{exc}_2)$ 律：~~质量集中带~~【窄带读数已被 R1615 的 $40\\times$ 样本推翻，系 $\\sim4$ 事件伪象】；`COMPUTATIONALLY_VERIFIED`）**')

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1615' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1615_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1614（随机对 exc 律 + 带结构）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1615（40× 带宽测量推翻窄带）**：`r1615a_band.py`（1.2–2.4e5 对/点：rel(e) 光滑单调升曲线 0.47→1.84，R1614 窄带系 4 事件伪象；rel(1)=0.471 ≈ ρ_center=0.535（n=12）⟹ ρ=rel(1)、(A4) 化为「联合超额剖面 1-平移占优 rel(1)≤1+O(1/n)」；n≥15 端点桶仍噪声级）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
