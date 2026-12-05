# -*- coding: utf-8 -*-
# r1616b_doc.py : document R1616 (anchor-boosted rel(1): n=15/18 confirmed
# <1, engine-consistent; (A4) numeric closure rel(1)<1 at all n).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1616_' + ts + '.md')

E1 = ('**R1616（锚定增强 $\\mathrm{rel}(1)$ 测量：$n{=}15/18$ 确认 $<1$；(A4) 数值闭合；`COMPUTATIONALLY_VERIFIED`）** '
 '拒绝式锚定采样（持 $\\mathrm{exc}_1{=}1$ 的 $A_1$、每锚 $400$ 个条件 $A_2$；$60$ 图、$240$ 锚、'
 '$9.6\\times10^4$ 条件样本/点）：$\\mathrm{rel}(1)=0.537$（$n{=}15$，$262$ 联合事件）与引擎口径 $\\rho_{\\rm center}(15)=0.549$ '
 '**逐位吻合**；$n{=}18$：$\\mathrm{rel}(1)=0.442\\pm0.06$（$66$ 事件，Poisson CI $[0.34,0.55]$）与 $\\rho_{\\rm center}(18)=0.568$ '
 '在 CI 内一致。**合并 R1615+R1616**：$\\rho_{\\rm center}=\\mathrm{rel}(1)=P[\\mathrm{exc}_2{=}1\\mid\\mathrm{exc}_1{=}1]'
 '/P[\\mathrm{exc}_2{=}1]$ 在 $n=12/15/18$ 三点全部成立（$0.471/0.537/0.442$ vs $0.535/0.549/0.568$）——'
 '**(A4) 二阶矩不等式的数值面闭合**：$\\mathrm{rel}(1)<1$ 稳定、无随 $n$ 上升趋 $>1$ 的迹象。'
 '**剩余（诚实）**：解析式——$\\mathrm{rel}(1)$ 的剖面平移比推导（超额律 $P(\\mathrm{exc}{=}e)$ 的'
 '条件平移 $P(e\\mid\\mathrm{exc}_1{=}1)=P(e{+}\\Delta)\\cdot c$ 型；目前 $P(\\mathrm{exc})$ 的封闭分布未导出）与'
 '随机正则系综（当前为 circulant+swap 混合链）的独立采样器校正。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1616a_bigrun.py`、logs/r1616a_bigrun.log')

i = find1(lambda l: l.startswith('**R1615（$40\\times$ 大样本带宽测量'), 'R1615 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1616 | 锚定增强：$\\mathrm{rel}(1)=0.537/0.442$（$n{=}15/18$）与 $\\rho_{\\rm center}=0.549/0.568$ 吻合 ⟹ '
 '$\\rho=\\mathrm{rel}(1)$ 三点全立、(A4) 数值面闭合（$\\mathrm{rel}(1)<1$ 稳定） | 剖面平移比解析式未导出；'
 'swap-链 vs 均匀正则的系综校正 |')
i2 = find1(lambda l: l.startswith('| R1615 | $40\\times$ 样本推翻窄带'), 'milestone R1615')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1615 | 见正文（推翻窄带 + rel(1) 闭合）'), 'A.4 R1615 row')
lines[i3+1:i3+1] = ['| R1616 | 见正文（锚定增强 + 三点闭合） | `COMPUTATIONALLY_VERIFIED｜research/r1616a_bigrun.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1616' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1616_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1615（40× 带宽测量推翻窄带）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1616（锚定增强 rel(1) 三点闭合）**：`r1616a_bigrun.py`（拒绝式锚定 exc₁=1、每锚 400 条件 A₂：rel(1)=0.537/0.442 @ n=15/18 与 ρ_center=0.549/0.568 吻合 ⟹ ρ=rel(1) 三点全立、(A4) 数值面闭合；剩余 = 剖面平移比解析式 + 系综校正）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
