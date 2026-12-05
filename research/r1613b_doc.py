# -*- coding: utf-8 -*-
# r1613b_doc.py : document R1613 (n-scaling design no-go + correct design).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1613_' + ts + '.md')

E1 = ('**R1613（$n$-标度设计 no-go：固定连续对饥饿；`COMPUTATIONALLY_VERIFIED`）** '
 '固定对取**连续区间** $A_1=\\{0..k{-}1\\}$（环面初始子的稠密带）时 $P_1$ 随 $n$ 指数衰减'
 '（$0.0029\\to1.3\\times10^{-5}$，$n=12\\to21$），条件估计饥饿（$\\mathrm{exc}_1{=}1$ 事件 $838\\to2$）、'
 '$P[\\mathrm{pf}_2|\\mathrm{exc}_1{=}1]$ 无分辨率 ⟹ **固定对 $n$-标度设计对连续区间对不适用**——'
 'n=12 的 R1612 读数有效（事件充足）但无法直接外推。**正确设计（登记）**：回到 R1595 引擎，'
 '逐图枚举全部 pf-子集对、按 $(\\mathrm{exc}_1,\\mathrm{exc}_2)$ 分桶（随机对、无区间偏置），'
 '在 $n=12..21$ 上直接测 $\\log P[\\mathrm{exc}_2{=}1\\mid\\mathrm{exc}_1{=}1]$ 的 $n$-斜率。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1613a_nscale.py`、logs/r1613a_nscale.log')

i = find1(lambda l: l.startswith('**R1612（条件超额率剖面'), 'R1612 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1613 | 固定连续对的 $n$-标度设计 no-go（$P_1$ 指数饥饿、条件无分辨率）；'
 '正确设计 = 引擎内随机对 $(\\mathrm{exc}_1,\\mathrm{exc}_2)$ 分桶 | 随机对标度实验未跑 |')
i2 = find1(lambda l: l.startswith('| R1612 | 条件超额剖面'), 'milestone R1612')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1612 | 见正文（预算守恒 + 定量闭合）'), 'A.4 R1612 row')
lines[i3+1:i3+1] = ['| R1613 | 见正文（标度设计 no-go） | `COMPUTATIONALLY_VERIFIED｜research/r1613a_nscale.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1613' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1613_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1612（条件超额剖面：预算守恒定量闭合）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1613（n-标度设计 no-go）**：`r1613a_nscale.py`（固定连续区间对 P₁ 指数饥饿 0.0029→1.3e-5、exc₁=1 事件 838→2，条件无分辨率 ⟹ 设计不适用；正确设计 = 引擎内随机对 (exc₁,exc₂) 分桶，未跑）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
