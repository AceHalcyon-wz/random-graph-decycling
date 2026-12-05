# -*- coding: utf-8 -*-
# r1612b_doc.py : document R1612 (conditional excess profile: budget
# conservation closes the mechanism quantitatively at fixed-pair level).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1612_' + ts + '.md')

E1 = ('**R1612（条件超额率剖面：预算守恒定律，机制在固定对层面定量闭合；`COMPUTATIONALLY_VERIFIED`）** '
 '固定对（$n{=}12,d{=}4,k{=}8,r{=}5$，$6\\times10^5$ 样本）记录 $(\\mathrm{pf}_1,\\mathrm{pf}_2,\\mathrm{exc}_1,\\mathrm{exc}_2)$'
 '（$\\mathrm{exc}_i=e(A_i)-(|A_i|-\\mathrm{comps}_i)$ = 总圈秩超额）。**三条读数**：'
 '(i) $P[\\mathrm{pf}_2\\mid\\mathrm{exc}_1]$ 对 $\\mathrm{exc}_1$ **单调升**（$0.0017@\\mathrm{exc}_1{=}1\\to0.021@6$；'
 '边际 $P_2=0.0142$）——$A_1$ 超额越低，$A_2$ 越难 pf；**(ii) pf$_1\\iff\\mathrm{exc}_1{=}1$（恰单圈）**，'
 '故 $P[\\mathrm{pf}_2\\mid\\mathrm{pf}_1]\\approx P[\\mathrm{pf}_2\\mid\\mathrm{exc}_1{=}1]=0.0017=P_2\\times0.123$——'
 '**$8.2\\times$ 压制 ≈ 实测 $1/\\rho_{\\rm fixedpair}$（$\\rho\\approx0.13$）量级吻合**；'
 '(iii) $\\mathrm{pf}_1$ 样本的 $\\mathrm{exc}_2$ 直方图集中于 $3$–$5$（$\\mathrm{exc}_1{=}1$ 配 $\\mathrm{exc}_2$ 均值 $\\approx3.8$）'
 '——**$\\mathrm{exc}_1+\\mathrm{exc}_2$ 近守恒（预算律）**：两副本分摊同一总超额预算，$A_1$ 取最小值 $1$ '
 '迫使 $A_2$ 承载剩余。**机制链闭合（R1598–R1612）**：负依赖 = 预算守恒下的超额反相关；'
 '「共享结构率 $+$ 条件超额率」的 $\\Phi_2$ 重建有了显式骨架——$\\Phi_2=\\mathrm{rate}(\\mathrm{exc}_{\\rm tot}\\ \\text{剖面})'
 '+\\log P[\\mathrm{exc}_2{=}1\\mid\\mathrm{exc}_1{=}1]$，且后者已被直接测得。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1612a_excess.py`、logs/r1612a_excess.log')

i = find1(lambda l: l.startswith('**R1611（容斥修正不足 + 正确分解识别'), 'R1611 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1612 | 条件超额剖面：$P[\\mathrm{pf}_2|\\mathrm{exc}_1]$ 单调升、$\\mathrm{pf}_1\\iff\\mathrm{exc}_1{=}1$、'
 '$P[\\mathrm{pf}_2|\\mathrm{exc}_1{=}1]=0.123P_2\\approx\\rho^{-1}$ 量级吻合；预算守恒律 $\\mathrm{exc}_1+\\mathrm{exc}_2$ 近恒 ⟹ '
 '机制链 R1598–R1612 定量闭合（固定对层面） | $\\Phi_2$ 的剖面显式式与 $n$-标度；引擎口径全对平均 |')
i2 = find1(lambda l: l.startswith('| R1611 | 容斥版评估'), 'milestone R1611')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1611 | 见正文（容斥不足 + 条件超额分解）'), 'A.4 R1611 row')
lines[i3+1:i3+1] = ['| R1612 | 见正文（预算守恒 + 定量闭合） | `COMPUTATIONALLY_VERIFIED｜research/r1612a_excess.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1612' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1612_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1611（容斥不足 + 条件超额分解识别）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1612（条件超额剖面：预算守恒定量闭合）**：`r1612a_excess.py`（600k 样本：P[pf₂|exc₁] 单调升 0.0017→0.021；pf₁⟺exc₁=1；P[pf₂|exc₁=1]=0.123·P₂ ≈ ρ⁻¹ 量级吻合；exc₁+exc₂ 近守恒 ⟹ 负依赖 = 预算守恒下的超额反相关，机制链 R1598–R1612 定量闭合于固定对层面）。落盘见 logs/r1612a_excess.log。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
