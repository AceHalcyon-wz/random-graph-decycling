# -*- coding: utf-8 -*-
# r1610b_doc.py : document R1610 (corrected-object evaluation reveals
# shared-R double-counting; fix identified).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1610_' + ts + '.md')

E1 = ('**R1610（正确对象评估：核模型对共享 $R$-块率双重计费；`COMPUTATIONALLY_VERIFIED` + 模型缺陷识别）** '
 '在正确对象 $\\Phi_2=\\min_\\gamma[F_1+F_2-\\mathrm{Ent}(\\gamma)]$（$F$ 用 R1609 修正版、对角线化简）下评估'
 '（$d{=}4$、$k=2n/3$、$r{=}k^2/n$、$n=24..1536$）：$\\mathrm{rate\\_gap}/n\\to-1.83$、'
 '$\\log\\rho_{\\rm rate}/n\\to-1.70$——**与实测矛盾**（引擎 $\\log\\rho_{\\rm center}\\approx-0.6$ 且 $\\Theta(1)$、'
 'R1599 要求 $\\Phi_2-2\\Phi_1=O(1)$）。**缺陷识别（本条增量）**：朴素二副本核率把 $\\psi$-率各施于'
 '整个 $k$-集两次，**共享 $R$-块的环率被计了两次**（现实中 $R$-环同时杀死两事件，概率上只应计一次）；'
 '正确结构 $\\Phi_2\\approx\\Phi_1(R\\cup S)+\\Phi_1(R\\cup T)-\\Phi_1(R)$（容斥一次 $R$）——'
 '代入后 $\\Phi_2-2\\Phi_1\\approx-\\Phi_1(R)+\\Phi_1^{S\\text{-扰动}}+\\Phi_1^{T\\text{-扰动}}=O(\\sqrt r\\,)$ 级，'
 '与 R1599 的 $\\Theta(1)$/$O(1)$ 结构相容（待数值确认）。**结论**：(A4) 的率级状态 = '
 '「对象与符号已定（R1609+R1610）、$F$ 显式凸（R1607）、对称化（R1606）；核模型须改为容斥版'
 '$\\Phi_2^{\\rm incl}$ 并重做对撞」。｜`COMPUTATIONALLY_VERIFIED｜research/r1610a_correct.py`')

i = find1(lambda l: l.startswith('**R1609（$S$–$S$ 边一阶修正 + 正确变分对象'), 'R1609 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1610 | 正确对象数值评估：$\\log\\rho_{\\rm rate}/n\\to-1.70$ 与实测 $\\Theta(1)$ 矛盾 ⟹ 识别核模型'
 '双重计费共享 $R$-环率；修正结构 $\\Phi_2=\\Phi_1^{RS}+\\Phi_1^{RT}-\\Phi_1^R$（容斥） | 容斥版重做对撞；'
 '$\\Phi_1(R)$ 显式 |')
i2 = find1(lambda l: l.startswith('| R1609 | 勘误 R1608'), 'milestone R1609')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1609 | 见正文（勘误 + 修正 F）'), 'A.4 R1609 row')
lines[i3+1:i3+1] = ['| R1610 | 见正文（双重计费识别 + 容斥修正结构） | `COMPUTATIONALLY_VERIFIED｜research/r1610a_correct.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1610' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1610_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1609（勘误 R1608 + 修正 F）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1610（正确对象评估 + 双重计费识别）**：`r1610a_correct.py`（Φ₂=min[F₁+F₂−Ent] 对角化简评估：logρ_rate/n→−1.70 与实测 Θ(1) 矛盾 ⟹ 核模型把共享 R-环率计了两次；修正结构 Φ₂=Φ₁(RS)+Φ₁(RT)−Φ₁(R)（容斥，下轮对撞）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
