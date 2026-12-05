# -*- coding: utf-8 -*-
# r1609b_doc.py : erratum — R1608 Delta bookkeeping had wrong variational
# object; downgrade claim + register corrected target.
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1609_' + ts + '.md')

# 1) correct R1608 entry
i = find1(lambda l: l.startswith('**R1608（鞍点 $O(1)$ 记账'), 'R1608 entry')
lines[i] = ('**R1608（鞍点记账；`COMPUTATIONALLY_VERIFIED`——**结论已由 R1609 勘误降级**）** '
 '在均场核模型上数值扫描 $(n_S,n_T)$：鞍点位置在平衡分裂附近（$(8,8),(13,13),(33,33),(68,68)$ @ $n=12..96$）。'
 '**勘误（R1609）**：本条原以 $\\max[\\mathrm{Ent}+F_1+F_2]$ 为变分对象并据 $\\Delta>0$ 声称'
 '「(A4) 率级组件全就位」——**对象错误**：联合概率 $p(r)\\sim\\max_\\gamma[\\mathrm{Ent}(\\gamma)-F_1-F_2]$'
 '（率 $\\Phi_2=\\min_\\gamma[F_1+F_2-\\mathrm{Ent}]$），原式把 $F$ 的符号并错；'
 '「$\\Delta$ 随 $n$ 增长」读数系错误对象的产物，**不得引用**。保留的可靠部分：鞍点位置数值'
 '（平衡分裂确认）与 $\\Delta(n)$ 的数值本身（作为错误对象的值）。｜`COMPUTATIONALLY_VERIFIED｜research/r1608a_o1.py`（勘误见 R1609）')

# 2) new R1609 entry with corrected object + honest result
E1 = ('**R1609（$S$–$S$ 边一阶修正 + 正确变分对象 + 勘误 R1608；`COMPUTATIONALLY_VERIFIED`）** '
 '(i) **修正的 $F$**：$e_{SS}(n_S)=\\tfrac{(d(k-r)-n_S)(k-r-1)}{2(n-1)}$（$S$-stub 预算被 $n_S$ 占用的一阶效应），'
 '$\\mu_1(n_S)=\\tfrac{2}{k}\\big(e_{RR}+n_S+e_{SS}(n_S)\\big)$——并入后 $\\mu$ 对 $n_S$ 仿射（斜率'
 '$\\tfrac2k(1-\\tfrac{k-r-1}{2(n-1)})>0$），凸性保持。(ii) **正确对象**：$\\Phi_2=\\min_\\gamma[F_1+F_2-\\mathrm{Ent}(\\gamma)]$、'
 '单副本 $\\Phi_1=F(x_{\\rm typ})-\\tfrac{\\mathrm{Ent}_{\\rm typ}}{n}$ 口径对齐待做；R1608 的 $\\Delta$ 表'
 '（$n{=}24..6144$、线性拟合 $R^2{=}1.000$、$\\Delta/n\\to0.34$）系错误对象读数。'
 '(iii) **(A4) 率级组件状态回退**：回退到「F 显式（R1607）+ 对称化引理（R1606）就位；'
 '联合率 $\\Phi_2$ 的正确变分评估与前因子换元**未完成**」。**教训（D-272）**：变分对象的符号'
 '（$\\max[\\mathrm{Ent}-F]$ vs $\\max[\\mathrm{Ent}+F]$）必须由概率–指数对应逐项核验，不得由「$\\Delta>0$ 方向合预期」'
 '反推——本条由增长阶异常（$\\Delta/n\\to0.34>0$ 与实测 $\\rho<1$ 矛盾）触发自查发现。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1609a_growth.py`')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1609 | 勘误 R1608（变分对象符号错：应为 $\\Phi_2=\\min_\\gamma[F_1{+}F_2{-}\\mathrm{Ent}]$）；'
 '$S$–$S$ 边一阶修正并入 $F$（仿射性、凸性保持）；(A4) 率级状态回退至 R1606+R1607 | '
 '正确对象的 $\\Phi_2$ 数值评估；前因子换元；D-272 固化 |')
i2 = find1(lambda l: l.startswith('| R1608 | 鞍点数值变分'), 'milestone R1608')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1608 | 见正文（O(1) 记账）'), 'A.4 R1608 row')
lines[i3+1:i3+1] = ['| R1609 | 见正文（勘误 + 修正 F） | `COMPUTATIONALLY_VERIFIED｜research/r1609a_growth.py` |']

# 3) D-272 into appendix B
i4 = find1(lambda l: l.startswith('| D-271 |'), 'D-271 row')
lines[i4+1:i4+1] = ['| D-272 | **变分对象符号自检**：率函数的变分对象（max[Ent−F] vs max[Ent+F]）必须由概率–指数对应逐项推出；「数值方向合预期」不构成符号正确的证据（R1608 由 Δ/n→0.34 与实测 ρ<1 矛盾触发自查发现，R1609 勘误） |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if ('R1609' in l or 'R1608' in l) and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1609_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1608（鞍点 O(1) 记账）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1609（勘误 R1608 + 修正 F）**：`r1609a_growth.py`（S–S 预算一阶修正并入 F：μ 仿射、凸性保持；发现 R1608 变分对象符号错误（应为 Φ₂=min_γ[F₁+F₂−Ent]），原 Δ 表作废、(A4) 率级状态回退至 R1606+R1607；D-272 固化：变分对象符号须由概率–指数对应逐项核验）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
