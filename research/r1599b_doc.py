# -*- coding: utf-8 -*-
# r1599b_doc.py : document R1599 (rate-coincision deduction) into main doc.
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1599_' + ts + '.md')

E1 = ('**R1599（(A4) 中部抑制的率重合推论 + 标度表；分析性，基于 R1596/R1597 已门验数据）** '
 '超几何中心 $r^\\ast=k^2/n$ 处的 $\\rho$（$d4$、$k=2n/3$、$30$ 图/点）：'
 '$n=12/15/18/21 \\mapsto 0.535/0.549/0.568/0.618$——**单调升、无 $e^{-cn}$ 衰减亦无 $1-o(1)$ 塌缩**，'
 '线性拟合 $\\rho_{\\rm center}=0.700-2.10/n$（$1/n$ 外推极限 $\\approx0.70$，小 $n$ 拟合仅供参考）。'
 '**推论（次指数重合）**：中部 $\\rho=\\Theta(1) \\iff \\Phi_2(\\alpha,\\tilde\\rho)=2\\Phi_1(\\alpha)+O(1/n)$'
 '（$\\Phi_2$ = 二副本联合率、$\\Phi_1$ = 单副本率）——二阶矩不等式在中间重叠区由**前因子 $/O(1)$ 项**裁决，'
 '翼区由预算耦合（R1598）+ 指数权重压制（R1596/1597）裁决 ⟹ (A4) 的完整证明结构 = '
 '「翼区率严格占优 + 中区 $O(1)$ 项的 Hessian/局部 CLT 控制」，与 DSS 模板的 SSC 分工同型。'
 '**下一动作**：大 $n$ 成对 MC 采样器（拒绝式均匀 $k$-子集 → pf 对的重叠直方图 + 重归一化）'
 '把中心 $\\rho$ 表推到 $n\\sim30$，判定 $0.70$ 外推极限的真值（趋 $1$ = 二阶矩直接闭合；趋常数 $<1$ = 需截断/SSC）。'
 '｜`研究数据：research/r1596a_rho.json + r1599a_analysis.py`')

i = find1(lambda l: l.startswith('**R1598（(A4) 预算耦合核'), 'R1598 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1599 | 率重合推论：中部 $\\rho=\\Theta(1) \\iff \\Phi_2=2\\Phi_1+O(1/n)$；'
 '中心 $\\rho$ 表 $0.535\\to0.618$（$n=12..21$，单调升，$1/n$ 外推 $\\approx0.70$）；'
 '(A4) = 翼区率占优 + 中区 $O(1)$ Hessian 控制 | 外推极限真值未判（需 $n\\sim30$ 成对 MC）；'
 '$\\Phi_2$ 无显式式 |')
i2 = find1(lambda l: l.startswith('| R1598 | 预算耦合核 U 形'), 'milestone R1598')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1598 | 见正文（预算耦合核判决）'), 'A.4 R1598 row')
lines[i3+1:i3+1] = ['| R1599 | 见正文（率重合推论 + 标度表） | `分析性｜research/r1599a_analysis.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1599' in l and l.count('$') % 2]
print('parity bad:', len(bad))
