# -*- coding: utf-8 -*-
# r1605b_doc.py : document R1605 (gamma-split model: joint concentrates on
# balanced splits; cross-split anti-correlation dominates).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1605_' + ts + '.md')

E1 = ('**R1605（$\\gamma$-分裂分层模型：联合事件集中于平衡分裂 + 跨分裂反相关主导；`COMPUTATIONALLY_VERIFIED`）** '
 '固定对（同前口径，$1.2\\times10^6$ 样本）按分裂向量 $(n_{RS},n_{RT})$（$R$-stub 定向计数；$125$ 个分裂、'
 '大桶覆盖 $98.5\\%$）分层。**三条读数**：(i) $\\rho=0.079$（$4$ 联合事件，与 R1603 的 CI 相容下沿）；'
 '(ii) **全部 $4$ 个联合事件落在平衡分裂 $n_{RS}{=}n_{RT}\\in\\{5,6,7\\}$**（对称构型）；'
 '(iii) 分裂层独立模型预测联合 $\\approx0$ vs 实测 $4$——**给定分裂后两事件正相关**，'
 '而总 $\\rho\\ll1$ ⟹ **主导效应是 $(n_{RS},n_{RT})$ 边缘分布本身的反相关**（定向竞争：各副本 pf 偏好'
 '己向流入少 ⟹ pf-条件化把 $\\gamma$ 推向「对方多、己方少」，两副本互斥），层内正相关为次级。'
 '**$\\Phi_2$ 变分式验证判据成立**：$\\Phi_2=\\inf_\\gamma[\\mathrm{Ent}(\\gamma)+\\Phi_1^{S\\text{-向}}(\\gamma)+'
 '\\Phi_1^{T\\text{-向}}(\\gamma)]$ 的鞍点在平衡分裂 $\\gamma_S{=}\\gamma_T$ 附近（与 (ii) 一致），'
 '抑制项来自 $\\gamma$ 的竞争性重排（与 (iii) 一致）。**(A4) 收官条件（明确）**：证 $\\inf_\\gamma$ 点的'
 '$\\Phi_2>2\\Phi_1$（或 $=2\\Phi_1+O(\\log n/n)$）即得二阶矩不等式；平衡分裂鞍点的存在性=下一个纸面目标。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1605a_gamma.py`、logs/r1605a_gamma.log')

i = find1(lambda l: l.startswith('**R1604（全 $E_R$ 条件化 + 消元定载体'), 'R1604 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1605 | $\\gamma$-分裂分层：$4/4$ 联合事件在平衡分裂 $n_{RS}{=}n_{RT}$；层内正相关（预测 $0$ vs 实测 $4$）、'
 '跨层反相关主导 ⟹ $\\Phi_2=\\inf_\\gamma[\\cdot]$ 鞍点在平衡分裂、抑制来自 $\\gamma$ 竞争重排 | '
 '平衡分裂鞍点存在性的纸面证明；$\\Phi_1^{S\\text{-向}}$ 的显式式 |')
i2 = find1(lambda l: l.startswith('| R1604 | 全 $E_R$ 条件化'), 'milestone R1604')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1604 | 见正文（全 E_R 条件化 + 消元定载体）'), 'A.4 R1604 row')
lines[i3+1:i3+1] = ['| R1605 | 见正文（γ-分裂分层 + 鞍点判据） | `COMPUTATIONALLY_VERIFIED｜research/r1605a_gamma.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1605' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1605_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1604（全 E_R 条件化 + 消元定载体）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1605（γ-分裂分层）**：`r1605a_gamma.py`（1.2e6 样本按 (n_RS,n_RT) 分层：ρ=0.079；4/4 联合事件在平衡分裂 n_RS=n_RT∈{5,6,7}；层内正相关（预测 0 vs 实测 4）、跨层反相关主导 ⟹ Φ₂=inf_γ[·] 鞍点在平衡分裂、抑制来自 γ 竞争重排；收官条件 = 平衡分裂鞍点存在性）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
