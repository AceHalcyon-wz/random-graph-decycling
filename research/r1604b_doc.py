# -*- coding: utf-8 -*-
# r1604b_doc.py : document R1604 (full-E_R conditioning + carrier isolation
# by elimination = R-stub directional allocation).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1604_' + ts + '.md')

E1 = ('**R1604（全 $E_R$ 条件化 + 消元定载体：$R$-stub 定向分配；`COMPUTATIONALLY_VERIFIED`）** '
 '固定对（同 R1601/R1603 口径，$1.2\\times10^6$ 样本）：按**完整 $R$-边集 $E_R$**（$1020$ 个不同哈希，'
 'top-$400$ 覆盖 $73\\%$ 质量）分层。「给定 $E_R$ 独立」混合模型给 $\\rho_{\\rm model}=2.19$（跨 $E_R$ 类'
 '**正**协同——对 $A_1$ 好的 $R$-结构也对 $A_2$ 好）而实测 $\\rho=0.121$（$6$ 联合事件）——'
 '全 $E_R$ 分层仍不吸收抑制；桶内 $6$ 个联合事件与桶内独立（预测 $\\approx4.9$）在噪声内相容。'
 '**消元论证（R1598–R1604 七连判收官）**：给定 $E_R$ 后，配对随机性只剩 (a) $R$-stub 的 $S/T/U$ '
 '定向分配（多项式）与 (b) $S/T/U$ 内部及互跨配对；$(b)$ 对两副本独立 ⟹ **负依赖载体唯一可能 = (a) '
 '$R$-stub 定向分配**。机制自洽：$A_1$-pf 偏好 $R$-stub 流向 $T/U$（$R$–$S$ 边是 $A_1$ 内部超额源），'
 '$A_2$-pf 偏好流向 $S/U$——定向预算竞争；R1598 之 $\\mathrm{corr}(e_1,e_2)\\approx0$ 系 $S$–$S$/$T$–$T$ '
 '自由边在原始协方差中相消，pf-条件化后方 向性显现。**$\\Phi_2$ 的交互项定型**：共享分裂参数 '
 '$\\gamma=(\\gamma_S,\\gamma_T,\\gamma_U)$（$R$-stub 分配比例）作为联合变分变量，'
 '$\\Phi_2=\\inf_\\gamma\\big[\\mathrm{Ent}(\\gamma)+\\Phi_1^{(S\\text{-向}})+\\Phi_1^{(T\\text{-向}})\\big]$ 型——'
 '两副本率各自对「己向流入质量」单调，竞争给 $\\rho<1$。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1604a_erfull.py`、logs/r1604a_erfull.log')

i = find1(lambda l: l.startswith('**R1603（$2\\times10^6$ 样本固定对诊断'), 'R1603 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1604 | 全 $E_R$ 条件化（$1020$ 哈希/$73\\%$ 质量）：混合模型 $\\rho_{\\rm model}=2.19>1$ vs 实测 $0.121$ ⟹ '
 '消元定载体 = $R$-stub $S/T/U$ 定向分配；$\\Phi_2$ 交互项定型为共享分裂参数 $\\gamma$ 的变分式 | '
 '$\\gamma$-变分式的显式推导与引擎对撞；桶内统计仅 $6$ 事件 |')
i2 = find1(lambda l: l.startswith('| R1603 | $2\\times10^6$ 样本'), 'milestone R1603')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1603 | 见正文（2e6 诊断 + 指纹分桶）'), 'A.4 R1603 row')
lines[i3+1:i3+1] = ['| R1604 | 见正文（全 E_R 条件化 + 消元定载体） | `COMPUTATIONALLY_VERIFIED｜research/r1604a_erfull.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1604' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1604_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1603（2×10⁶ 固定对诊断）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1604（全 E_R 条件化 + 消元定载体）**：`r1604a_erfull.py`（1020 个 E_R 哈希、top-400 覆盖 73%；混合模型 ρ_model=2.19 vs 实测 0.121 ⟹ 七连判收官：负依赖唯一可能载体 = R-stub 的 S/T/U 定向分配；Φ₂ 交互项定型为共享分裂参数 γ 的变分式）。落盘见 logs/r1604a_erfull.log。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
