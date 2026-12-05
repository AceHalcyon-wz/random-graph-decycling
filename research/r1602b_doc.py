# -*- coding: utf-8 -*-
# r1602b_doc.py : document R1602 (e(R)-independence stratification no-go +
# 3-event caveat + corrected asymmetric normalization).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1602_' + ts + '.md')

E1 = ('**R1602（$e(R)$-分层独立性模型否证 + $3$-事件置信区间；no-go + 口径修正）** '
 '按 R1601 把分解变量取 $e(R)$ 后检验「给定 $e(R)$ 独立」模型：$p(r)=\\sum_{eR}w\\,P_1(eR)P_2(eR)$、'
 '$\\rho_{\\rm model}=p/(p_{0,1}p_{0,2})$（非对称归一——首版误用 $p_{0,1}^2$）。**判决**：'
 '$\\rho_{\\rm model}\\approx3.2>1$（跨桶正相关：$P_1,P_2$ 均随 $eR$ 降），而实测 $\\rho=0.174$ 的 '
 '$95\\%$ Poisson CI $=[0.037,0.51]$（联合事件仅 $3$ 个/$4\\times10^5$ 样本）⟹ **分层独立性被排除**、'
 '桶内残余负依赖真实但量值未定（$0.04$–$0.5$）。**结论链（R1598–R1602）**：边数矩（核 $\\approx0$）✗、'
 '密度软混合（Jensen 恒正）✗、$e(R)$ 分层（跨桶恒正）✗ ⟹ $\\Phi_2$ 必须携带「给定 $e(R)$ 后 $R$-块'
 '**边的实际位置**（环路由）共享」的交互项——两个副本的巨分量在同一 $R$-边集上竞争环路由。'
 '统计底线的修正声明：R1601 的 $\\rho_{\\rm fixedpair}=0.174$ 为 $3$-事件读数（CI $[0.04,0.5]$），'
 '不得作为定量常数引用；引擎口径的 $\\rho_{\\rm center}=0.535$（$n{=}12$，全对平均）不受影响。'
 '下一动作：$\\ge2\\times10^6$ 样本重跑（预期联合 $\\sim15$–$40$ 事件）+ 按 $R$-块生成树数 $\\tau(G[R])$ 分桶。'
 '｜`no-go｜research/r1602a_phi2.py`、logs/r1602a_phi2.log')

i = find1(lambda l: l.startswith('**R1601（(A4) 固定对条件化诊断'), 'R1601 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1602 | $e(R)$-分层独立性否证（$\\rho_{\\rm model}\\approx3.2>1$ vs 实测 CI $[0.04,0.5]$）；'
 'R1601 的 $0.174$ 系 $3$-事件读数（已声明 CI）；负依赖载体收窄到「$R$-块边位置（环路由）共享交互」 | '
 '$\\ge2\\times10^6$ 样本重测；$\\tau(G[R])$ 分桶；$\\Phi_2$ 交互项构造 |')
i2 = find1(lambda l: l.startswith('| R1601 | 固定对诊断'), 'milestone R1601')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1601 | 见正文（固定对诊断）'), 'A.4 R1601 row')
lines[i3+1:i3+1] = ['| R1602 | 见正文（分层独立性否证 + CI 声明） | `no-go｜research/r1602a_phi2.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1602' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1602_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1601（(A4) 固定对诊断）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1602（e(R)-分层独立性否证 + CI 声明）**：`r1602a_phi2.py`（ρ_model≈3.2>1 vs 实测 0.174 的 95% CI [0.04,0.5]（联合仅 3 事件，已声明不得作定量常数）；载体收窄到 R-块边位置（环路由）共享交互；下一动作 = 2×10⁶ 样本 + τ(G[R]) 分桶）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
