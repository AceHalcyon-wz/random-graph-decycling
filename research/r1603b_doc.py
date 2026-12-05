# -*- coding: utf-8 -*-
# r1603b_doc.py : document R1603 (2e6-sample diagnostic, pinned CI,
# fingerprint bucketing, deep suppression verdict).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1603_' + ts + '.md')

E1 = ('**R1603（$2\\times10^6$ 样本固定对诊断：$\\rho$ 真值区间钉死 + 指纹分桶；`COMPUTATIONALLY_VERIFIED`）** '
 '同口径重跑（$n{=}12,d{=}4,k{=}8,r{=}5$，$2\\times10^6$ 样本 $\\times$ $300$ swaps）：$11$ 个联合事件 ⟹ '
 '$\\rho=0.133$，$95\\%$ Poisson CI $=[0.066,0.237]$（**钉死**：R1601 的 $0.174$ 被确证于区间内、且排除 $\\rho\\ge0.24$）；'
 '$P[A_2|A_1]=0.19\\%\\ll P_2=1.42\\%$。**按 $(e(R),c(R))$ 指纹分桶**（边位置粗指纹）：每个非零桶的桶内 $\\rho_b=0.05$–$0.11$ '
 '（$(1,4):0.094$、$(2,3):0.056$、$(3,2):0.050$、$(4,1):0.114$），$eR\\ge5$ 或 $(5,2),(6,\\cdot),(7,1)$ 桶联合恒 $0$ ⟹ '
 '**桶内抑制（$\\sim0.05$–$0.11$）比总体（$0.133$）更深**——分层只回收了部分正相关、残余交互仍强。'
 '与引擎口径（全对平均 $\\rho_{\\rm center}=0.535$@$n{=}12$）的差距 = 固定对特异性（个别 $(A_1,A_2)$ 对的 $\\rho$ 可以'
 '低至 $0.13$，平均被高 $\\rho$ 对抬高）。**对 $\\Phi_2$ 的最终形态约束（R1598–R1603 六连判）**：任何「给定标量特征'
 '（$e(R)$、$c(R)$、$(eR,cR)$ 指纹）条件独立」的模型都不够——交互在指纹残余自由度上（$R$-块具体边位置决定两副本'
 '巨分量的环路由）。**(A4) 下一动作不变**：$\\Phi_2$ 的交互项 = 共享 $R$-边集上两个生成结构（$A_1$-巨分量与 $A_2$-巨分量）'
 '的环路由不相容度——精确引擎上直接测「$R$-边集相同 ⟹ 联合概率」的条件分布。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1603a_big.py`、logs/r1603a_big.log')

i = find1(lambda l: l.startswith('**R1602（$e(R)$-分层独立性模型否证'), 'R1602 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1603 | $2\\times10^6$ 样本：$\\rho=0.133$ CI $[0.066,0.237]$（钉死）；$(eR,cR)$ 指纹桶内 $\\rho_b=0.05$–$0.11$ '
 '（比总体更深）⟹ 六连判收官：交互在指纹残余自由度（$R$-边位置的环路由） | $\\Phi_2$ 交互项构造；'
 '固定对特异性 vs 全对平均的分解 |')
i2 = find1(lambda l: l.startswith('| R1602 | $e(R)$-分层独立性否证'), 'milestone R1602')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1602 | 见正文（分层独立性否证 + CI 声明）'), 'A.4 R1602 row')
lines[i3+1:i3+1] = ['| R1603 | 见正文（2e6 诊断 + 指纹分桶） | `COMPUTATIONALLY_VERIFIED｜research/r1603a_big.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1603' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1603_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1602（e(R)-分层独立性否证 + CI 声明）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1603（2×10⁶ 固定对诊断）**：`r1603a_big.py`（11 联合事件，ρ=0.133 CI [0.066,0.237] 钉死；(eR,cR) 指纹桶内 ρ_b=0.05–0.11 比总体更深 ⟹ 交互在指纹残余自由度（R-边位置环路由）；六连判 R1598–R1603 收官）。落盘见 logs/r1603a_big.log。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
