# -*- coding: utf-8 -*-
# r1601c_doc.py : document R1601 (mid-overlap strong suppression + carrier
# identification) into main doc + README.
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1601_' + ts + '.md')

E1 = ('**R1601（(A4) 固定对条件化诊断：$R$-块密度即负依赖主载体；`COMPUTATIONALLY_VERIFIED`）** '
 '修正口径（$|A_2|{=}8$ 顶点数 bug 与 pf 判据 $e\\le v$，$400{,}000$ 样本 $\\times$ $500$ swaps/测量）。'
 '固定对 $n{=}12,d{=}4,k{=}8,r{=}5$：$P_1=0.304\\%$、$P_2=1.42\\%$、$P_{\\rm joint}=7.5\\times10^{-6}$ ⟹ '
 '$\\rho_{\\rm fixedpair}=0.174$、$P[A_2|A_1]=0.25\\%\\ll P_2=1.42\\%$（**强条件负依赖**）。'
 '**按 $e(R)$ 分桶**：$eR\\le2$ 桶内 $\\rho_{\\rm bucket}=0.17$–$0.35$（**桶内仍强抑制**——抑制不是密度分层的伪象）；'
 '$eR\\ge3$ 桶联合事件为 $0$（$0/59{,}478$、$0/330{,}321$）——**双 pf 事件几乎只在 $R$-块稀疏（$eR\\le2$）时发生**。'
 '结合 R1598（边数协方差 $\\approx0$）与 R1600（密度混合恒正）：判决 = 负依赖载体为「**$R$-块自身的环结构约束**」'
 '——$A_1$ pf 大幅压低 $e(R)$ 的容许上界（$R$ 上任一二环同时杀死两事件），且给定 $eR\\le2$ 后残余抑制 $0.17$–$0.35$ '
 '来自 $R$–$T$/$R$–$S$ 附着的环型约束。**对 (A4) 的含义**：二副本率函数的正确分解变量是 $e(R)$（而非 $N_{RR}$ 的'
 '软混合）——$\\Phi_2$ 的变分下确界应在 $e(R)$ 受限区域取值，这天然给出「翼区率占优 + 中区 $O(1)$」结构。'
 '首版脚本报废记录：$|A_2|=9$ bug 与 $e\\le v+1$ 判据致 $\\mathrm{pf}_2\\equiv0$（logs/r1601a）。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1601b_cond2.py`、logs/r1601b_cond2.log')

i = find1(lambda l: l.startswith('**R1600（(A4) 共享密度混合 ansatz 否证'), 'R1600 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1601 | 固定对诊断：$\\rho_{\\rm fixedpair}=0.174$、$P[A_2|A_1]=0.25\\%\\ll1.42\\%$；'
 '按 $e(R)$ 分桶后桶内仍 $0.17$–$0.35$ ⟹ 负依赖载体 = $R$-块环结构约束（$eR\\ge3$ 桶联合 $\\equiv0$）；'
 '(A4) 分解变量应取 $e(R)$ | $\\Phi_2$ 变分式未按 $e(R)$ 重写；单 $(n,r)$ 点、$d4$ |')
i2 = find1(lambda l: l.startswith('| R1600 | 共享密度混合 ansatz 否证'), 'milestone R1600')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1600 | 见正文（混合 ansatz 否证）'), 'A.4 R1600 row')
lines[i3+1:i3+1] = ['| R1601 | 见正文（固定对诊断） | `COMPUTATIONALLY_VERIFIED｜research/r1601b_cond2.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1601' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1601_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1600（(A4) 混合 ansatz 否证）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1601（(A4) 固定对诊断）**：`r1601b_cond2.py`（修正 |A₂| 与 pf 判据双 bug 后：ρ_fixedpair=0.174、P[A₂|A₁]=0.25%≪1.42%；e(R) 分桶桶内仍 0.17–0.35、eR≥3 桶联合≡0 ⟹ 负依赖载体 = R-块环结构约束，(A4) 分解变量应取 e(R)；首版 bug 记录 logs/r1601a）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
