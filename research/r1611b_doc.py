# -*- coding: utf-8 -*-
# r1611b_doc.py : document R1611 (inclusion-exclusion insufficient; correct
# conditional-excess decomposition identified).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1611_' + ts + '.md')

E1 = ('**R1611（容斥修正不足 + 正确分解识别：条件超额率；no-go + 结构定位）** '
 '容斥版 $\\Phi_2^{\\rm inex}=\\min_t[2k\\psi(\\mu_1(t))-r\\psi(\\mu_R)-\\mathrm{Ent}(t)]$ 评估'
 '（$n=24..3072$）：$\\log\\rho_{\\rm rate}/n\\to-1.688$——与 R1610 未修正版（$-1.70$）几乎不变，'
 '**容斥修子 $r\\psi(\\mu_R)$ 远小于缺口**，双重计费假说**被否证**（差距另有来源）。'
 '**正确分解（本条识别）**：联合事件 $\\ne$ 两个整集率之和——两副本**精确共享** $R$-部结构，'
 '正确的率分解是 $\\Phi_2=\\underbrace{\\mathrm{rate}(R\\ \\text{双嵌入友好})}_{\\Theta(r)}'
 '+\\underbrace{\\mathrm{rate}(S\\text{-附着超额}\\mid R)+\\mathrm{rate}(T\\text{-附着超额}\\mid R)}_{\\text{条件超额}}$，'
 '其中条件超额在鞍点为 $O(\\sqrt n)/O(1)$ 级（附着近乎无环）——**这自然给出 $\\rho=\\Theta(1)$**'
 '（与引擎一致），而整集 $\\psi$-率的非线性把共享 $R$ 的率重复计入了两个 $k\\psi$ 中'
 '（容斥只减掉 $r\\psi(\\mu_R)$ 一次、量级不足）。**教训（并入 D-272）**：联合率的正确对象是'
 '「共享结构率 $+$ 条件超额率」，整集率的容斥组合**原理上不适配**精确共享事件。'
 '**(A4) 状态**：率级模型须重建为条件超额形式（下一动作：在精确引擎上直接测'
 '$\\mathrm{rate}(S\\text{-附着超额}\\mid R\\text{-固定})$ 的剖面）。'
 '｜`COMPUTATIONALLY_VERIFIED｜research/r1611a_inex.py`')

i = find1(lambda l: l.startswith('**R1610（正确对象评估：核模型对共享 $R$-块率双重计费'), 'R1610 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1611 | 容斥版评估：$\\log\\rho/n\\to-1.688$（与未修正几乎同）⟹ 双重计费假说否证；'
 '正确分解 = 共享结构率 $+$ 两侧条件超额率（自然给 $\\rho=\\Theta(1)$）；整集 $\\psi$-率组合原理上不适配 | '
 '条件超额率剖面的引擎测量；$\\Phi_2$ 重建 |')
i2 = find1(lambda l: l.startswith('| R1610 | 正确对象数值评估'), 'milestone R1610')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1610 | 见正文（双重计费识别 + 容斥修正结构）'), 'A.4 R1610 row')
lines[i3+1:i3+1] = ['| R1611 | 见正文（容斥不足 + 条件超额分解） | `COMPUTATIONALLY_VERIFIED｜research/r1611a_inex.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1611' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1611_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1610（正确对象评估 + 双重计费识别）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1611（容斥不足 + 条件超额分解识别）**：`r1611a_inex.py`（容斥版 logρ/n→−1.688 与未修正同 ⟹ 双重计费假说否证；正确分解 = 共享结构率 + 两侧条件超额率（O(√n)/O(1) 级，自然给 ρ=Θ(1)）；整集 ψ-率组合原理上不适配精确共享事件；下动作 = 引擎测条件超额率剖面）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
