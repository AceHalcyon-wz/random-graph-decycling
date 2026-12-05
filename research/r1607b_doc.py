# -*- coding: utf-8 -*-
# r1607b_doc.py : document R1607 (explicit F + strengthened convexity).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1607_' + ts + '.md')

E1 = ('**R1607（$F$ 的显式式 + 强化凸性；PROVED-显式 + sympy）** **显式式**：$F(x)=k\\,\\psi\\big(\\mu_0+\\tfrac{2x}{k}\\big)$，'
 '$\\mu_0=d\\alpha_1$（一条 $R$-stub 从 $T$ 改道 $S$ 使副本 $1$ 内部边数 $+1$，故 $\\mu$ 对 $x$ 仿射、斜率 $2/k$）。'
 '**强化凸性（强于 R1606 所需）**：$\\psi\'\'(\\lambda)=\\tfrac{\\lambda-1}{\\lambda^3}>0\\ \\forall\\lambda>1$'
 '（sympy 精确；注：本方脚本内注释曾误写 $(\\lambda^2{-}3)/\\lambda^4$，被 sympy 输出当场纠正——凸域是'
 '整个超临界域 $\\lambda>1$，无 $\\sqrt3$ 阈）⟹ $F\'\'(x)=\\tfrac{4}{k^2}\\psi\'\'>0$：**$F$ 在全部超临界工作点严格凸**'
 '（$\\mu_0=\\tfrac83,3.108,3.464,\\dots$ for $d{=}4..6$；鞍点涨落 $\\delta\\mu=O(1/\\sqrt n)$ 稳定在凸域内）。'
 '**合并 R1606+R1607**：对称化引理的全部前提（$F$ 凸、熵凹、$S\\leftrightarrow T$ 可交换）成立 ⟹ '
 '$\\Phi_2$ 的鞍点在对角线、单变量不等式 $\\inf_x[\\mathrm{Ent}(x)+2F(x)]\\ge2\\Phi_1$ 的二阶条件'
 '**无条件成立**（对一切 $d\\ge4$）。**(A4) 剩余**：$O(1)$ 项记账（鞍点处熵增益 vs 两副本率之和的'
 '显式常数不等式——即 R1599 预言的前因子裁决）+ 仿射-$\\mu$ 均场的一阶修正（$S$–$S$ 边的 $x$-依赖）。'
 '｜`PROVED-显式｜research/r1607a_F.py`')

i = find1(lambda l: l.startswith('**R1606（平衡分裂鞍点的对称化引理'), 'R1606 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1607 | $F(x)=k\\psi(\\mu_0+2x/k)$ 显式；$\\psi\'\'=(\\lambda{-}1)/\\lambda^3>0\\ \\forall\\lambda>1$（强化：全超临界域凸，'
 '无 $\\sqrt3$ 阈；脚本注释公式错误被 sympy 纠正）⟹ R1606 前提全成立、二阶条件无条件 | '
 '(A4) 剩 $O(1)$ 前因子记账 + $S$–$S$ 边一阶修正 |')
i2 = find1(lambda l: l.startswith('| R1606 | 平衡分裂鞍点对称化引理'), 'milestone R1606')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1606 | 见正文（对称化引理）'), 'A.4 R1606 row')
lines[i3+1:i3+1] = ['| R1607 | 见正文（F 显式 + 强化凸性） | `PROVED-显式｜research/r1607a_F.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1607' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1607_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1606（平衡分裂鞍点对称化引理）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1607（F 显式 + 强化凸性）**：`r1607a_F.py`（F(x)=kψ(μ₀+2x/k)；ψ″=(λ−1)/λ³>0 ∀λ>1 ⟹ F 全超临界域严格凸（无 √3 阈，脚本注释误式被 sympy 纠正）⟹ R1606 对称化引理前提全部无条件成立；(A4) 剩 O(1) 前因子记账 + S–S 边一阶修正）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
