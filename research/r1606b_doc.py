# -*- coding: utf-8 -*-
# r1606b_doc.py : document R1606 (balanced-split saddle symmetrization lemma).
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1606_' + ts + '.md')

E1 = ('**R1606（平衡分裂鞍点的对称化引理；PROVED-骨架 + 二次族门 $200/200$）** 设 $\\Phi_2=\\inf_\\gamma'
 '\\big[\\mathrm{Ent}(\\gamma)+F(\\gamma_S)+F(\\gamma_T)\\big]$，$F$ = 单副本率对「己向流入 stub 质量」的'
 '依赖。**命题**：若 (i) $S\\leftrightarrow T$ 块可交换（$|S|{=}|T|{=}k{-}r$、同预算——CM 内自动成立）；'
 '(ii) $F$ 凸（LDP 率的凸性）；则下确界在**对角线 $\\gamma_S{=}\\gamma_T$（平衡分裂）上取得**。'
 '证明三行：$F(a)+F(b)\\ge2F(\\tfrac{a+b}2)$（凸性）；$\\mathrm{Ent}(\\gamma)\\le\\mathrm{Ent}(\\mathrm{sym}\\,\\gamma)$'
 '（熵在平衡分配处最大）；两式相加 ⟹ 任意 $(\\gamma_S,\\gamma_T)$ 的目标值 $\\ge$ 其对称化版本 ⟹ 下确界'
 '可取在对角线。∎ 与 R1605 的 $4/4$ 联合事件落在 $n_{RS}{=}n_{RT}$ 一致。**推论（(A4) 收官条件的'
 '简化形态）**：二阶矩不等式化为**单变量不等式** $\\inf_{x}\\big[\\mathrm{Ent}(x,\\tfrac{1-2x}{1})+2F(x)\\big]\\ge2\\Phi_1$ '
 '——仅需 $F$ 的显式式（$\\psi$-率的重路由版：$\\mu(x)=\\tfrac{2(e_{RR}+x\\, dr+e_{SS})}{k}$ 型）与'
 '其凸性的纸面确认。门：二次族（$F=s(x{-}m)^2$、熵凹替代）$200$ 参数实例全部非对角临界点'
 '不敌对角线最优点（`research/r1606a_saddle.py`，PASS）。**诚实项**：$F$ 的凸性对真实 $\\psi$-重路由'
 '率为数值事实（ψ 本身凸已证 R1070 系；重路由组合的凸性未纸面）。'
 '｜`PROVED-骨架｜research/r1606a_saddle.py`')

i = find1(lambda l: l.startswith('**R1605（$\\gamma$-分裂分层模型'), 'R1605 entry')
lines[i+1:i+1] = ['', E1]

ROW = ('| R1606 | 平衡分裂鞍点对称化引理（$F$ 凸 + 熵凹 + 可交换 ⟹ 下确界在对角线；二次族门 $200/200$）⟹ '
 '(A4) 化为单变量不等式 $\\inf_x[\\mathrm{Ent}+2F(x)]\\ge2\\Phi_1$ | $F$（$\\psi$-重路由率）的凸性未纸面；'
 '$F$ 显式式待写 |')
i2 = find1(lambda l: l.startswith('| R1605 | $\\gamma$-分裂分层'), 'milestone R1605')
lines[i2+1:i2+1] = [ROW]

i3 = find1(lambda l: l.startswith('| R1605 | 见正文（γ-分裂分层 + 鞍点判据）'), 'A.4 R1605 row')
lines[i3+1:i3+1] = ['| R1606 | 见正文（对称化引理） | `PROVED-骨架｜research/r1606a_saddle.py` |']

io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
bad = [l for l in lines if 'R1606' in l and l.count('$') % 2]
print('parity bad:', len(bad))

P2 = 'research/README.md'
lines2 = io.open(P2, 'r', encoding='utf-8', newline='').read().split('\n')
shutil.copy2(P2, 'logs/backups/research_README.md_pre_r1606_' + ts + '.md')
h = [i for i, l in enumerate(lines2) if l.startswith('**R1605（γ-分裂分层）**')]
assert len(h) == 1
lines2[h[0]+1:h[0]+1] = ["",
 '**R1606（平衡分裂鞍点对称化引理）**：`r1606a_saddle.py`（F 凸 + 熵凹 + S↔T 可交换 ⟹ Φ₂ 下确界在对角线 γ_S=γ_T；二次族门 200/200 PASS ⟹ (A4) 化为单变量不等式 inf_x[Ent+2F(x)] ≥ 2Φ₁；诚实项 = F（ψ-重路由率）的凸性未纸面）。']
io.open(P2, 'w', encoding='utf-8', newline='').write('\n'.join(lines2))
print('README ok')
