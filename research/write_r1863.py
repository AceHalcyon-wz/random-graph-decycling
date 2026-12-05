# -*- coding: utf-8 -*-
"""Append R1863-A: normalisation erratum + block form + factorisation data for (BL)."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1

b = r'''**R1863-A（$(BL)$ 的归一化勘误、分块形式与因式数据；`COMPUTATIONAL`）**：**勘误**：R1861-A 里写出的
$$\Delta(G+g)-\Delta(G)=2t\,\mathrm{polar}_Q(c(G),c(G/g))+t^2\Delta(G/g)$$
中，其「$\mathrm{polar}_Q$」按同段给出的乘积式展开后**等于双线性形式的 $2$ 倍**，故正确的常量是 $t$ 而非 $2t$；以同段的乘积式为准，简记为
$$\Delta(G+g)-\Delta(G)=t\,\Phi+t^2\Delta(G/g),\qquad \Phi:=P_{BB}+P_{E}+P_{AE}-N_{AD},$$
其中（小写为 $G/g$ 的五型计数）
$$P_{BB}=Bb'+bB',\quad P_E=Be+bE+B'e+b'E+2Ee,\quad P_{AE}=Ae+aE,\quad N_{AD}=Ad+aD .$$
$(BL)$ 即 $\Phi\succeq_{\rm coeff}0$。**分块读法**：唯一负部是 $N_{AD}=A\,d+a\,D$（$A$–$D$ 交叉）；$E$ 块含**放大项** $2Ee$（来自 $E^2$ 的二阶交叉），这是三块中唯一带系数 $2$ 的项——$(BL)$ 的机制是「$E$ 块的二阶放大 $+$ 两个线性块」吞掉 $A$–$D$ 交叉。**工作例（$C_5$，终端 $0,1,2$，$g=(0,2)$）**：$c(G)=(1+3t+3t^2,\ t+3t^2+3t^3,\ t+3t^2+3t^3,\ t^3,\ t^2+3t^3+5t^4)$；$c(G/g)=(0,0,0,\ 1+3t+3t^2,\ 2t+6t^2+6t^3)$——**收缩图的 $A,B,B'$ 全为 $0$**；于是 $P_{BB}=0$、$P_E=(2B+2E)e$、$P_{AE}=Ae$、$N_{AD}=Ad$，且 $e=A$、$d=2te$、$B=te$，得
$$\Phi=e^2+2Ee=(1+3t+3t^2)\big(1+3t+3t^2+2t^3\big)=1+6t+15t^2+20t^3+15t^4+6t^5,$$
与直接计算的 $\Delta(C_5+g)-\Delta(C_5)-t^2\Delta(C_5/(0,2))=t\Phi$ 逐项相符。
**因式数据（$120$ 随机 $+$ 具名，$n\le6$）**：$\Phi$ **不是**平方/SoS 形态；常见形态为 $t^{\alpha}(1+t)^{\beta}\cdot$（不可约小多项式），样本：$2t^3(1+t)^4$；$t^2(1+t)^3(56t^3+61t^2+24t+3)$；$2t^3(1+t)^3$；$t^2(1+t)^3(4t+3)$；$t^2(1+t)(2t+1)(2t^2+2t+1)$（$C_5$，$g=(0,3)$）。**$\Phi$ 可以恒为 $0$**：$C_5$ 的 $g=(1,3)$（一端终端、一端非终端）与若干随机例给出 $\Phi=0$——即 $(BL)$ 在非终端对边上也可能**取等**，故它同样是**紧**不等式，任何证明必须在这些例上精确。
**门**：`r1863_bl_structure.py`（分块恒等式与 $\Phi$ 因式；另含 $(BL)$ 在 $C_5$、$C_5+$弦、$K_4$、$K_{3,3}$ 上的逐项值）。

'''

s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1863.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1863 本轮差分**：$%d$ 行 / $%d$ B（相对 R1862 后基线 $3150$ 行 / $678\\,372$ B）；'
        '增量 $=$ §9.8 的 R1863-A（$(BL)$ 的归一化勘误 $+$ 分块形式 $+$ 因式与零例）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1863-A)** $(BL)$ 归一化勘误：$\Delta(G+g)-\Delta(G)=t\Phi+t^2\Delta(G/g)$（R1861-A 的 $2t$ 是双线性约定，已归一并勘误）；$\Phi=P_{BB}+P_E+P_{AE}-N_{AD}$，唯一负部 $A d+aD$，$E$ 块含唯一放大项 $2Ee$；$\Phi$ 非平方形态（样本因式列出）且**可为 $0$**（$C_5$ 的 $g=(1,3)$），故 $(BL)$ 是紧不等式。""")
if 'R1863-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1863（$(BL)$ 结构）**：`r1863_bl_structure.py`（分块恒等式、$\Phi$ 因式、$\Phi=0$ 例）。"""
if 'R1863（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1863-A**：$(BL)$ 勘误（常量 $t$ 非 $2t$）；$\\Phi=P_{BB}+P_E+P_{AE}-N_{AD}$，唯一负部 $Ad+aD$、$E$ 块放大项 $2Ee$；$\\Phi$ 非平方形态但**可为 $0$**（$C_5$ 的 $g=(1,3)$）⟹ $(BL)$ 是紧不等式。\n')
if 'R1863-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
