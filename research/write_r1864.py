# -*- coding: utf-8 -*-
"""Append R1864-A: exact split of Phi + D-305 (BL2 false) + synthesis of the absorption mechanism."""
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

b = r'''**R1864-A（$\Phi$ 的精确拆分与 D-305：$(BL)$ 的唯一机制是「定量吸收」；`PROVED`-恒等式 $+$ 否证）**：记 $c=c(H)$、$c'=c(H/g)$、$\delta=c-c'$，$\mathrm{polar}$ 为 R1863-A 的乘积式（等于双线性形式的 $2$ 倍）。则**一行恒等式**
$$\Phi=\mathrm{polar}(c,c')=2\,\Delta(H/g)+\mathrm{polar}(\delta,c'),$$
（因为 $\mathrm{polar}(c',c')=2Q(c')=2\Delta(H/g)$，再把 $c=c'+\delta$ 展开）。故
$$(BL)\iff \mathrm{polar}(\delta,c')\ \succeq\ -2\,\Delta(H/g),$$
即 $(BL)$ **不是**一条独立的单图不等式，而是与 R1832-A 的 $\Xi$ 吸收、R1843-A 的 $(H_2)(G,g)\ge-t\Delta(G/g)$ **同型**的两图**定量吸收**：负部是双线性的 $\mathrm{polar}(\delta,c')$，预算由较小图的 $\Delta$ 支付。
**D-305（两条否证）**：(a) 「$\delta\succeq0$」（即「收缩图的五型计数被原图逐型支配」）**假**：随机 $233$ 例中仅 $18$ 例成立；$c'-c$ 有正有负，例如 $4$ 点例中 $A(G/g)>A(G)$（收缩可**增加**「三终端分离」的森林）。(b) 由此推出的强形式 $(BL2)$：$\mathrm{polar}(\delta,c')\succeq0$ **假**，$117/233$ 违例（最小例：$n=5$、边集 $(2,3),(3,4),(0,1),(0,4),(0,2),(2,4),(0,3),(1,3),(1,2)$、$g=(1,4)$、终端 $(0,3,4)$，$\mathrm{polar}(\delta,c')=-t-8t^2+4t^3+139t^4+300t^5$，负壳在 $t,t^2$）。故「先证 $\delta\succeq0$ 再逐项配对」的路线**判死**，$(BL)$ 必须用完整预算 $2\Delta(H/g)$。
**综合（四条路线同一机制）**：至此 Kahn $k=2$ 的四条等价/充分路线各自归结到同一种「两图定量吸收」，且负部都是**双线性或单负项**：
(i) 直接系数级 Kahn $\iff\Delta\succeq0$，负部 $AD$（R1831-A 形式）；
(ii) 三事件 $/N\succeq0$，负部 $AD^2$（R1854-A），且**严格强于**目标（R1857-B 的 $N=(D+E)\Delta-ZE^2$，树上取等）；
(iii) Lemma C $/\,\Xi$，负部 $\Xi_{\rm cross}$（R1832-A/R1834-A）；
(iv) $(BL)$，负部 $\mathrm{polar}(\delta,c')$（R1861-A $+$ 本轮）。
四条路线的**正部**都含 $B,B',E$ 的乘积与 $E^2$ 的二阶放大项（R1863-A 的 $2Ee$），负部都只与 $A$ 和「$D$ 型」有关——这解释了为何过去一个月里换靶不换困难：**真正的障碍是「$A$–$D$ 交叉项的预算从何而来」，而不是选哪条等价形式**。
**门**：`r1864_bl2.py`（恒等式 $\Phi=2\Delta(H/g)+\mathrm{polar}(\delta,c')$；$\delta\succeq0$ $18/233$；$(BL2)$ 违例 $117/233$，最小反例已列）。

'''

s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1864.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1864 本轮差分**：$%d$ 行 / $%d$ B（相对 R1863 后基线 $3164$ 行 / $680\\,737$ B）；'
        '增量 $=$ §9.8 的 R1864-A（$\Phi$ 精确拆分 $+$ D-305 $+$ 四路线同机制综合）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1864-A)** $\Phi=2\Delta(H/g)+\mathrm{polar}(c-c',c')$（`PROVED`）⟹ $(BL)$ 是两图定量吸收 $\mathrm{polar}(\delta,c')\succeq-2\Delta(H/g)$。**D-305**：$\delta\succeq0$ 假（$18/233$）、强形式 $(BL2)$ 假（$117/233$）。四路线（Kahn/三事件/Lemma C/$(BL)$）同机制：正部含 $E^2$ 二阶放大，负部只涉 $A$ 与 $D$。""")
if 'R1864-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1864（$\Phi$ 拆分与 D-305）**：`r1864_bl2.py`（$\Phi=2\Delta(H/g)+\mathrm{polar}(\delta,c')$；$\delta\succeq0$ $18/233$；$(BL2)$ $117/233$ 违例）。"""
if 'R1864（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1864-A / D-305**：$\\Phi=2\\Delta(H/g)+\\mathrm{polar}(c-c\',c\')$（`PROVED`）⟹ $(BL)$ 与 $\\Xi$ 吸收、$(H_2)$ 同型的两图定量吸收；$\\delta\\succeq0$ 假（$18/233$）、$(BL2)$ 假（$117/233$）。四路线同机制（正部 $E^2$ 放大、负部 $A$–$D$）。\n')
if 'R1864-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
