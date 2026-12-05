# -*- coding: utf-8 -*-
"""Append R1844-A (M1 for pendant additions)."""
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
block = r'''**R1844-A（$(M1)$ 的悬边情形：精确因子 $(1+t)^2$；`PROVED`-一行）**：设 $g=(x,y)$ 的端点 $x$ **为新顶点**（不在 $H$ 中，$x\notin\{u,v,w\}$）。则每个森林 $F\subseteq E(H)$ 都 $g$-可加，且 $F+g$ 在 $\{u,v,w\}$ 上的连通型与 $F$ **完全相同**（$x$ 非终端、且只与 $y$ 相连）。故五型计数**逐型**满足 $n_\tau(H+g)=(1+t)\,n_\tau(H)$，于是
$$\Delta(H+g)=(1+t)^2\,\Delta(H)\ \ge\ \Delta(H)\qquad(t\ge0),$$
$(M1)$ 在此情形**取等因子精确成立**。**意义**：（i）给出 $(M1)$ 的首个**无条证明**切片，且与 R1839-A 的块因子化自洽（悬点塔是"rest"块，$Z=(1+t)^k$）；（ii）它把 $(M1)$ 的残余精确压到「$g$ 的两端均已在 $H$ 中」的增边——即 $\Delta$ 对**真正新增的环**的单调性，这是 $(M1)$ 与 Kahn 同等困难的精确位置。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1844.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1844 本轮差分**：$%d$ 行 / $%d$ B（相对 R1843 后基线 $3007$ 行 / $644\\,579$ B）；'
        '增量 $=$ §9.8 的 R1844-A（$(M1)$ 悬边情形）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1844-A)** $(M1)$ 悬边情形精确：$\Delta(H+g)=(1+t)^2\Delta(H)$（型不变）⟹ $(M1)$ 残余 $=$「$g$ 两端已在 $H$ 中」的增边。""")
if 'R1844-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1844（$(M1)$ 悬边情形）**：悬边增边 $\Delta(H+g)=(1+t)^2\Delta(H)$；$(M1)$ 残余 $=$ 两端已在图中的增边。""")
if 'R1844（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1844-A**：$(M1)$ 悬边情形精确成立 $\\Delta(H+g)=(1+t)^2\\Delta(H)$（型不变）⟹ $(M1)$ 残余精确压到「$g$ 两端均已在 $H$ 中」的增边（$=$ 真新增环）。\n')
if 'R1844-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
