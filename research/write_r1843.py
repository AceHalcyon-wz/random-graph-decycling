# -*- coding: utf-8 -*-
"""Append R1843-A (M1 gate + equivalence remark)."""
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
block = r'''**R1843-A（边加法单调性 (M1) 的扩门与等价改写；`COMPUTATIONAL`）**：对随机 $n\le6$、$m\le6$ 的图与随机增边 $g$（可接终端），在 $t\in\{1/2,1,2,4\}$ 上比对 $\Delta(G+g)$ 与 $\Delta(G)$：$2000$ 次**零违例**（扩充 R1772-A 的 $116$ 步）。**等价改写**：由 R1773-A 的增量式与 R1774-A 的收缩识别 $u_X=z_X(G/g)$，$(M1)$ 恰等价于
$$(H_2)(G,g)+t\,\Delta(G/g)\ \ge\ 0 .$$
故 $(H_2)\succeq0\Longrightarrow(M1)$，而 $(M1)$ **弱于** $(H_2)\succeq0$；又因 $\Delta(\text{森林})=0$ 且每图含生成森林，$(M1)\Longrightarrow\Delta(H)\ge0$（沿生成树）。**读法**：存在一条**不经 $(H_2)$ 逐点正性**的替代终点——只要证 $(M1)$（或其在每条增边上的定量吸收 $(H_2)(G,g)\ge-t\Delta(G/g)$）；这与 R1832-A 的 $\Xi$ 吸收（$2\Delta(H/h)\succeq-\Xi_{\rm cross}$）是同一「定量吸收」机制的两个面。**注意**：$(M1)$ 在本轮测到的全部实例上成立，但未证；若它普遍为真，则 Kahn $k=2$ 可由生成树平凡推出，这正是该路线值得优先尝试的理由。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1843.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1843 本轮差分**：$%d$ 行 / $%d$ B（相对 R1842 后基线 $3001$ 行 / $643\\,283$ B）；'
        '增量 $=$ §9.8 的 R1843-A（$(M1)$ 扩门与等价改写）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1843-A)** $(M1)$ 扩门 $2000/2000$；等价于 $(H_2)(G,g)+t\Delta(G/g)\ge0$（弱于 $(H_2)\succeq0$）；$(M1)\Rightarrow\Delta\ge0$ 沿生成树。""")
if 'R1843-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1843（$(M1)$ 扩门与等价）**：$2000/2000$；$(M1)\Longleftrightarrow(H_2)+t\Delta(G/g)\ge0$，弱于 $(H_2)\succeq0$，且 $(M1)\Rightarrow\Delta\ge0$。""")
if 'R1843（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1843-A**：$(M1)$（边加法单调性）扩门 $2000/2000$；由 R1773-A/R1774-A 得 $(M1)\\Longleftrightarrow(H_2)(G,g)+t\\Delta(G/g)\\ge0$，'
        '**弱于** $(H_2)\\succeq0$；$(M1)+\\Delta(\\text{森林})=0\\Rightarrow\\Delta\\ge0$ 沿生成树——一条不经 $(H_2)$ 逐点正性的替代终点。\n')
if 'R1843-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
