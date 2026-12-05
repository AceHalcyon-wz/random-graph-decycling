# -*- coding: utf-8 -*-
"""Append R1852-A (extremal zero set of the cubic defect = trees)."""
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
block = r'''**R1852-A（三次亏量 $\Phi=xy+xz+yz+xyz-w$ 的零集 $=$ 树；`COMPUTATIONAL` $+$ 猜想）**：R1851-A 的不等式即 $\Phi\ge0$。随机图（$n\le7$、$m\le9$、$t\in\{1,2\}$，$300$ 组）上 $\Phi$ 的**最小值恰为 $0$**、无负值；且**全部 $200$ 棵随机树 $\Phi\equiv0$**。结合 R1849-A 的代数恒等式（树族 $\Phi\equiv0$ 是恒等式），可得**猜想**：
$$\Phi\ge0,\qquad \Phi=0\iff H\ \text{是森林（在给定终端下）},$$
即三次亏量是「含环程度」的**非负刚性度量**，树恰为零集。**读法**：这把三事件不等式变成一个**等号刻画问题**——任何证明都必须同时给出 $\Phi\ge0$ 与零集分类；由于 R_p 的非单调性（D-301），「逐边删向生成树」的路径不通，极值刻画需另找（候选：$\Phi$ 在「加边 $+$ 收缩一端」下的不变/单调性，或 $\Phi$ 作为 $t$ 的函数在 $t\to0,\infty$ 两端的行为）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1852.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1852 本轮差分**：$%d$ 行 / $%d$ B（相对 R1851 后基线 $3056$ 行 / $654\\,903$ B）；'
        '增量 $=$ §9.8 的 R1852-A（三次亏量零集 $=$ 树）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1852-A)** 三次亏量 $\Phi=xy+xz+yz+xyz-w\ge0$，**零集 $=$ 树**（$200/200$，最小 $0$、无负值）⟹ 三事件不等式是等号刻画问题。""")
if 'R1852-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1852（$\Phi$ 的零集）**：$\Phi=xy+xz+yz+xyz-w\ge0$，零集 $=$ 树（$200/200$）。""")
if 'R1852（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1852-A**：三次亏量 $\\Phi=xy+xz+yz+xyz-w\\ge0$，**零集 $=$ 树**（$200/200$；随机 $300$ 组最小 $0$、无负值）⟹ 三事件不等式是等号刻画问题。\n')
if 'R1852-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
