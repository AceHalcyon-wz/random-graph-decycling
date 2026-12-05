# -*- coding: utf-8 -*-
"""Append R1850-A (extended gate for R_p<=1, n<=9)."""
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
block = r'''**R1850-A（三事件不等式的扩门：$n\le9$，最大值恰 $1$；`COMPUTATIONAL`）**：随机 $n\in\{8,9\}$、$m\le11$、$t\in\{1/2,1,2,3,5\}$：$R_p=d^2Z/(abc)\le1$ 共 $1770$ 次求值**零违反**，且最大值**恰为 $1.0$**（在森林上取到，与 R1849-A 的树族取等一致）。合并 R1848-A/R1849-A 的门，三事件不等式的证伪窗口已达 $n\le9$、$m\le11$、$t\in\{1/2,1,2,3,5\}$ 共 $\approx18\,270$ 次零反例。**读法**：$R_p\le1$ 是**紧的**（上确界在树族达到），因此任何证明都必须给出「树为何最大」的精确机制；$R_p$ 的**非单调性**（D-301）排除了「沿生成树递减」这一最自然机制，故极值刻画需另找（候选：$R_p$ 关于「加边 + 抹去端点」的某种对称化不增）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1850.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1850 本轮差分**：$%d$ 行 / $%d$ B（相对 R1849 后基线 $3044$ 行 / $652\\,469$ B）；'
        '增量 $=$ §9.8 的 R1850-A（三事件不等式扩门）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1850-A)** 三事件不等式扩门：$n\le9$、$m\le11$、$t\in\{1/2,1,2,3,5\}$，$1770$ 次零违反、最大值恰 $1.0$；累计 $\approx18\,270$ 零反例。""")
if 'R1850-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1850（三事件不等式扩门）**：$n\le9$ 上 $1770$ 次零违反、$R_p$ 最大恰 $1.0$；累计 $\approx18\,270$ 零反例。""")
if 'R1850（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1850-A**：三事件不等式扩门 $n\\le9$、$m\\le11$、$t\\in\\{1/2,1,2,3,5\\}$：$1770$ 次零违反、最大值恰 $1.0$；累计 $\\approx18\\,270$ 零反例。\n')
if 'R1850-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
