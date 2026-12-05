# -*- coding: utf-8 -*-
"""Append R1847-A (Xi on tree+chord: 50/50 nonneg, square form 22/50)."""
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
block = r'''**R1847-A（树 $+$ 弦的增量项 $\Xi$：非负 $50/50$，但平方形态仅 $22/50$）**：随机树 $T$（$n\le8$）$+$ 随机弦 $g$，随机三元组。由 R1832-A 的型递推与 R1846-A 的两个平方闭式，$\Delta(T+g)=\Delta(T)+t\,\Xi(g)+t^2\Delta(T/g)$（两端均为精确平方），故 $\Delta(T+g)\succeq0$ **当且仅当** $\Xi(g)\succeq0$。实测：$\Xi(g)$ 系数级非负 **$50/50$**；但「$t^p(1+t)^qS^2$」平方形态只 **$22/50$** ⟹ **$\Xi$ 的证明不能走平方路**（与 R1845-A 的 $29/40$、R1766-A 的边界一致）。**读法**：树 $+$ 弦的 $\Delta$ 是「三平方之和」（$\Delta(T)$、$t\Xi$、$t^2\Delta(T/g)$），前两项与第三项都正；因此**单圈层的 $(M1)$ 等价于 $\Xi(g)\succeq0$**——这是「真新增环」的最小情形，也是 $(M1)$ 的第一个未证点。**下轮**：对 $g$ 为中位点臂上的弦等三类位置分别写出 $\Xi(g)$ 的显式式（用 $r=t/(1+t)$ 与臂长 $\alpha,\beta,\gamma$、弦长 $d$）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1847.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1847 本轮差分**：$%d$ 行 / $%d$ B（相对 R1846 后基线 $3027$ 行 / $648\\,957$ B）；'
        '增量 $=$ §9.8 的 R1847-A（树 $+$ 弦的 $\Xi$ 判决）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1847-A)** 树 $+$ 弦：$\Delta(T+g)=\Delta(T)+t\Xi+t^2\Delta(T/g)$（三平方和），$\Xi\succeq0$ $50/50$ 但平方形态仅 $22/50$ ⟹ 单圈层 $(M1)$ $\Longleftrightarrow$ $\Xi(g)\succeq0$（首个未证点）。""")
if 'R1847-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1847（树 $+$ 弦的 $\Xi$）**：三平方和；$\Xi\succeq0$ $50/50$，平方形态 $22/50$。""")
if 'R1847（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1847-A**：树 $+$ 弦：$\\Delta(T+g)=\\Delta(T)+t\\Xi+t^2\\Delta(T/g)$（三平方和，两端由 R1846-A）；$\\Xi\\succeq0$ $50/50$ 但平方形态仅 $22/50$ ⟹ 单圈层 $(M1)$ $\\Longleftrightarrow$ $\\Xi(g)\\succeq0$。\n')
if 'R1847-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
