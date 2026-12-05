# -*- coding: utf-8 -*-
"""Append R1833-A (leaf-edge case of Lemma C) + memory."""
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
block = r'''**R1833-A（Lemma C 的叶边情形：$\Xi(h)=2\Delta(H-h)$；`PROVED`-一行）**：若 $h=xy$ 且 $\deg_H(x)=1$（$h$ 为叶边，且不连接两个终端），则 $H/h\cong H-x$ 且 $H-h=H-x$，故 $h$-可加森林族 $\Omega_0$ 恰为 $H-h$ 的**全部**森林，$\Xi(h)=2\big(X_1X_2-AY\big)(H-h)=2\Delta(H-h)\succeq0$（归纳假设）。**推论**：主归纳中若 $H$ 含叶边（非终端–终端），该步**免费**；Lemma C 只需在 **$\delta(H)\ge2$**（无叶边）的图上证明。这与 R1824-A 的 ER 结构吻合：ER 2-核的最小度 $\ge2$，故 P1a 的应用域正落在仍需 Lemma C 的一侧。**注**：叶边含终端时同样成立（该终端与叶点合并为像终端，$\Omega_0$ 仍为全部森林）。脚本同 R1832-A（临时校验）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1833.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1833 本轮差分**：$%d$ 行 / $%d$ B（相对 R1832 后基线 $2945$ 行 / $630\\,872$ B）；'
        '增量 $=$ §9.8 的 R1833-A（Lemma C 的叶边情形）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1833-A)** Lemma C 的叶边情形免费：$\deg_H(x)=1\Rightarrow\Xi(h)=2\Delta(H-h)\succeq0$；故缺口只剩 $\delta(H)\ge2$（含 ER 2-核）。""")
if 'R1833-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1833（Lemma C 的叶边情形）**：叶边 $h$ 给 $\Xi(h)=2\Delta(H-h)\succeq0$；缺口缩到 $\delta\ge2$。""")
if 'R1833（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1832/R1833 弧（Kahn $k=2$ 的归纳骨架）**：型递推 $f(H)=f(H-h)+tf(H/h)$（五型，门 $522/522$）$+$ 极化 '
        '$Q(v^\\prime+tv^{\\prime\\prime})=Q(v^\\prime)+t\\Xi(h)+t^2Q(v^{\\prime\\prime})$ $+$ 基例 $\\Delta=mt(1+mt)$（符号）；'
        '唯一缺口 **Lemma C** $\\Xi(h)\\succeq0$（$760$ 多项式 $+$ $6639$ 整数门零违例）；**R1833-A** 叶边情形免费（$\\Xi=2\\Delta(H-h)$），缺口缩到 $\\delta\\ge2$。\n')
if 'R1832/R1833' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
