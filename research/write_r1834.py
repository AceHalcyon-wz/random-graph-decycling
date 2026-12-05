# -*- coding: utf-8 -*-
"""Append R1834-A (sub-family decomposition of Xi; D-299) + memory."""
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
block = r'''**R1834-A（$\Xi(h)$ 的子族分解：交叉部可负；D-299）**：记 $\Omega_0=\{F\in\Omega(G):x\nsim y\}$（与 $H/h$ 的森林双射，型不变）、$\Omega_1=\Omega(G)\setminus\Omega_0$。把 $X_1(G)=X_1(\Omega_0)+X_1(\Omega_1)$ 等逐项代入 $\Xi(h)$ 得
$$\Xi(h)=2\Delta(\Omega_0)+\Xi_{\rm cross},\qquad \Delta(\Omega_0)=X_1(\Omega_0)X_2(\Omega_0)-A(\Omega_0)Y(\Omega_0)=\Delta(H/h),$$
$$\Xi_{\rm cross}=X_1(\Omega_1)X_2(\Omega_0)+X_1(\Omega_0)X_2(\Omega_1)-A(\Omega_1)Y(\Omega_0)-A(\Omega_0)Y(\Omega_1).$$
**数值**：$\Xi_{\rm cross}<0$ 在 $672$ 次求值中出现 **$154$ 次**（例：$n=6$、边 $(1,3)$、三元组 $(4,3,0)$、$t=1$ 给 $-44$）——**D-299**：$\Xi(h)$ **不能**拆成两块各自非负；Lemma C 的真实内容是「$\Delta(H/h)$ 的余量吸收交叉部的亏量」，即 $\Xi\succeq0\Longleftrightarrow 2\Delta(H/h)\succeq-\Xi_{\rm cross}$。**读法**：这条把 Lemma C 与归纳假设**直接咬合**——归纳已给出 $\Delta(H/h)\succeq0$，所缺的是一个**定量**下界（把交叉部的负部压到 $2\Delta(H/h)$ 以内）。下轮：以 $\Delta(H/h)$ 的显式闭式（R1826-A 的四量式）为左端，对 $-\Xi_{\rm cross}$ 求最大比。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1834.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1834 本轮差分**：$%d$ 行 / $%d$ B（相对 R1833 后基线 $2949$ 行 / $631\\,832$ B）；'
        '增量 $=$ §9.8 的 R1834-A（$\Xi$ 子族分解 $+$ D-299）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1834-A/D-299)** $\Xi(h)=2\Delta(H/h)+\Xi_{\rm cross}$，$\Xi_{\rm cross}<0$ $154/672$ ⟹ 不能拆成两块非负；Lemma C 等价于定量下界 $2\Delta(H/h)\succeq-\Xi_{\rm cross}$。""")
if 'R1834-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1834（$\Xi$ 子族分解）**：$\Xi(h)=2\Delta(H/h)+\Xi_{\rm cross}$；$\Xi_{\rm cross}$ 可负（$154/672$，D-299），Lemma C 化为定量吸收。""")
if 'R1834（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1834-A/D-299**：$\\Xi(h)=2\\Delta(H/h)+\\Xi_{\\rm cross}$；交叉部 $\\Xi_{\\rm cross}<0$ 在 $154/672$ 出现，'
        '故 Lemma C 不能拆成两块非负，等价于定量吸收 $2\\Delta(H/h)\\succeq-\\Xi_{\\rm cross}$。\n')
if 'R1834-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
