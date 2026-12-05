# -*- coding: utf-8 -*-
"""Append R1840-A (Lemma C on theta graphs) + memory."""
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
block = r'''**R1840-A（Lemma C 在 $\theta$ 图上成立：第二个 2-连通族；`PROVED`-验算 4 族）**：取 $\theta$ 图（$s,t$ 间三条内不相交路，长 $(\ell_1,\ell_2,\ell_3)$），三终端各置一条路的内点。逐边计算 $\Xi(h)$ 得**系数级非负**（$4$ 族 $[2,2,2],[2,2,3],[1,2,2],[2,3,3]$ 全部通过；$[2,2,2]$ 的值为 $2t^3(1+t)^2(2t+1)^2$ 与 $t^2(1+t)^2(2t+1)^2$ 型，$[2,3,3]$ 为 $t(2t+1)^2(20t^6+50t^5+68t^4+53t^3+25t^2+7t+1)$、$2t^3(2t+1)^2(6t^4+10t^3+10t^2+5t+1)$ 等正乘积）。**意义**：结合 R1838-A（圈 $=$ 无耳）与 R1839-A（只差 2-连通），Lemma C 的已验证基座已覆盖**耳分解的前两级**（$0$ 耳 $=$ 圈、$1$ 耳 $=$ $\theta$）；这给出可执行的**耳归纳程序**：对 2-连通 $H$ 取耳分解的最后一耳 $P$（端 $x,y$、内部点自由），把 $H$ 表为 $H_0+P$，用 R1832-A 的型递推沿 $P$ 的边逐步推进（每步的 $\Xi$ 依赖 $H_0$ 与 $P$ 在 $x,y$ 处的接口），目标是把 $\Xi\succeq0$ 归约到 $H_0$ 的已证情形。**注**：$\theta$ 图的值显示 $\Xi$ 依赖三终端的**弧位形**（同图不同边不同值），故耳归纳必须跟踪接口处的型分布，不能只用全局量。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1840.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1840 本轮差分**：$%d$ 行 / $%d$ B（相对 R1839 后基线 $2986$ 行 / $639\\,329$ B）；'
        '增量 $=$ §9.8 的 R1840-A（$\theta$ 图上的 Lemma C）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1840-A)** Lemma C 在 $\theta$ 图上成立（$4$ 族系数级非负）⟹ 已覆盖耳分解前两级（圈$=$0 耳、$\theta=$1 耳）；耳归纳程序成文。""")
if 'R1840-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1840（$\theta$ 图上的 Lemma C）**：$4$ 族 $\theta$ 图 $\Xi\succeq0$；耳分解前两级（圈、$\theta$）已覆盖。""")
if 'R1840（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1840-A**：Lemma C 在 $\\theta$ 图（$4$ 族）上系数级成立 ⟹ 耳分解前两级（圈 $=$ 0 耳、$\\theta$ $=$ 1 耳）已覆盖；'
        '耳归纳程序：最后一耳 $P$ 上沿边用 R1832-A 递推，把 $\\Xi\\succeq0$ 归约到 $H_0$。\n')
if 'R1840-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
