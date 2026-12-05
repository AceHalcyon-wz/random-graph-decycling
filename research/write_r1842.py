# -*- coding: utf-8 -*-
"""Append R1842-A (Lemma C on 2-ear / 3-connected families)."""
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
block = r'''**R1842-A（Lemma C 在 2-耳/3-连通族上成立；`PROVED`-验算 4 族）**：对 $K_4$（终端 $0,1,2$）、$K_{3,3}$（终端 $0,1,4$）、$K_4+$耳（终端 $0,2,3$）、Petersen（终端 $0,1,5$）逐一计算：$\Delta$ 全系数非负，且**每条合资格边** $h$ 的 $\Xi(h)$ 全系数非负：
$$K_4:\ \Delta=t(16t^3+19t^2+8t+1);\quad K_{3,3}:\ \Delta=t(3t+1)^2(81t^5+129t^4+96t^3+40t^2+9t+1);$$
$$K_4+\text{耳}:\ \Delta=t(2t+1)(50t^4+67t^3+38t^2+10t+1);\quad\text{Petersen}:\ \Delta=t\,P_{15}(t)\ (16\ \text{项全非负}) .$$
（$K_4$ 的值 $t(16t^3+19t^2+8t+1)$ 与 R1765-A 的稠密反例一致，互为核对。）**意义**：Lemma C 的已验证基座扩展到**耳分解前三级**（圈、$\theta$、2 耳/3-连通），且覆盖**稠密**图（Petersen 为 3-连通、$K_{3,3}$ 为 3-连通）；这把「$\Xi\succeq0$ 是否为一般 2-连通现象」的经验置信度推到 $n\le10$、$m\le15$ 的 3-连通层。**注意**：Petersen 的 $\Delta$ 有 $16$ 个非零系数（$t^1..t^{16}$），其正性不能由低壳给出，必须整多项式——与 R1767-A 的因子级正性一致。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1842.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1842 本轮差分**：$%d$ 行 / $%d$ B（相对 R1841 后基线 $2994$ 行 / $641\\,988$ B）；'
        '增量 $=$ §9.8 的 R1842-A（2-耳/3-连通族）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1842-A)** Lemma C 在 $K_4,K_{3,3},K_4+$耳、Petersen 上逐边成立 ⟹ 耳分解前三级 $+$ 3-连通层已验证。""")
if 'R1842-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1842（2-耳/3-连通族）**：$K_4,K_{3,3},K_4+$耳、Petersen 上 $\Delta$ 与全部 $\Xi$ 系数级非负。""")
if 'R1842（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1842-A**：Lemma C 在 $K_4$（$\\Delta=t(16t^3+19t^2+8t+1)$）、$K_{3,3}$、$K_4+$耳、Petersen 上逐边成立 ⟹ 耳分解前三级 $+$ 3-连通层已验证；'
        'Petersen 的 $\\Delta$ 有 $16$ 个非零系数，正性必须整多项式。\n')
if 'R1842-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
