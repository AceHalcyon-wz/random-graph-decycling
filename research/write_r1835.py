# -*- coding: utf-8 -*-
"""Append R1835-A (averaged transversality inequality) + memory."""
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
block = r'''**R1835-A（平均横截不等式：点态 Kahn 的更弱充分条件；`PROOF_CANDIDATE`）**：Kahn $k=2$ 只需 $\Delta(H)(t)\ge0$ 对每个 $t>0$（点态），故 R1832-A 的归纳每步只需**存在**合资格边 $h$ 使 $\Xi_h(t)\ge0$（不必系数级、不必同一条 $h$ 跨 $t$）。于是
$$\textbf{平均横截不等式：}\qquad \sum_{h\in E(H),\ h\ \text{不连两终端}}\Xi_h(t)\ \ge\ 0\qquad(\forall\,t>0)$$
即足以推出 Kahn $k=2$（全 $t$）：固定 $t$，若所有合资格边都有 $\Xi_h(t)<0$，则和 $<0$，矛盾。
**门**：随机图 $n\le7$、$m\le8$、含平行边，$t\in\{1/2,1,2,3\}$，共 $1040$ 次求和**零负例**、最小值恰 $0$；$14$ 个图上**系数级**非负。**闭式样例**：路径族（仅 $ux,vx$ 可删）$\Sigma=0$；三角$+$悬边 $\Sigma=2t(t+1)$；$C_4$ $\Sigma=2t(t+1)$；$K_4$ $\Sigma=2t(11t^2+12t+4)$。**意义**：这把 Lemma C（逐边、系数级）换成**求和、点态**——自由度更大（可按 $t$ 选边、可双计数），且定理目标（Kahn）本就是点态。**与 R1834-A 的关系**：$\Xi_h=2\Delta(H/h)+\Xi_{\rm cross}$，故平均式 $=2\sum_h\Delta(H/h)+\sum_h\Xi_{\rm cross}$；交叉部之和的正性比逐项更弱。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1835.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1835 本轮差分**：$%d$ 行 / $%d$ B（相对 R1834 后基线 $2956$ 行 / $633\\,223$ B）；'
        '增量 $=$ §9.8 的 R1835-A（平均横截不等式）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1835-A)** 点态 Kahn 只需**平均横截不等式** $\sum_h\Xi_h(t)\ge0$（$1040$ 次求和零负例、$14$ 图系数级非负）；比 Lemma C 弱（逐边$\to$求和、系数级$\to$点态）。""")
if 'R1835-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1835（平均横截不等式）**：$\sum_h\Xi_h(t)\ge0$ 足以推出点态 Kahn；$1040$ 次求和零负例，$14$ 图系数级非负。""")
if 'R1835（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1835-A（平均横截不等式）**：点态 Kahn 只需 $\\sum_h\\Xi_h(t)\\ge0$ 对每个 $t>0$（自由度更大：可按 $t$ 选边）；'
        '$1040$ 次求和（$t=1/2,1,2,3$）零负例、最小 $0$；$14$ 图系数级非负；样例闭式 $0,2t(t+1),2t(t+1),2t(11t^2+12t+4)$。\n')
if 'R1835-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
