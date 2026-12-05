# -*- coding: utf-8 -*-
"""Append R1841-A (literature verdict on arXiv:2610.00549)."""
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
block = r'''**R1841-A（文献核对：arXiv:2610.00549 的边界；`PROVED`-核对）**：Çiçeksiz–Ravichandran（2026-09-30）"Negative Correlations for Forests" 的**Theorem 1.5** 证明的是**大 fugacity $\lambda$** 下一般图的**边**负相关；**不**覆盖一般 $\lambda$（全部 $t$）。其 **§6** 研究**连通事件**的相关性并指出一般性表述在 **Seymour–Welsh 拟阵 $\mathcal{S}_8$** 上**失效**——这与本项目的 R1827-A（图情形下连通事件可**正**相关，缺陷 $-4432$、同图 $\Delta=5968>0$）互相印证：**连通**相关与**边**相关是两个不同对象，且前者一般不正。**结论**：（i）Kahn $k=2$ 的**全 $\lambda$** 情形仍开；（ii）本项目 R1828-A 的等价链（$\Delta$ 的边相关 $\Longleftrightarrow$ 单图四连通计数不等式）与 R1832-A 的归纳骨架，相对该文**是新归约**（该文走大 $\lambda$ 的电学/耦合路线，不给单图形态）；（iii）引用该文时只能用于「大 $\lambda$ 边相关」与「连通相关不正」两点，不得声称其解决 Kahn。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1841.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1841 本轮差分**：$%d$ 行 / $%d$ B（相对 R1840 后基线 $2990$ 行 / $640\\,729$ B）；'
        '增量 $=$ §9.8 的 R1841-A（文献核对）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1841-A 文献)** arXiv:2610.00549 只证**大 $\lambda$** 一般图的边负相关（Thm 1.5），§6 指出连通相关一般不正（$\mathcal{S}_8$）；全 $\lambda$ 仍开，本项目 R1828-A/R1832-A 的归约为新。""")
if 'R1841-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1841（文献核对 arXiv:2610.00549）**：仅大 $\lambda$ 边负相关；连通相关一般不正（§6, $\mathcal{S}_8$）；全 $\lambda$ 仍开。""")
if 'R1841（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1841-A（文献核对）**：arXiv:2610.00549（Çiçeksiz–Ravichandran 2026）Thm 1.5 仅证**大 fugacity** 一般图的**边**负相关；'
        '§6 自己指出**连通**相关一般不正（$\\mathcal{S}_8$）——与 R1827-A 互证。全 $\\lambda$ 的 Kahn 仍开；本项目 R1828-A/R1832-A 的单图归约为新。\n')
if 'R1841-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
