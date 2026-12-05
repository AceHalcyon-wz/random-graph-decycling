# -*- coding: utf-8 -*-
"""Append R1846-A (tree closed form) and correct R1843-A's forest claim."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()

# --- correction of R1843-A's erroneous claim ---
old = ('故 $(H_2)\\succeq0\\Longrightarrow(M1)$，而 $(M1)$ **弱于** $(H_2)\\succeq0$；'
       '又因 $\\Delta(\\text{森林})=0$ 且每图含生成森林，$(M1)\\Longrightarrow\\Delta(H)\\ge0$（沿生成树）。')
new = ('故 $(H_2)\\succeq0\\Longrightarrow(M1)$，而 $(M1)$ **弱于** $(H_2)\\succeq0$；'
       '又因每图含生成树且**树上的 $\\Delta$ 有闭式**（R1846-A：$\\Delta(T)\\succeq0$，仅 $\\beta=0$ 时为 $0$），$(M1)\\Longrightarrow\\Delta(H)\\ge0$（沿生成树）。')
assert s.count(old) == 1, s.count(old)
s = s.replace(old, new)

anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
block = r'''**R1846-A（树上 $\Delta$ 的完全闭式：精确平方；`PROVED`-r-换元 $+$ 门 $30/30$）**：设 $H=T$ 为树（$m$ 条边），$u,v,w$ 为三终端，$c$ 为它们在 $T$ 中的**中位点**，臂长 $\alpha=\mathrm{dist}(c,u)$、$\beta=\mathrm{dist}(c,v)$、$\gamma=\mathrm{dist}(c,w)$，$s=\alpha+\beta+\gamma$（Steiner 边数）。取 $r=t/(1+t)$、$Z=(1+t)^m$，记 $x=r^{\alpha+\beta}$、$y=r^{\beta+\gamma}$、$z=r^{\alpha+\gamma}$、$\sigma=r^{s}$。树上每个边子集都是森林，型只由三条终端路的包含关系决定，且**任意两条路的并都是整棵 Steiner 树**，故
$$D=Z\sigma,\quad B=Z(x-\sigma),\quad B'=Z(y-\sigma),\quad E=Z(z-\sigma),\quad A=Z(1-x-y-z+2\sigma),$$
代入 $\Delta=(B+E)(B'+E)-A(D-E)$ 得**关键的精确相消**
$$\Delta/Z^2=xy+z-2\sigma=r^{s}\big(r^{\beta}+r^{-\beta}-2\big)=r^{s}\big(r^{\beta/2}-r^{-\beta/2}\big)^2\ \ge0,$$
等价地
$$\boxed{\ \Delta(T)=t^{\alpha+\gamma}\,(1+t)^{\,2m-\alpha-\gamma-2\beta}\big((1+t)^{\beta}-t^{\beta}\big)^2\ }$$
**门**：随机树 $n\le8$、随机三元组，全多项式 **$30/30$** 逐项相等。**四个推论**：（i）**$\Delta(T)\succeq0$ 对一切树成立**，且是**精确平方**（与 R1764-A 的树平方同型，但对象是单图 $\Delta$）；（ii）$\Delta(T)=0\iff\beta=0\iff v$ 落在 $u$–$w$ 路上——**更正**：并非一切森林都使 $\Delta=0$（早前 R1843-A 的该断言已改）；（iii）结合 $(M1)$（R1843-A）与生成树，**只需 $(M1)$ 即得 $\Delta(H)\succeq0$ 对一切图**——树基例从此**免费**；（iv）闭式给出 $t\to0$ 的阶 $\alpha+\gamma$ 与 $t\to\infty$ 的阶 $2(m-\beta)$，可作 ER 上 $\Delta$ 的尺度核对。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1846.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1846 本轮差分**：$%d$ 行 / $%d$ B（相对 R1845 后基线 $3017$ 行 / $646\\,569$ B）；'
        '增量 $=$ §9.8 的 R1846-A（树上 $\Delta$ 闭式）$+$ R1843-A 勘误；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1846-A)** 树上 $\Delta$ 完全闭式 $\Delta(T)=t^{\alpha+\gamma}(1+t)^{2m-\alpha-\gamma-2\beta}((1+t)^\beta-t^\beta)^2$（门 $30/30$）⟹ 树基例免费；$(M1)+$生成树即给一般 $\Delta\ge0$。**勘误**：并非一切森林 $\Delta=0$（仅 $\beta=0$）。""")
if 'R1846-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1846（树上 $\Delta$ 闭式）**：$\Delta(T)=t^{\alpha+\gamma}(1+t)^{2m-\alpha-\gamma-2\beta}((1+t)^\beta-t^\beta)^2$，门 $30/30$；树基例免费，$(M1)$ 成为唯一缺口。""")
if 'R1846（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1846-A（树上 $\\Delta$ 完全闭式）**：$\\Delta(T)=t^{\\alpha+\\gamma}(1+t)^{2m-\\alpha-\\gamma-2\\beta}((1+t)^\\beta-t^\\beta)^2$（中位点臂长；门 $30/30$）'
        '⟹ 树基例免费；**$(M1)+$生成树即给一切图 $\\Delta\\ge0$**。**勘误**：并非一切森林 $\\Delta=0$（仅 $\\beta=0$ 即 $v$ 在 $u$–$w$ 路上）。\n')
if 'R1846-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
