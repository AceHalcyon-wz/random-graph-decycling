# -*- coding: utf-8 -*-
"""Append R1851-A (algebraic normal form of the three-event inequality)."""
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
block = r'''**R1851-A（三事件不等式的代数正规形：$xy+xz+yz+xyz\ge w$；树族为恒等式；`PROVED`-代数）**：在五型记号下 $a=B+D$、$b=B'+D$、$c=E+D$、$d=D$、$Z=A+B+B'+E+D$。当 $D>0$ 时把 R1848-A 的 $abc\ge d^2Z$ 除以 $D^3$，并记
$$x=\frac BD,\quad y=\frac{B'}D,\quad z=\frac ED,\quad w=\frac AD,$$
得**等价正规形**
$$\boxed{\ (1+x)(1+y)(1+z)\ \ge\ 1+w+x+y+z\iff xy+xz+yz+xyz\ \ge\ w\ }$$
（$D=0$ 时原式两边为 $0$，自动成立）。**树族为恒等式**：$r=t/(1+t)$ 下 $x=r^{-\gamma}-1$、$y=r^{-\alpha}-1$、$z=r^{-\beta}-1$、$w=r^{-s}-r^{-\alpha}-r^{-\beta}-r^{-\gamma}+2$，代入即 $(1+x)(1+y)(1+z)-1-(x+y+z)=r^{-s}-r^{-\alpha}-r^{-\beta}-r^{-\gamma}+2=w$ —— R1849-A 的 $R_p=1$ 在此就是该恒等式。**读法**：$x,y,z$ 是「恰接一支」与「全接」的比值、$w$ 是「全分离」与「全接」的比值；不等式说**三个中间比值生成的乘法曲面 $(1+x)(1+y)(1+z)$ 覆盖 $1+w+x+y+z$**。这是本项目迄今最像「已知不等式」的形态（Schur/AM–GM 型），且树族取等的代数原因已显式化。**下轮**：在 $(x,y,z,w)$ 的四维可实现域上求 $w-xy-xz-yz-xyz$ 的极值（树族给 $0$），并检验其最大化点是否满足 $x=y=z$ 等对称条件。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1851.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1851 本轮差分**：$%d$ 行 / $%d$ B（相对 R1850 后基线 $3048$ 行 / $653\\,441$ B）；'
        '增量 $=$ §9.8 的 R1851-A（三事件不等式代数正规形）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1851-A)** 三事件不等式的代数正规形：$x=B/D,y=B'/D,z=E/D,w=A/D$ 下 $\Longleftrightarrow$ $xy+xz+yz+xyz\ge w$；**树族为恒等式**（$x=r^{-\gamma}-1$ 等）。""")
if 'R1851-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1851（代数正规形）**：三事件不等式 $\Longleftrightarrow$ $xy+xz+yz+xyz\ge w$（$x=B/D$ 等）；树族为恒等式。""")
if 'R1851（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1851-A**：三事件不等式的代数正规形 $xy+xz+yz+xyz\\ge w$（$x=B/D,y=B^\\prime/D,z=E/D,w=A/D$）；'
        '**树族为恒等式** $x=r^{-\\gamma}-1$ 等，这给出 R1849-A（树族 $R_p=1$）的代数原因。\n')
if 'R1851-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
