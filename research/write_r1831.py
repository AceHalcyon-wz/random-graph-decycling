# -*- coding: utf-8 -*-
"""Append R1831-A ((B+E)(B'+E) - A(D-E)) + status refresh."""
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
block = r'''**R1831-A（$\Delta$ 的最终简化形：两极乘积差；`PROVED`-一行）**：五型下 $Z-D=A+B+B'+E$，故
$$\Delta=BB'+E(Z-D)-AD=(B+E)(B'+E)-A\,(D-E).$$
**证明**：$(B+E)(B'+E)=BB'+BE+B'E+E^2=BB'+E(B+B'+E)$，而 $E(Z-D)=E(A+B+B'+E)$，相减即 $BB'+E(Z-D)-AE$，再加回 $-AD+AE$ 得原式。**读法**：$\Delta$ 只依赖**四个量** $A$（全分离）、$D$（全连通）、$B+E$、$B'+E$（两个「恰接一支」的合并计数）：
$$\Delta=(B+E)(B'+E)-A\,(D-E).$$
（i）$D\le E$：$\Delta\ge(B+E)(B'+E)\succeq0$ —— **自动**（R1830-A 的二分，R1827 正相关例属此）。（ii）$D>E$：需 $(B+E)(B'+E)\succeq A(D-E)$ —— Kahn 的**全部残余**。**意义**：Kahn 被压成「两极计数之积 $\le$ 两个中间合并计数之积」的**拟阵式对数凹**形态；$(B+E)$ 与 $(B'+E)$ 是分区格上两条「原子对的和」，与 ULC/Mason 的格上形式首次同型，但 D-297 的朴素 AD 代入已判否，须用**和式**而非指示函数。**待办**：在 $D>E$ 上检验 $A(D-E)/((B+E)(B'+E))$ 的上确界与等号结构。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1831.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1831 本轮差分**：$%d$ 行 / $%d$ B（相对 R1830 后基线 $2922$ 行 / $626\\,376$ B）；'
        '增量 $=$ §9.8 的 R1831-A（$\Delta=(B+E)(B^\prime+E)-A(D-E)$）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1831-A)** $\Delta=(B+E)(B^\prime+E)-A(D-E)$（一行）：$D\le E$ 自动；$D>E$ 需 '
       r'$(B+E)(B^\prime+E)\succeq A(D-E)$，为 Kahn 的全部残余（拟阵式对数凹形态）。')
if 'R1831-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r'\n\n**R1831（$\Delta$ 最终简化形）**：$\Delta=(B+E)(B^\prime+E)-A(D-E)$；$D\le E$ 自动，残余 $=D>E$ 的对数凹型不等式。')
if 'R1831（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
