# -*- coding: utf-8 -*-
"""Append R1828-A (single-graph form of Kahn k=2) + status refresh."""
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
block = r'''**R1828-A（Kahn $k=2$ 的单图等价形态；`PROVED`-恒等式 $+$ 双重核验）**：设 $H=G-\{e,f\}$、$e=uv$、$f=vw$，森林测度 $\mu(F)\propto t^{|F|}$。则
$$\mathrm{Cov}(e,f)=-\frac{t^2\,\Delta}{Z_G(t)^2},\qquad \Delta=C_{uv}C_{vw}+Z_H\,C_{uw}-2Z_H\,C_{uvw},$$
（第一式 $=$ R1220(a) 的边占据协方差恒等式，第二式 $=$ R1826-A 的四量闭式；$Z_H,C_{\cdot}$ 全部取自 $H$）。故 **Kahn $k=2$（边占据负相关，$t$ 的形式级）$\Longleftrightarrow$ 单图不等式**
$$C_{uv}C_{vw}+Z\,C_{uw}\ \ge\ 2Z\,C_{uvw}\qquad\text{（对一切图 }H\text{ 与三元组 }u,v,w\text{）}.$$
**双重核验**：① 三角形（$e,f$ 为其两边，$H$ 为单边）：$Z=2$、$C_{uv}=C_{vw}=0$、$C_{uw}=1$、$C_{uvw}=0$，$\Delta=2$，$\mathrm{Cov}=-2/49$，与直接计数 $1/7-(3/7)^2$ 一致。② R1827 的 $n=7$ 例：$Z_H=208$、$C_{uv}=62$、$C_{vw}=56$、$C_{uw}=88$、$C_{uvw}=38$，$\Delta=5968$、$Z_G=584$，$\mathrm{Cov}=-5968/584^2=-0.0174986$ 与直接计数 $78/584-(224/584)(230/584)$ **逐位相同**。**意义**：Kahn 猜想被改写为**单图内**的四连通计数不等式——不含 $G$、不含边事件、不含两图交叉；与 GAP-95 的 $(H_2)$ 双图形态是同一命题的两种坐标，但单图形态可直接对接注入/开关（switching）论证。**注**：R1827 的正相关反例针对的是**连通事件**，与本条（边占据）不冲突：本条的等价链完整成立。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1828.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1828 本轮差分**：$%d$ 行 / $%d$ B（相对 R1827 后基线 $2898$ 行 / $621\\,084$ B）；'
        '增量 $=$ §9.8 的 R1828-A（Kahn $k=2$ 的单图等价形态 $+$ 双重核验）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1828-A)** Kahn $k=2$ 的**单图等价形态**：$\mathrm{Cov}(e,f)=-t^2\Delta/Z_G^2$ 且 '
       r'$\Delta=C_{uv}C_{vw}+Z_HC_{uw}-2Z_HC_{uvw}$ $\Longrightarrow$ Kahn $\Longleftrightarrow$ 单图不等式 '
       r'$C_{uv}C_{vw}+ZC_{uw}\ge2ZC_{uvw}$（不含边事件、不含两图交叉；三角形与 $n=7$ 例逐位核验）。')
if 'R1828-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r'\n\n**R1828（Kahn $k=2$ 的单图形态）**：$\mathrm{Cov}(e,f)=-t^2\Delta/Z_G^2$、'
       r'$\Delta=C_{uv}C_{vw}+Z_HC_{uw}-2Z_HC_{uvw}$ $\Longrightarrow$ Kahn $\Longleftrightarrow$ 单图不等式；三角形与 $n=7$ 双重核验。')
if 'R1828（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
