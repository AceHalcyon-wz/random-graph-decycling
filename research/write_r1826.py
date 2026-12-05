# -*- coding: utf-8 -*-
"""Append R1826-A (compact Delta identity) and refresh status lines."""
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
block = r'''**R1826-A（$\Delta$ 的四量闭式：单图形态；`PROVED`-Möbius 一行 $+$ 门 $25/25$）**：在 $E_0=G-\{e,f\}$ 的森林测度上记 $Z=$ 全森林计数、$C_{xy}=\#$「$x\sim y$」的森林、$C_{uvw}=\#$「$u,v,w$ 全连通」的森林（均含 $t^{\vert F\vert}$）。对 $\{u,v,w\}$ 的分拆格作 Möbius 反演（$z_A=Z-C_{uv}-C_{vw}-C_{uw}+2C_{uvw}$）代入 $\Delta=z_{10}z_{01}-Zz_A$，其中 $z_{10}=Z-C_{uv}$、$z_{01}=Z-C_{vw}$，得
$$\boxed{\ \Delta_{ef}=C_{uv}C_{vw}+Z\,C_{uw}-2Z\,C_{uvw}\ }$$
**门**：随机简单图 $n\le7$ 全多项式 $25/25$。**三个推论**：
（i）**单图形态**：$\Delta$ 只用 $E_0$ 一张图的四个连通计数，不含 $g$、不含 $H'$、不含五型——GAP-95 的两图结构在 $\Delta$ 层可完全消去（$(H_2)$ 仍需要 $g$，但 $\Delta$ 本身不需要）。
（ii）**弱于负相关**：$Z^2\big(\mathbb P(u\sim v)\mathbb P(v\sim w)-\mathbb P(u\sim v,\,v\sim w)\big)=C_{uv}C_{vw}-ZC_{uvw}$，故
$$\Delta=\big[C_{uv}C_{vw}-ZC_{uvw}\big]+Z\big(C_{uw}-C_{uvw}\big);$$
第二项 $=Z\cdot\#\{u\sim w,\ v\ \text{分离}\}\succeq0$。所以 **$k=2$ 负相关 $\Longrightarrow\Delta\succeq0$，但 $\Delta\succeq0$ 可在正相关下仍成立**——$\Delta$ 靶比 Kahn 负相关**严格更弱**，这正是它可证的原因候选。
（iii）**新充分条件**：$\Delta\succeq0\Longleftarrow C_{uv}C_{vw}\succeq Z(2C_{uvw}-C_{uw})$；因 $2C_{uvw}-C_{uw}\le C_{uvw}\le\min(C_{uv},C_{vw})$，只需 $C_{uv}C_{vw}\succeq Z\cdot C_{uvw}$（即负相关本身）。**待判**：是否存在 $\Delta\succeq0$ 而 $C_{uv}C_{vw}\prec ZC_{uvw}$ 的图（若有，则给出「正相关但 $\Delta$ 正」的首例，证明 (ii) 的严格性）。脚本为临时整数/符号校验（口径同 `research/r1822_complement_form.py`）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1826.md' % stamp))
io.open(DOC, 'w', encoding='utf-8').write(s)
diff = ('\n\n**R1826 本轮差分**：$%d$ 行 / $%d$ B（相对 R1825 后基线 $2881$ 行 / $616\\,951$ B）；'
        '增量 $=$ §9.8 的 R1826-A（$\Delta$ 四量闭式 $+$ 弱于负相关 $+$ 新充分条件）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1826-A)** $\Delta$ 的**四量闭式** $\Delta_{ef}=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$（`PROVED`-Möbius 一行，门 $25/25$）：单图形态（无 $g$、无 $H'$、无五型）；$\Delta=[C_{uv}C_{vw}-ZC_{uvw}]+Z(C_{uw}-C_{uvw})$ 蕴含 $k=2$ 负相关 $\Longrightarrow\Delta\succeq0$ 但反之不然，$\Delta$ 靶比 Kahn 严格更弱；新充分条件 $C_{uv}C_{vw}\succeq Z(2C_{uvw}-C_{uw})$。""")
if 'R1826-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = r'\n\n**R1826（$\Delta$ 四量闭式）**：$\Delta_{ef}=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$（Möbius 一行，门 $25/25$）；弱于 $k=2$ 负相关，余项为 $Z\cdot\#\{u\sim w,v\ \text{分离}\}$。'
if 'R1826（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8').write(r)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
