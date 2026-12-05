# -*- coding: utf-8 -*-
"""Append R1849-A (normalized ratio R_p; equality on trees; D-301 non-monotonicity)."""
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
block = r'''**R1849-A（三事件不等式的归一比值 $R_p$：树族取等号；$(M1)$ 型单调性判否；D-301）**：记
$$R_p(H):=\frac{p_{uvw}^2}{p_{uv}\,p_{vw}\,p_{uw}}=\frac{d^2\,Z}{a\,b\,c}\quad(a=\#u\sim v,\ b=\#v\sim w,\ c=\#u\sim w,\ d=\#\text{全连通}),$$
则 R1848-A 的三事件不等式即 **$R_p\le1$**。**事实**：（i）**一切树 $R_p=1$**（$200/200$）——因 $a=Z r^{\alpha+\beta}$、$b=Zr^{\beta+\gamma}$、$c=Zr^{\alpha+\gamma}$、$d=Zr^{s}$、$s=\alpha+\beta+\gamma$，故 $d^2Z/(abc)=1$ 恒等；（ii）随机图（$n\le7$、$m\le9$、$t=1$）上 $R_p\le1$、最大值取到 **$1.0$**；（iii）**D-301**：$R_p$ **不是**边加法单调的——$1028$ 次增边中 **$325$ 次上升**（例：$R_p:0.998999\to0.999062$，$t=2$），故「$R_p(H)\le R_p(\text{生成树})=1$」这条最省事的路线**判否**。**口径更正**：早前把比值误算成 $d^2/(abc)=R_p/Z$（漏乘 $Z$），本条的 $R_p=d^2Z/(abc)$ 为准。**读法**：$R_p\le1$ 在树族**恰好取等**且在随机图上极紧（上限 $1.0$），说明它是一条**刚性**不等式：证明必须精确解释「树为何是极值」，而不能靠单调性丢余量。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1849.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1849 本轮差分**：$%d$ 行 / $%d$ B（相对 R1848 后基线 $3038$ 行 / $651\\,106$ B）；'
        '增量 $=$ §9.8 的 R1849-A（$R_p$ 归一比值 $+$ D-301）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1849-A/D-301)** 三事件不等式 $=$ $R_p=d^2Z/(abc)\le1$；**一切树 $R_p=1$**（$200/200$），随机图上限 $1.0$；但 $R_p$ **非边加法单调**（$325/1028$ 上升）⟹ 生成树捷径判否；口径更正 $R_p=d^2Z/(abc)$。""")
if 'R1849-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1849（$R_p$ 比值）**：$R_p=d^2Z/(abc)\le1$，树族取等号 $200/200$；非单调（D-301，$325/1028$）。""")
if 'R1849（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1849-A/D-301**：三事件不等式写成 $R_p=d^2Z/(abc)\\le1$；**一切树 $R_p=1$**（$200/200$）、随机图上限 $1.0$；'
        '但 $R_p$ **非边加法单调**（$325/1028$ 上升，幅度极小），生成树捷径判否。**口径更正**：$R_p=d^2Z/(abc)$（早前漏乘 $Z$）。\n')
if 'R1849-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
