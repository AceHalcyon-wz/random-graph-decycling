# -*- coding: utf-8 -*-
"""Append R1830-A (Delta = Cuv*Cvw - Z(D-E); trivial when E>=D) + memory."""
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
block = r'''**R1830-A（$\Delta$ 的 $E/D$ 二分形态：正相关一侧自动成立；`PROVED`-一行 $+$ 例核）**：由 R1826-A 与 $C_{uw}=E+D$，
$$\Delta=C_{uv}C_{vw}+Z(E-D)=C_{uv}C_{vw}-Z\,(D-E).$$
（对照 R1830 前的四量式：$C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}=(B+D)(B'+D)+Z(E-D)$。）**二分**：
（i）**若 $E\ge D$**（$u\sim w$ 独连型不少于全连通型）：$D-E\le0$，故 $\Delta\ge C_{uv}C_{vw}\succeq0$——**自动成立**，无需任何结构输入。R1827 的正相关例正落在此侧（$E=50>D=38$：$\Delta=62\cdot56-208\cdot(38-50)=3472+2496=5968$ ✓）。
（ii）**若 $D>E$**：$\Delta\succeq0\Longleftrightarrow (B+D)(B'+D)\succeq Z(D-E)$——全部剩余困难**只在 $D>E$ 区域**。
**读法**：把 Kahn 的困难精确定位到「全连通型多于 $u$–$w$ 独连型」的图上；在另一侧，正相关（$C_{uv}C_{vw}\prec ZC_{uvw}$）被 $E$ 项完全吸收，这与 R1827-A 的机制一致。**待办（下轮）**：在 $D>E$ 区域检验 $(B+D)(B'+D)/(Z(D-E))$ 的下确界与取等结构，寻找可注入的极端例。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1830.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1830 本轮差分**：$%d$ 行 / $%d$ B（相对 R1829 后基线 $2913$ 行 / $625\\,134$ B）；'
        '增量 $=$ §9.8 的 R1830-A（$E/D$ 二分）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1830-A)** $\Delta=C_{uv}C_{vw}-Z(D-E)$：$E\ge D$ 时 $\Delta\succeq0$ **自动成立**（R1827 正相关例即此侧），'
       r'全部困难精确落在 $D>E$ 区域，那里只需 $(B+D)(B^\prime+D)\succeq Z(D-E)$。')
if 'R1830-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r'\n\n**R1830（$E/D$ 二分）**：$\Delta=C_{uv}C_{vw}-Z(D-E)$；$E\ge D$ 自动成立，困难只剩 $D>E$。')
if 'R1830（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1829/R1830 弧**：AM–GM 通道判否（D-298：充分条件 $C_{uv}C_{vw}C_{uw}\\ge Z^2C_{uvw}^2$ 违反 $5814/7500$）；'
        '三事件不等式 $p_{uv}p_{vw}p_{uw}\\ge p_{uvw}^2$ 零违反（$9000$）、**树族等号**；'
        '**R1830-A**：$\\Delta=C_{uv}C_{vw}-Z(D-E)$ $\\Longrightarrow$ $E\\ge D$ 时自动成立（R1827 正相关例即此侧），**全部困难只在 $D>E$**。\n')
if 'R1830-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
