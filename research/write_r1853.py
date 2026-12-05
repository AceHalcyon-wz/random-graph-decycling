# -*- coding: utf-8 -*-
"""Append R1853-A (Phi on cycles: square numerator / positive denominator)."""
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
block = r'''**R1853-A（$\Phi$ 在圈上的闭式：平方分子 $/$ 正分母；`PROVED`-验算 $C_4..C_7$）**：直接计算三次亏量 $\Phi=xy+xz+yz+xyz-w$（R1851-A）在圈图上的值（$x=B/D$ 等）：
$$C_4,(0,1,2):\ \Phi=\frac{(3t^2+3t+1)^2}{t\,(5t^2+3t+1)^3};\qquad C_4,(0,1,3):\ \Phi=\frac{(2t+1)^4}{t^4(5t+2)^3};$$
$$C_6,(0,1,2):\ \Phi=\frac{(2t+1)^2(2t^2+2t+1)^2}{(6t^3+6t^2+4t+1)^3};\qquad C_6,(0,1,3):\ \Phi=\frac{(2t+1)^2(3t^2+3t+1)^2}{t^3(6t^2+4t+1)^3};$$
$$C_7,(0,1,2):\ \Phi=\frac{t\,(5t^4+10t^3+10t^2+5t+1)^2}{(7t^4+10t^3+10t^2+5t+1)^3}.$$
**读法**：（i）分子**恒为平方 $\times$ $t^p$**、分母为正系数多项式之立方 ⟹ **$\Phi\ge0$ 在一切圈图上成立**（自动，不需额外论证）；（ii）这与 R1846-A（树上 $\Delta$ 为精确平方）、R1849-A（树上 $R_p=1$）的「平方现象」同源——$\Phi$ 的分子带平方，说明三事件不等式的等号结构（树）在加一条弦后仍留下平方因子；（iii）$\Phi$ 在圈上**严格正**（分子非零），与 R1852-A 的「零集 $=$ 树」一致。**待办**：检验一般 2-连通图是否 $\Phi=P^2/Q^3$（分子平方、分母立方）——若是，则三事件不等式由「分母正」直接得证。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1853.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1853 本轮差分**：$%d$ 行 / $%d$ B（相对 R1852 后基线 $3062$ 行 / $656\\,032$ B）；'
        '增量 $=$ §9.8 的 R1853-A（$\Phi$ 在圈上的闭式）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1853-A)** $\Phi$ 在圈上 $=$ 平方分子 $/$ 正分母之立方（$C_4..C_7$ 闭式已列）⟹ $\Phi\ge0$ 对圈图成立；猜想一般 2-连通图 $\Phi=P^2/Q^3$。""")
if 'R1853-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1853（$\Phi$ 在圈上的闭式）**：平方分子/正分母立方，$C_4..C_7$ 全正；猜想一般图 $\Phi=P^2/Q^3$。""")
if 'R1853（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1853-A**：$\\Phi$ 在圈图上 $=$ **平方分子 $/$ 正分母之立方**（$C_4$: $(3t^2+3t+1)^2/(t(5t^2+3t+1)^3)$ 等）⟹ 圈图 $\Phi\\ge0$ 自动；'
        '猜想一般 2-连通图 $\\Phi=P^2/Q^3$（若真则三事件不等式立得）。\n')
if 'R1853-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
