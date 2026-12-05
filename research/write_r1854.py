# -*- coding: utf-8 -*-
"""Append R1854-A (Phi = N/D^3; N coefficientwise nonneg; D-302)."""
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
block = r'''**R1854-A（三事件不等式的多项式化：$\Phi=N/D^3$，$N\succeq_{\rm coeff}0$；D-302）**：把 $x=B/D$、$y=B'/D$、$z=E/D$、$w=A/D$ 代入 R1851-A 的 $\Phi$ 并通分：
$$\Phi=\frac{N}{D^3},\qquad N:=D\,(BB'+BE+B'E)+BB'E-A\,D^2 .$$
**关键**：$D\succeq0$（计数多项式），故 $N\succeq_{\rm coeff}0\Longrightarrow\Phi\ge0$（$\forall t>0$）$\Longrightarrow$ 三事件不等式 $\Longrightarrow$ Kahn $k=2$。**门**：随机图 $56$ 例上 $N$ **系数级非负 $56/56$**。**结构**：$N$ 中除 $-AD^2$ 外全为计数之积（非负），故残余是**单负项 $AD^2$ 对三项正项 $D(BB'+BE+B'E)+BB'E$ 的支配**——与 R1831-A 的 $\Delta=(B+E)(B'+E)-A(D-E)$ 同型（「乘积 vs 极端项」），但**次数更高、无 $D-E$ 差**。**D-302（平方形态判否）**：$\Phi$ 的分子**不**恒为平方——$K_4$ 给 $N=t^3(48t^3+45t^2+12t+1)$（非平方），$K_{3,3}$ 给 $2t^4(3t+1)^2(486t^6+\cdots+1)$（含平方因子但非纯平方），Petersen 给 $2t^5 P_{19}(t)$；故 R1853-A 的「平方分子」现象**只到单圈层**（与 R1845-A $29/40$、R1766-A 的边界一致），平方/SoS 论证不能推广。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1854.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1854 本轮差分**：$%d$ 行 / $%d$ B（相对 R1853 后基线 $3070$ 行 / $657\\,446$ B）；'
        '增量 $=$ §9.8 的 R1854-A（多项式化 $+$ D-302）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1854-A/D-302)** $\Phi=N/D^3$，$N=D(BB'+BE+B'E)+BB'E-AD^2\succeq_{\rm coeff}0$（$56/56$）——三事件不等式化为**多项式**系数不等式；D-302：分子**非**平方（$K_4$: $t^3(48t^3+45t^2+12t+1)$），平方形态只到单圈层。""")
if 'R1854-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1854（多项式化）**：$\Phi=N/D^3$、$N\succeq0$（$56/56$）；D-302 分子非平方（$K_4$ 反例）。""")
if 'R1854（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1854-A/D-302**：$\\Phi=N/D^3$，$N=D(BB^\\prime+BE+B^\\prime E)+BB^\\prime E-AD^2\\succeq_{\\rm coeff}0$（$56/56$）——三事件不等式化为**多项式**系数不等式；'
        'D-302：分子**非**平方（$K_4$ 给 $t^3(48t^3+45t^2+12t+1)$、$K_{3,3}$ 与 Petersen 同），平方形态只到单圈层。\n')
if 'R1854-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
