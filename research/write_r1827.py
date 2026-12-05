# -*- coding: utf-8 -*-
"""Append R1827-A (negative correlation fails; Delta strictly weaker) + status refresh."""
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
block = r'''**R1827-A（加权森林测度上 $k=2$ 负相关为假：显式反例；`PROVED`-反例 $+$ 精确计数）**：取 $n=7$、$E_0=$ 八条边 $(1,2),(0,6),(1,3),(3,6),(0,5),(0,2),(3,4),(2,3)$，终端 $u=2$、$v=4$、$w=6$，$t=1$（即全部森林等权）。穷举 $2^8$ 个边子集得 $Z=208$、$C_{uv}=62$、$C_{vw}=56$、$C_{uw}=88$、$C_{uvw}=38$，五型 $(A,B,B',E,D)=(78,24,18,50,38)$。于是
$$\mathbb P(u\sim v)\,\mathbb P(v\sim w)=\frac{62\cdot56}{208^2}=0.0803<\frac{38}{208}=0.1827=\mathbb P(u\sim v,\ v\sim w),$$
即 $k=2$ 连通事件**正相关**（协方差缺陷 $C_{uv}C_{vw}-ZC_{uvw}=-4432$）；而同一图上 $\Delta=BB'+E(A+B+B'+E)-AD=5968>0$（两条公式互相印证）。**三个结论**：（i）「$k=2$ 负相关 $\Longleftrightarrow\Delta\succeq0$」的**反向蕴含为假**——$\Delta\succeq0$ 严格更弱，R1826-A(ii) 的余项 $Z\cdot\#\{u\sim w,\ v\ \text{分离}\}$ 正是补偿通道；故全文中一切把二者等价的表述（若有）须降为单向蕴含 $k=2\Rightarrow\Delta\succeq0$。（ii）以负相关/负相联/强 Rayleigh 为前提的路线在该测度上**前提即假**（与 E-14、R1211 的既有判死互相印证，且这次是测度层反例而非系数层）。（iii）$\Delta$ 靶的可证性获得机制解释：它容许正相关，只要求正相关不超过 $Z\cdot E$。**口径**：$t=1$ 是 $\Delta\succeq0$ 的一个特化；反例只否定负相关，不否定任何 $\Delta$ 结论。脚本为临时整数枚举（口径同 `research/r1823_cross_pair.py` 的 `five_int`）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1827.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1827 本轮差分**：$%d$ 行 / $%d$ B（相对 R1826 后基线 $2892$ 行 / $618\\,977$ B）；'
        '增量 $=$ §9.8 的 R1827-A（负相关反例 $+$ 单向蕴含修正）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1827-A)** 加权森林测度上 $k=2$ 负相关**为假**：$n=7$、$E_0$ 八边、$t=1$ 给 '
       r'$\mathbb P(u\sim v)\mathbb P(v\sim w)=0.0803<\mathbb P(\text{全连通})=0.1827$（缺陷 $-4432$），同一图 $\Delta=5968>0$ '
       r'$\Longrightarrow$ $\Delta\succeq0$ 严格弱于负相关（余项 $Z\cdot E$ 补偿），「等价」表述须降为单向；负相联/强 Rayleigh 路线在测度层前提即假。')
if 'R1827-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r'\n\n**R1827（$k=2$ 负相关反例）**：加权森林测度（$t=1$）上 $u\sim v$ 与 $v\sim w$ **正相关**（$n=7$，八边，'
       r'$0.0803<0.1827$，缺陷 $-4432$），同一图 $\Delta=5968>0$ ⟹ $\Delta\succeq0$ 严格更弱。')
if 'R1827（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
