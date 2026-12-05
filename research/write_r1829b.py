# -*- coding: utf-8 -*-
"""Append R1829-A (AM-GM route fails; three-event inequality) + status refresh."""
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
block = r'''**R1829-A（AM–GM 归约的数值判决；三事件不等式为一独立事实；D-298）**：由 R1826-A，$\Delta=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$。对 $t>0$ 用 AM–GM（两项均为计数 $\ge0$）：
$$\Delta\ \ge\ 2\sqrt{C_{uv}C_{vw}\cdot ZC_{uw}}-2ZC_{uvw}=2Z^{3/2}\Big[\sqrt{p_{uv}p_{vw}p_{uw}}-\sqrt{Z}\,p_{uvw}\Big],$$
故充分条件为 $p_{uv}p_{vw}p_{uw}\ge Z\,p_{uvw}^2$（$C$ 形：$C_{uv}C_{vw}C_{uw}\ge Z^2C_{uvw}^2$）。**数值判决**：随机 $n\in\{5,6\}$、$m\le9$、$t\in\{1,2,3\}$ 的 $7500$ 组中该充分条件**违反 $5814$ 次**（最小例：$6$ 点 $6$ 边、三元组 $(3,1,5)$、$t=1$：$23520<1115136$）——**D-298**：朴素 AM–GM 通道**不能**证明 Kahn；$\Delta$ 的正性确实依赖相关性结构而不仅是三个边际。**独立事实（较弱、但成立）**：三事件不等式 $p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$ 在 $9000$ 组上**零违反**；且对**树** $H$ 取 $r=t/(1+t)$ 后 $p_{uv}=r^{a}$、$p_{vw}=r^{b}$、$p_{uw}=r^{c}$、$p_{uvw}=r^{s}$（$a,b,c$ 为路径长、$s=(a+b+c)/2$ 为 Steiner 边数），两边都等于 $r^{a+b+c}$ ——**树族取等号**。**读法**：乘法型三事件不等式的正确强度应是 $p_{uvw}\le\sqrt{p_{uv}p_{vw}p_{uw}}$（树族等号），而非 AM–GM 所需的 $\sqrt Z$ 修正；后者判否说明把 $\Delta$ 拆成两正项的算术–几何平均会丢失 $Z$ 规模的余量。脚本为临时整数枚举（口径同 `research/r1823_cross_pair.py` 的 `five_int`）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1829.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1829 本轮差分**：$%d$ 行 / $%d$ B（相对 R1828 后基线 $2907$ 行 / $623\\,429$ B）；'
        '增量 $=$ §9.8 的 R1829-A（AM–GM 判否 D-298 $+$ 三事件不等式与树族等号）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1829-A/D-298)** 朴素 AM–GM 通道判否：充分条件 $p_{uv}p_{vw}p_{uw}\ge Zp_{uvw}^2$ 违反 $5814/7500$；'
       r'但较弱的三事件不等式 $p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$ 零违反（$9000$ 组）且**树族取等号**（$r=t/(1+t)$）。')
if 'R1829-A/D-298' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r'\n\n**R1829（AM–GM 判否与三事件不等式）**：充分条件 $C_{uv}C_{vw}C_{uw}\ge Z^2C_{uvw}^2$ 违反 $5814/7500$（D-298）；'
       r'$p_{uv}p_{vw}p_{uw}\ge p_{uvw}^2$ $9000$ 组零违反、树族等号。')
if 'R1829（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
