# -*- coding: utf-8 -*-
"""Append R1839-A (block factorization of the single-graph Delta) + memory."""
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
block = r'''**R1839-A（单图 $\Delta$ 的块因子化：困难只剩 2-连通；`PROVED`-两行 $+$ 门）**：设 $H$ 以 $c$ 为割点分成 $B$ 与 $R=H-B$（共 $c$），森林多项式乘性 $Z(H)=Z(B)Z(R)$。
（i）**三终端全在 $B$ 内**：任意森林中 $u\sim v$ 的路径必在 $B$ 内，故 $C_{xy}(H)=C_{xy}(B)Z(R)$（$xy\in\{uv,vw,uw\}$）、$C_{uvw}(H)=C_{uvw}(B)Z(R)$，代入 R1826-A 得
$$\Delta(H)=Z(R)^2\,\Delta(B).$$
（ii）**三终端不全在同一块**：若 $u,v$ 不同块，则 $C_{uv}=C_{uvw}=0$，$\Delta=Z\,C_{uw}\succeq0$（$u,w$ 同块；否则 $\Delta=0$）。（iii）归纳即得：**$\Delta(H)\succeq0$ 对一切图 $\Longleftrightarrow$ 对一切 2-连通图**。**门**：$B=$ 三角、$R=$ 三角共割点，$\Delta(H)=\Delta(B)Z(R)^2$ 逐项成立（$\Delta(B)=t(1+t)$、$Z(R)=3t^2+3t+1$）；混合终端（$u,v\in B$、$w\in R$）给 $\Delta=t^2(1+t)(3t+1)(3t^2+3t+1)\succeq0$。**意义**：这把 R1832-A 的归纳与 R1789-B 的 $(H_2)$ 归约在**单图语言**里对齐——Lemma C 只需在 $\delta\ge2$ 且 2-连通的图上证（R1833-A 的叶边/桥在 2-连通图不存在，故 Lemma C 的残余恰是本题最硬的一块）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1839.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1839 本轮差分**：$%d$ 行 / $%d$ B（相对 R1838 后基线 $2979$ 行 / $637\\,965$ B）；'
        '增量 $=$ §9.8 的 R1839-A（单图 $\Delta$ 块因子化）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1839-A)** 单图 $\Delta$ 的块因子化：三终端同块 $\Rightarrow\Delta(H)=Z(R)^2\Delta(B)$；不全同块 $\Rightarrow\Delta=ZC_{uw}\succeq0$（或 $0$）⟹ **困难只剩 2-连通图**（与 R1789-B 在单图语言对齐）。""")
if 'R1839-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1839（单图 $\Delta$ 块因子化）**：同块 $\Delta(H)=Z(R)^2\Delta(B)$；混合终端 $\Delta=ZC_{uw}$ ⟹ 困难只剩 2-连通。""")
if 'R1839（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1839-A（单图 $\\Delta$ 块因子化）**：三终端同块 $\\Rightarrow\\Delta(H)=Z(R)^2\\Delta(B)$；不全同块 $\\Rightarrow\\Delta=ZC_{uw}\\succeq0$（或 $0$）'
        '⟹ **Kahn $k=2$ 的困难只剩 2-连通图**（与 R1789-B 对齐）。\n')
if 'R1839-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
