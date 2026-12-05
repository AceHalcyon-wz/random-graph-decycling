# -*- coding: utf-8 -*-
"""Append R1824-A (value-level scan) and R1824-B (AD tool gap) + status refresh."""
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
block = r'''**R1824-A（$(H_2)$ 值级扫描扩边；`COMPUTATIONAL`）**：随机 $n=7..9$、$m\le15$ 的简单图上遍历全部相邻 $(e,f)$ 与全部干净 $g$（$g\cap\{u,v,w\}=\varnothing$），在 $t=1$ 与 $t=2$ 上以整数森林枚举直接求值：$3254$ 次求值**零负例**。合并 R1783-A 的 $584/584$ 与 R1822 的全多项式门，$(H_2)\ge0$ 的证伪窗口已推到 $n\le9$、$m\le15$、$t\in\{1,2\}$；仍非证明。脚本为临时穷举（同一整数枚举口径，见 `research/r1823_cross_pair.py` 的 `five_int`）。

**R1824-B（工具缺口：AD 四函数定理从未进入 $(H_2)$ 的证明带；GAP-96）**：本文的工具带（§3.6 的 M1–M14、E-14 的 Mason/ULC、R1211 的强 Rayleigh）在系数级均被判死或仅对拟阵成立；而 Kahn–Kalai 负相关的原始引擎 **Ahlswede–Daykin 四函数定理（AD）** 在全文**零次**作为 $(H_2)$ 工具出现。AD 的形态要求在一个分配格上找四个非负函数满足逐点不等式 $f_1(\sigma)f_4(\tau)\le f_2(\sigma\vee\tau)f_3(\sigma\wedge\tau)$，再取和；对森林族，格 $=$ 顶点分拆格，$\sigma(F)$ $=$ $F$ 的分量分拆，天然的候选是「分量细化 $\sigma$」的森林多项式和「至少连通 $\sigma$」的计数（$=Z_{G/\sigma}$）。$(H_2)$ 的四个因子 $z_{10},z_{01},z_{00},z_A$ 恰是这类和的交错组合（$z_{10}=Z_{G/uv}$、$z_{01}=Z_{G/vw}$、$z_{00}=Z_G$、$z_A$ 为 $\{u,v,w\}$ 全分离计数），故 AD 是本路线**唯一未被尝试**的经典工具。**首动作（下轮）**：在 $\{u,v,w\}$ 的分拆格（$5$ 元）上写出四个逐点函数，核验 AD 假设的命中率；若假设不成立，记录最小的逐点反例并将其定位为新的 no-go；若成立，$(H_2)\succeq0$ 由 AD 直接给出（且对任意 $t$ 成立，与系数级同强）。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1824.md' % stamp))
io.open(DOC, 'w', encoding='utf-8').write(s)

diff = ('\n\n**R1824 本轮差分**：$%d$ 行 / $%d$ B（相对 R1823 后基线 $2871$ 行 / $613\\,469$ B）；'
        '增量 $=$ §9.8 的 R1824-A/B（值级扫描扩边 $+$ AD 工具缺口 GAP-96）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1824-A/B)** $(H_2)$ 值级扫描 $3254$ 次（$n\le9,m\le15,t\in\{1,2\}$）零负例；'
       r'**工具缺口 GAP-96**：Ahlswede–Daykin 四函数定理（Kahn–Kalai 的原始引擎）在全文零次出现，'
       r'$(H_2)$ 的四因子恰为「分量细化/至少连通」型森林多项式的交错组合 ⟹ AD 是唯一未试的经典工具，首动作 $=$ 在 $\{u,v,w\}$ 分拆格上核验 AD 假设。')
if 'R1824-A/B' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = r'\n\n**R1824（值级扫描与 AD 工具缺口）**：整数枚举扫描 $3254$ 次零负例（$n\le9$、$m\le15$、$t\in\{1,2\}$）；GAP-96 $=$ Ahlswede–Daykin 四函数定理未进入 $(H_2)$ 证明带。'
if 'R1824（值级扫描' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')))
