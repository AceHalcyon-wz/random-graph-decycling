# -*- coding: utf-8 -*-
"""Append R1825-A (naive AD substitution fails; D-297) + memory update."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
block = r'''**R1825-A（AD 的朴素代入即刻失败；D-297）**：取格 $=$ $\{u,v,w\}$ 的分拆格 $L$（$5$ 元），$n_\sigma=$「诱导分拆 $=\sigma$」的森林计数（含 $t^{|F|}$），并令 $f_1=n$、$f_4=n\cdot{\bf 1}[\sigma=\bot]$、$f_2=n\cdot{\bf 1}[u\nsim v]$、$f_3=n\cdot{\bf 1}[v\nsim w]$（此即 $z_{00},z_A,z_{10},z_{01}$ 的被加项）。AD 的逐点假设要求 $f_1(\sigma)f_4(\tau)\le f_2(\sigma\vee\tau)f_3(\sigma\wedge\tau)$；取 $\sigma=\{uv\vert w\}$、$\tau=\{u\vert vw\}$ 得 $\sigma\wedge\tau=\bot$、$\sigma\vee\tau=\top$，右端 $=0$（$\top$ 使 $u\sim v$、$v\sim w$），左端 $=n_\sigma n_\bot>0$（任何 $n\ge3$、$m\ge n$ 的图上 $n_\bot\ge1$、$n_{\{uv\vert w\}}$ 在某壳非零）⟹ **逐点假设在支撑层即失败**，D-297：AD 不能以「分离型指示 $\times$ 森林计数」直接作用。**可行修正（下轮）**：改用**上集**（至少连通）计数 $C_\sigma=$「每块连通」的森林计数，用 Möbius 反演把 $z_A=\sum_\sigma\mu(\bot,\sigma)C_\sigma$ 写回，再令 AD 的四个函数为 $C_\sigma$ 的组合；或改在**边子集布尔格**上取单调化函数。**意义**：把「AD 是否可用」从口号变为一条已判死的具体代入，省去后续重复尝试。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1825.md' % stamp))
io.open(DOC, 'w', encoding='utf-8').write(s)
diff = ('\n\n**R1825 本轮差分**：$%d$ 行 / $%d$ B（相对 R1824 后基线 $2877$ 行 / $615\\,498$ B）；'
        '增量 $=$ §9.8 的 R1825-A（AD 朴素代入判死，D-297）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8').write(s)

# memory
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
add = ('\n- **R1823/R1824/R1825 弧**：交叉配对判否（D-296：$X+Y$ 与 $X\'+Y\'$ 各 $85/85$，交叉配对 $81/85$）；'
       '$n=5$ 全图穷举 $7620$ 元组 $t=1$ 零反例；值级扫描 $3254$ 次（$n\\le9$、$m\\le15$、$t\\in\\{1,2\\}$）零负例；'
       '**GAP-96** $=$ Ahlswede–Daykin 四函数定理从未进入 $(H_2)$ 证明带；**R1825-A/D-297** $=$ AD 的朴素代入在支撑层即失败（$\\sigma=\\{uv|w\\},\\tau=\\{u|vw\\}$ 给 $\\sigma\\vee\\tau=\\top$ 使右端为 $0$），修正方向 $=$ 用上集计数 $C_\\sigma$ 或边子集布尔格。\n')
if 'R1825' not in m:
    m = m.rstrip('\n') + add + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; doc lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')))
