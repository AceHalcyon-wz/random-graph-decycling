# -*- coding: utf-8 -*-
"""Append R1855-A (N coefficientwise nonneg on named dense graphs)."""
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
block = r'''**R1855-A（$N\succeq_{\rm coeff}0$ 在稠密图上的门；`COMPUTATIONAL`）**：R1854-A 的 $N=D(BB'+BE+B'E)+BB'E-AD^2$ 在四个**具名稠密图**上亦系数级非负：
$$K_4:\ \deg N=6,\ \text{lead}=48;\quad K_{3,3}:\ \deg=12,\ \text{lead}=8748;\quad \text{Petersen}:\ \deg=24,\ \text{lead}=1.712\times10^{8};\quad K_4+\text{耳}:\ \deg=9,\ \text{lead}=660 .$$
结合 R1854-A 的随机 $56/56$，$N\succeq_{\rm coeff}0$ 的证伪窗口已达「随机 $n\le7$ $+$ 四个稠密 3-连通图」。**读法**：$N$ 的首项在 $K_{3,3}$（$8748$）与 Petersen（$1.7\times10^8$）上**远大于**线性规模，说明 $N$ 的正性不是「低阶现象」；同时 $N$ 的负项只有 $-AD^2$ 一项，故证明的靶是**单负项被三个乘积项逐壳支配**——与 R1831-A 的 $\Delta$ 同型但更高次。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1855.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1855 本轮差分**：$%d$ 行 / $%d$ B（相对 R1854 后基线 $3076$ 行 / $658\\,790$ B，队列改写后 $659\\,397$ B）；'
        '增量 $=$ §9.8 的 R1855-A（$N$ 的稠密图门）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1855-A)** $N\succeq_{\rm coeff}0$ 在 $K_4,K_{3,3},$Petersen、$K_4+$耳上成立（阶 $6/12/24/9$，首项 $48/8748/1.7\times10^8/660$）⟹ 正性非低阶现象。""")
if 'R1855-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1855（$N$ 的稠密图门）**：$K_4,K_{3,3},$Petersen、$K_4+$耳上 $N\succeq0$。""")
if 'R1855（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1855-A**：$N\\succeq_{\\rm coeff}0$ 在 $K_4$（阶 $6$，首项 $48$）、$K_{3,3}$（$12$，$8748$）、Petersen（$24$，$1.7\\times10^8$）、$K_4+$耳（$9$，$660$）上成立 ⟹ 正性非低阶现象。\n')
if 'R1855-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
