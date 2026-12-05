# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1869-A（$n\le10$ 的三门联测；`COMPUTATIONAL`）**：同一批随机实例（$n\in\{4,\dots,10\}$、$m\le\min\{n+4,14\}$、随机终端三元组、随机增边；森林枚举 $2^m$ 精确）上同时检验三条**系数级**陈述：
$$\Delta(H)\succeq0\ \ (0/300\ \text{违例});\qquad \Delta(H+g)-\Delta(H)\succeq0\ \ (0/290);\qquad \Phi(H,g)\succeq0\ \ (0/233).$$
$n=10$ 首次进入门内（此前 $\Delta$ 的门止于 $n\le9$ 的 $1249$ 对、$(M1)$ 止于 $n\le6$、$(BL)$ 止于 $n\le9$）。**意义**：三条陈述在 $n\le10$ 上**同时**零违例，且 $(BL)$ 的路线（R1861-A：$(BL)+$树闭式 $\Rightarrow\Delta\succeq0$）与直接路线互为对照——若未来某一层出现反例，可由这三门的差分定位到「是 $(BL)$ 错、还是归纳骨架错」。**局限**：随机采样、$m\le14$、非一致；不构成证明。
**门**：`r1869_wide_gate.py`。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1869.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1869 本轮差分**：%d 行 / %d B（相对 R1868 后基线 3212 行 / 690783 B）；增量 $=$ §9.8 的 R1869-A（$n\le10$ 三门联测）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1869-A)** $n\le10$ 三门联测零违例：$\Delta\succeq0$ $0/300$、$(M1)\succeq$ $0/290$、$(BL)\succeq$ $0/233$（同一批实例）。""")
if 'R1869-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1869（$n\le10$ 三门联测）**：`r1869_wide_gate.py`（$\Delta$ $0/300$、$(M1)$ $0/290$、$(BL)$ $0/233$）。"""
if 'R1869（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1869-A**：$n\le10$ 三门联测零违例（$\Delta\succeq0$ $0/300$、$(M1)\succeq$ $0/290$、$(BL)\succeq$ $0/233$）。\n')
if 'R1869-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
