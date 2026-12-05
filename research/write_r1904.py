# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1904-A（具名稠密图的收口门：$190$ 例零违例；`GATE`）**：把五个具名稠密图（$K_5$、$K_6$、$K_{3,3}$、正八面体、Petersen）的**全部**终端三元组一次跑完：
$$K_5:\tbinom53=10;\quad K_6:\tbinom63=20;\quad K_{3,3}:\tbinom63=20;\quad \text{八面体}:20;\quad \text{Petersen}:\tbinom{10}3=120\quad\Rightarrow\quad 190\ \text{例},$$
$\Delta\succeq_{\rm coeff}0$ 违例 $\mathbf{0}$。五图覆盖的秩为 $K_5$（$m=10$、秩 $6$）、$K_6$（$m=15$、秩 $10$）、$K_{3,3}$（$m=9$、秩 $4$）、八面体（$m=12$、秩 $7$）、Petersen（$m=15$、秩 $6$）——即**稠密端**（含 $K_6$ 这一最大 $6$ 点图）在**全部** $120$ 个终端三元组上无违例。
**与穷举账本的关系**：$K_6$ 的 $20$ 例已在 R1894-A 的 $m=15$ 一档内（$m=15$ 只有 $K_6$ 一个图）；本轮的增量是 $K_5$（$m=10$，R1894-A 未覆盖 $n=5$ 的 $m=10$？——**已覆盖**，R1894-A 含 $n=5,m=10$ 的 $10$ 例）与 Petersen（$n=10$，穷举不可行）的 $120$ 例。故**真正新增的是 Petersen 的 $120$ 个终端三元组**：这是首个 $n=10$ 的**全三元组**覆盖（此前 Petersen 只测过个别三元组，如 R1858-A 的 $4$ 个）。
**门脚本**：五图 $\times$ 全三元组（$190$ 例，$0$ 违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1904.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1904 本轮差分**：%d 行 / %d B（相对 R1903 后基线 3551 行 / 756763 B）；增量 $=$ §9.8 的 R1904-A（五具名稠密图全三元组 $190$ 例，含 Petersen 全部 $120$ 个三元组）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1904-A)** 五具名稠密图（$K_5,K_6,K_{3,3},$八面体,Petersen）$\times$ **全部**终端三元组 $190$ 例：$\Delta\succeq_{\rm coeff}0$ 违例 $0$；其中 Petersen 的 $120$ 个三元组是首个 $n=10$ 的**全三元组**覆盖。""")
if 'R1904-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1904（具名稠密图收口）**：$190$ 例零违例；Petersen 全 $120$ 三元组。"""
if 'R1904（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1904-A**：五具名稠密图（$K_5,K_6,K_{3,3},$ 八面体、Petersen）$\times$ **全部**终端三元组 $190$ 例：$\Delta\succeq_{\rm coeff}0$ 违例 $0$；Petersen 的 $120$ 三元组是首个 $n=10$ **全三元组**覆盖。\n')
if 'R1904-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
