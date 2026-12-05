# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1906-A（队首动作 ③ 不是更弱的目标：它与 $(BL)$ 等价；`PROVED`-一行）**：R1897-A 把「$\mathrm{polar}(\delta,c')\succeq-2\Delta(H/g)$」列为独立靶，理由是"负部是双线性的、比 $(BL)$ 低一阶"。**这是错的**。由 R1864-A 的恒等式
$$\Phi=2\Delta(H/g)+\mathrm{polar}(\delta,c')\qquad(\delta=c-c'),$$
立即得 $\mathrm{polar}(\delta,c')\succeq-2\Delta(H/g)\iff\Phi\succeq0$——**两者逐字等价**，不存在"更弱"或"更有余量"的版本。故 $(BL)$ 的三条等价面（R1863-A 五项形、R1867-A 超加性、R1864-A 双线性拆分）**全部是同一个命题的改写**，任何"换一个面就有余量"的期望都应放弃。
**推论（对队首的修正）**：队首动作 ③ **作废**；剩余可行动作只有：①「两图 Schur 余」——需给出**新的**结构（$g$-分裂项如何把一般秩的计数嵌入两个 Schur 余），这是唯一可能绕开"等价改写"的方向；② 在 $2$-连通 $n=7$ 稀疏档上提取平方和 $\Delta=\sum_i t^{a_i}(1+t)^{b_i}P_i^2$ 的 $P_i$ 候选（纯实验，靠形态归纳）。
**一般教训**：一条恒等式若把两个待证不等式**精确互推**，则它不提供证明杠杆，只提供**表述**；判断"新靶"是否更弱的检据是：是否存在**不影响另一侧**的放宽（本例中 $2\Delta(H/g)$ 与 $\Phi$ 同为零阶量，无此放宽空间）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1906.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1906 本轮差分**：%d 行 / %d B（相对 R1905 后基线 3570 行 / 760953 B）；增量 $=$ §9.8 的 R1906-A（队首动作 ③ 与 $(BL)$ 等价，作废；三等价面均为改写）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1906-A)** 队首动作 ③（双线性靶）**与 $(BL)$ 等价**（$\Phi=2\Delta(H/g)+\mathrm{polar}(\delta,c')$ 故二者互推），**作废**；$(BL)$ 的三条等价面（五项形/超加性/双线性拆分）全是改写、不提供杠杆。剩余可行动作 $=$ 两图 Schur 余（需新结构）与 $n=7$ 平方和实验。""")
if 'R1906-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1906（双线性靶作废）**：$\mathrm{polar}(\delta,c')\succeq-2\Delta(H/g)\iff\Phi\succeq0$，与 $(BL)$ 等价。"""
if 'R1906（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1906-A**：队首动作 ③（双线性靶 $\mathrm{polar}(\delta,c\')\succeq-2\Delta(H/g)$）**与 $(BL)$ 逐字等价**（由 $\Phi=2\Delta(H/g)+\mathrm{polar}(\delta,c\')$）⟹ **作废**；$(BL)$ 的三等价面（五项形/超加性/双线性拆分）全是改写、不给杠杆。剩余：两图 Schur 余（需新结构）、$n=7$ 平方和形态实验。\n')
if 'R1906-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
