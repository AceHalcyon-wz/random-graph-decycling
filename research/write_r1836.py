# -*- coding: utf-8 -*-
"""Append R1836-A (summed cross can be negative; D-300) + queue note."""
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
block = r'''**R1836-A（交叉部之和亦可负；D-300）**：把 R1835-A 的平均式按 R1834-A 拆开：
$$\sum_h\Xi_h=2\sum_h\Delta(H/h)+\sum_h\Xi_{{\rm cross},h}.$$
**数值**：$\sum_h\Xi_{{\rm cross},h}<0$ 在 $1200$ 次求和（$n\le7$、$m\le8$、$t\in\{1/2,1,2,3\}$）中 **$254$ 次**（例：$n=6$、八边、三元组 $(4,0,3)$、$t=1/2$ 给 $-441/64$）——**D-300**：平均式**同样不能**拆成「$2\sum\Delta(H/h)$」与「$\sum\Xi_{\rm cross}$」两块各自非负；正性来自前者对后者的**定量吸收**（与 R1832-A 的 Lemma C 同一机制，只是逐边换成求和）。**结论（本轮状态）**：Kahn $k=2$ 的点态证明归约到一个**愈弱愈难拆**的链条：Lemma C（逐边、系数级）$\supset$ 平均横截不等式（求和、点态）$\supset$ $\sum\Xi_{\rm cross}\succeq0$（已判否，D-300）。下轮只能直接攻前两条之一。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1836.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1836 本轮差分**：$%d$ 行 / $%d$ B（相对 R1835 后基线 $2963$ 行 / $634\\,627$ B）；'
        '增量 $=$ §9.8 的 R1836-A（D-300）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1836-A/D-300)** $\sum_h\Xi_{{\rm cross},h}<0$ $254/1200$ ⟹ 平均式也不能拆；正性全靠 $2\sum_h\Delta(H/h)$ 的定量吸收。""")
if 'R1836-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1836（D-300）**：$\sum_h\Xi_{{\rm cross},h}$ 可负（$254/1200$）；平均式不能拆。""")
if 'R1836（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
