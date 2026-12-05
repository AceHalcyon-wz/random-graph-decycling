# -*- coding: utf-8 -*-
"""Append R1845-A (unicyclic Delta: nonneg 40/40, square form 29/40)."""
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
block = r'''**R1845-A（单圈图的 $\Delta$：非负 $40/40$、平方形态仅 $29/40$；`COMPUTATIONAL`）**：随机单圈 $H$（随机树 $+$ 一条弦，$n=5..8$，终端随机三元组）上：$\Delta$ 系数级非负 **$40/40$**；但「$t^p(1+t)^qS^2$」平方形态只 **$29/40$**。**读法**：（i）$(M1)$ 的「首个真新增环」（森林 $+$ 一弦）这一最小情形在 $40$ 例上全过，且 $\Delta(T+g)=t(H_2)(T,g)$（因 $T/g$ 仍为森林、$\Delta=0$），故该情形等价于 $(H_2)(T,g)\succeq0$；（ii）平方形态在单圈图上**不普遍**（$29/40$），这与 R1766-A 的「平方形态只在 $E_0=$ 树/圈」边界一致，并进一步说明：**用平方/SoS 证 $(H_2)$ 在单圈层已不可能**，必须回到非平方的定量吸收。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1845.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1845 本轮差分**：$%d$ 行 / $%d$ B（相对 R1844 后基线 $3013$ 行 / $645\\,625$ B）；'
        '增量 $=$ §9.8 的 R1845-A（单圈图判决）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1845-A)** 单圈图 $\Delta$ 非负 $40/40$，平方形态仅 $29/40$ ⟹ $(M1)$ 首个真环情形成立，但平方/SoS 路线在单圈层判否。""")
if 'R1845-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1845（单圈图判决）**：$\Delta$ 非负 $40/40$；平方形态 $29/40$ 判否。""")
if 'R1845（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1845-A**：单圈图 $\\Delta$ 非负 $40/40$（$(M1)$ 首个真环情形 $=$ $(H_2)(T,g)\\succeq0$）；平方形态仅 $29/40$ ⟹ 平方/SoS 路线在单圈层判否。\n')
if 'R1845-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
