# -*- coding: utf-8 -*-
"""Append R1823-A (cross-pairing no-go, D-296) and refresh status lines."""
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
block = r'''**R1823-A（交叉配对与 $n=5$ 穷举：对称化口径判否；D-296）**：把 R1822-B 的两半按 $e\leftrightarrow f$（即 $u\leftrightarrow w$）换向得 $X',Y'$，则 $(H_2)=X+Y=X'+Y'$。全多项式核验（随机 $n\le7$、干净 $g$，$85$ 例）：$X+Y\succeq0$ $85/85$、$X'+Y'\succeq0$ $85/85$，而两个**交叉**配对 $X+Y'\succeq0$ 与 $X'+Y\succeq0$ **各仅 $81/85$**——故 **D-296**：「把 $X$ 与另一侧的 $Y$ 交叉即得普遍不等式」不成立，R1822-B 的补偿必须在同一朝向下完成。$n=5$ 穷举（全部图的全部相邻 $(e,f)$ 与干净 $g$，$7620$ 个三元组）在 $t=1$ 上 $X\ge0$、$Y\ge0$、$X+Y\ge0$ **零反例** ⟹ 任一半的失败都需 $n\ge6$。脚本 `research/r1823_cross_pair.py`，落盘 `decycling_results/finiten/r1823_cross_pair.json`。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1823.md' % stamp))
io.open(DOC, 'w', encoding='utf-8').write(s)

diff = ('\n\n**R1823 本轮差分**：$%d$ 行 / $%d$ B（相对 R1822 后基线 $2867$ 行 / $612\\,488$ B）；'
        '增量 $=$ §9.8 的 R1823-A $+$ D-296；无删减。\n' % (s.count('\n') + 1, len(s.encode('utf-8'))))
assert 'R1823 本轮差分' not in s
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r'**(R1823-A/D-296)** 交叉配对判否：$X+Y\succeq0$ 与 $X\'+Y\'\succeq0$ 各 $85/85$，'
       r'但 $X+Y\succeq0$ 型交叉配对仅 $81/85$；$n=5$ 全图穷举（$7620$ 元组）$t=1$ 上 $X,Y,X+Y$ 零反例。')
if 'R1823-A/D-296' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = r'\n\n**R1823（交叉配对判否）**：`r1823_cross_pair.py`（$X+Y$ 与 $X^\prime+Y^\prime$ 各 $85/85$，交叉配对 $81/85$；$n=5$ 穷举 $7620$ 元组零反例；落盘 `finiten/r1823_cross_pair.json`）。'
if 'r1823_cross_pair' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')))
