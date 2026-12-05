# -*- coding: utf-8 -*-
import io
P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
b0 = len(s.encode('utf-8'))
old = r'脚本 `r2137_path.py`、`r2137_ab2.py`、`r2137_hall2.py`、`r2137_gate.py`（research/finiten）。（Δ行 $+7$，ΔB $+2\,666$）'
new = (r'多重图稳健性（同轮）：五格族宽 $2$ 的桶级 Hall 在 $C_5+d$、$K_4+d$、$W_4+d$、$C_4+2d$、'
       r'$K_{3,3}+d$ 五个多重图上同样全过（含坏桶 $67$、$82$、$906$、$36$、$3\,657$；宽 $1$ 在 '
       r'$K_{3,3}+d$ 失败 $17$ 桶），故宽 $2$ 闭合不依赖简单性。脚本 `r2137_path.py`、'
       r'`r2137_ab2.py`、`r2137_hall2.py`、`r2137_gate.py`、`r2137_hall3.py`（research/finiten）。（Δ行 $+7$，ΔB $+2\,666$）')
assert s.count(old) == 1, s.count(old)
s = s.replace(old, new)
io.open(P, 'w', encoding='utf-8', newline='').write(s)
b1 = len(s.encode('utf-8'))
print('lines', s.count('\n'), 'bytes', b1, 'deltaB', b1 - b0)
print('pipes', s.count('|'), 'CR', s.count('\r'),
      'odd-dollar', sum(1 for L in s.split('\n') if L.count('$') % 2))
