# -*- coding: utf-8 -*-
"""Add theta item to §0.0 next actions."""
import io

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
old = '③ $(L)$ 的 $(BL)_1$ 电学带号和。'
assert s.count(old) == 1
new = ('③ $(L)$ 的 $(BL)_1$ 电学带号和；④ $\\theta$ 族 $T_{\\rm c}$ 的逐段枚举'
       '（三路径基例，$\\alpha=\\beta=\\gamma=1$ 已机检零负，待一般 $a,b,c$）。')
s = s.replace(old, new, 1)
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('ok', s.count('|'), s.count('$') % 2)
