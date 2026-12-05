# -*- coding: utf-8 -*-
import io
P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
old = r'`r2139_arms.py`（research/finiten）。'
assert s.count(old) == 1, s.count(old)
s = s.replace(old, r'`r2139_arms.py`（research/finiten）。（Δ行 $+5$，ΔB $+1\,363$）')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
print('lines', s.count('\n'), 'bytes', len(s.encode('utf-8')),
      'pipes', s.count('|'), 'CR', s.count('\r'),
      'odd-dollar', sum(1 for L in s.split('\n') if L.count('$') % 2))
