# -*- coding: utf-8 -*-
import io
P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
old = r'$\alpha\beta$ 项与 $Z_3$ 的耦合是本质的。脚本 `r2141_beta.py`。'
assert s.count(old) == 1, s.count(old)
s = s.replace(old, r'$\alpha\beta$ 项与 $Z_3$ 的耦合是本质的。脚本 `r2141_beta.py`（Δ行 $+5$，ΔB $+1\,710$）')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
print('lines', s.count('\n'), 'bytes', len(s.encode('utf-8')),
      'pipes', s.count('|'), 'CR', s.count('\r'),
      'odd-dollar', sum(1 for L in s.split('\n') if L.count('$') % 2))
