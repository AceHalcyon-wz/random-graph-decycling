# -*- coding: utf-8 -*-
import io
P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
old = r'其纸面证明不在本会话交付范围内。主线回 $(U)$ 与 $(L)$ 的既有缺口。'
assert s.count(old) == 1, s.count(old)
s = s.replace(old, r'其纸面证明不在本会话交付范围内。主线回 $(U)$ 与 $(L)$ 的既有缺口。（Δ行 $+3$，ΔB $+1\,187$）')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
print('lines', s.count('\n'), 'bytes', len(s.encode('utf-8')),
      'pipes', s.count('|'), 'CR', s.count('\r'),
      'odd-dollar', sum(1 for L in s.split('\n') if L.count('$') % 2))
