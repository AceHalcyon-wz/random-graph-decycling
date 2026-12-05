# -*- coding: utf-8 -*-
import io
P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
old = r'（Δ行 $+9$，ΔB $+3\,740$）'
new = r'（Δ行 $+11$，ΔB $+4\,425$）'
print('count old', s.count(old))
if s.count(old) == 1:
    s = s.replace(old, new)
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
print('lines', s.count('\n'), 'bytes', len(s.encode('utf-8')))
print('marker ok', new in s)
