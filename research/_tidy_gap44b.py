
# -*- coding: utf-8 -*-
import io
L=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read().split('\n')
r=[l for l in L if l.startswith('| GAP-44')][0]
print(repr(r[40:90]))
parts=r.split('| GAP-44 |')
print(len(parts), [len(p) for p in parts])
for p in parts: print(repr(p[:80]),'...',repr(p[-40:]))
