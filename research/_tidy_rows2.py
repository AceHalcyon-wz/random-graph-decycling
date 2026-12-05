
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def show(idx, n=400):
    l=L[idx-1]; print('---',idx,'pipes',l.count('|'),'len',len(l)); print(l[:n]); print('...'); print(l[-n:])
for idx in [1543,2187]: show(idx,300)
print('=== spans with raw | in line 1406 ===')
l=L[1405]
for m in re.finditer(r'\$[^$]*\|[^$]*\$', l):
    print(repr(m.group(0))[:200])
print('=== GAP table region ===')
for i in range(1400,1420):
    print(i+1, L[i][:100])
