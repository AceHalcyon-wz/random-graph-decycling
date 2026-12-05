
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
print('bytes now',len(s.encode('utf-8')))
L=s.split('\n')
rows=[(i+1,l) for i,l in enumerate(L) if l.startswith('| GAP-44')]
print('rows',rows[0][0], len(rows))
r=rows[0][1]
print(repr(r[:400]))
idx=[k for k in range(len(r)) if r.startswith('| GAP-44',k)]
print('occurrences at',idx)
print(repr(r[idx[1]-30:idx[1]+120]) if len(idx)>1 else 'one only')
