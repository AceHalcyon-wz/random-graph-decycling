
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
t=L[1405][2132:]
for a,b in [(160,180),(780,800),(1320,1345),(1578,1600),(1812,1835)]:
    print(a,b,repr(t[a:b]))
print('row1406 new tail', repr(L[1405][:2132][-80:]))
print('hdr 1700-1709:')
for i in range(1699,1710): print(i+1, L[i][:100])
