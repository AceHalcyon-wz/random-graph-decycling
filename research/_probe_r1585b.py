
# -*- coding: utf-8 -*-
import io, os
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('has R1585-A:', 'R1585-A' in s)
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read().split('\n')
for i,l in enumerate(h):
    if 'corr' in l or 'TOT' in l or '优先' in l: print(i+1, l[:160])
