
# -*- coding: utf-8 -*-
import io, re, shutil, time
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for idx in [1578,1579,1580,1581,1582,1583,1693]:
    l=L[idx-1]
    print('---',idx,'pipes',l.count('|'))
    for i,ch in enumerate(l):
        if ch=='|' and i>0 and i<len(l)-1 and l[i-1] not in ' |' and l[i+1] not in ' |':
            print(' raw at',i,repr(l[max(0,i-70):i+70]))
