
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for idx in [1543,1563,1564,1565,1566,1567,1568,1678,1709,1844,1851,1852,1853,1911,1912,2043,2059,2077,2085,2096,2187]:
    l=L[idx-1]
    print('---',idx,'pipes',l.count('|'),'len',len(l))
    print('HEAD',repr(l[:150]))
    print('TAIL',repr(l[-150:]))
