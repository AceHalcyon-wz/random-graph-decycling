
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
l=L[1388]
print('=== 1389 context 280-370 ===')
print(repr(l[280:370]))
print('=== 1389 context 550-626 ===')
print(repr(l[550:]))
t=L[1405][2132:]
for key in ['（**R1569-H 增量**','**（R1576 增量）**','R1579–R1581 增量','R1582-A 增量','R1583-A 增量']:
    print(key, t.find(key))
print('tail of t:',repr(t[-120:]))
