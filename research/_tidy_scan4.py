
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
print('--- 1550-1570 ---')
for i in range(1549,1570): print(i+1, L[i].count('|'), L[i][:100])
print('--- 1675-1695 ---')
for i in range(1674,1696): print(i+1, L[i].count('|'), L[i][:100])
