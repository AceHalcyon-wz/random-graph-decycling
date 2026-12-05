
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
print('--- around 2170-2195 ---')
for i in range(2169,2195): print(i+1, L[i][:110])
print('--- around 1665-1672 (硬伤 header) ---')
for i in range(1664,1673): print(i+1, L[i][:110])
print('--- ledger R1583-A full ---')
for i,l in enumerate(L):
    if l.startswith('| R1583-A'): print(i+1, l)
