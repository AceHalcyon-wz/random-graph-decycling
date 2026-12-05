
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for i,l in enumerate(L):
    if l.startswith('| R1583-A') or l.startswith('| R1582-A') or l.startswith('| R1581-A'):
        print('LEDGER',i+1,l[:120])
print('--- 附录 D region header ---')
for i in range(2135,2155): print(i+1, L[i][:110])
print('--- A.5 index lines ---')
for i,l in enumerate(L):
    if 'R1190–R15' in l or ('R1531–R15' in l): print(i+1, l[:160])
