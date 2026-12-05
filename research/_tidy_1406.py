
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
l=L[1405]
print('len',len(l),'pipes',l.count('|'))
print('pipe positions',[i for i,ch in enumerate(l) if ch=='|'])
for i,ch in enumerate(l):
    if ch=='|' and 0<i<len(l)-1 and l[i+1] not in ' |' and l[i-1] not in ' |':
        print('RAW pipe at',i,'context',repr(l[max(0,i-60):i+60]))
print('--- markers ---')
for m in re.finditer(r'R1\d{3}[A-Za-z\-]*\s*(?:增量|更新)|（\*\*R1\d{3}', l):
    print(m.start(), repr(l[m.start():m.start()+40]))
