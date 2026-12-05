
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
l=L[1388]
pos=[i for i,ch in enumerate(l) if ch=='$']
print('=== spans with CJK ===')
for a,b in zip(pos[0::2],pos[1::2]):
    frag=l[a+1:b]
    if re.search(r'[\u4e00-\u9fff]', frag):
        print(a,b,repr(frag[:160]))
print('last dollar pos',pos[-1],'tail after:',repr(l[pos[-1]:]))
print()
t=L[1405][2132:]
print('=== GAP-60 appended segments ===')
for m in re.finditer(r'增量', t):
    s=max(0,m.start()-90); print(m.start(), repr(t[s:m.start()+30]))
