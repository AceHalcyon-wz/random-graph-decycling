
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
l=L[1388]
pos=[i for i,ch in enumerate(l) if ch=='$']
print('n dollars',len(pos))
spans=[]
for a,b in zip(pos[0::2],pos[1::2]):
    spans.append((a,b,l[a:b+1]))
long=[s for s in spans if len(s[2])>90]
print('long spans:',len(long))
for s in long: print(s[0],s[1],repr(s[2][:200]))
print('unpaired last:',pos[-1] if len(pos)%2 else None, repr(l[pos[-1]-80:]) if len(pos)%2 else '')
print()
print('=== appended GAP-60 text ===')
t=L[1405][2132:]
print('len',len(t))
for m in re.finditer(r'（\*\*R1\d{3}[^）]*', t):
    print(m.start(), repr(t[m.start():m.start()+50]))
