
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
print('=== line 1389 full ===')
print(L[1388])
print()
print('=== line 1406 (GAP-60) length', len(L[1405]))
print(L[1405][:600])
print('...')
print(L[1405][-600:])
print()
# table column consistency
i=0; probs=[]
while i < len(L):
    if L[i].startswith('|') and i+1<len(L) and set(L[i+1].replace('|','').replace('-','').replace(':','').strip())==set():
        hdr=L[i].count('|'); j=i
        while j<len(L) and L[j].startswith('|'):
            c=L[j].count('|')
            if c!=hdr: probs.append((j+1,hdr,c,L[j][:80]))
            j+=1
        i=j
    else: i+=1
print('=== table rows with column mismatch:',len(probs))
for p in probs[:25]: print(p[0],'hdr',p[1],'got',p[2],repr(p[3]))
