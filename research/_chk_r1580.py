
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('bytes',len(s.encode('utf-8')),'lines',len(L))
for pref in ['**R1579-A','**R1580-A','**R1580-B','**R1580-C','**R1581-A','**审稿结论（R1579','| R1579-A |','| R1580-A |','| R1580-B |','| R1580-C |','| R1581-A |','| **H-bs** |','| D-262 |','| D-263 |','| D-264 |','| D-265 |','| D-266 |']:
    hit=[i+1 for i,l in enumerate(L) if l.startswith(pref)]
    print(('OK ' if len(hit)==1 else 'BAD')+' '+pref+' -> '+str(hit))
i=[k for k,l in enumerate(L) if l.startswith('| **GAP-60**')][0]
print('GAP-60 line',i+1,'tail:',L[i][-160:])
for k,l in enumerate(L):
    if 'R1531–R1581' in l or 'R1190–R1581' in l:
        print('idx',k+1,':',l[:80])
j=[k+1 for k,l in enumerate(L) if l.count('$')%2==1]
print('odd-$ lines',j,'->',L[j[0]-1][:60] if j else '')
