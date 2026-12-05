
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('tabs',sum(1 for l in L if chr(9) in l),'CR',sum(1 for l in L if chr(13) in l))
print('odd-$',[i+1 for i,l in enumerate(L) if l.count('$')%2])
bad=[];i=0
while i<len(L):
    if L[i].startswith('|'):
        j=i
        while j<len(L) and L[j].startswith('|'): j+=1
        h=L[i].count('|')
        for k in range(i,j):
            if L[k].count('|')!=h: bad.append((k+1,h,L[k].count('|')))
        i=j
    else: i+=1
print('table mismatch',len(bad),bad[:5])
paras=sorted(((len(l),i+1) for i,l in enumerate(L) if not l.startswith('|') and len(l)>700),reverse=True)
print('paras>700:',len(paras),'sum chars',sum(p[0] for p in paras))
for p in paras[:8]: print(p)
heads=[(i,l) for i,l in enumerate(L) if l.startswith('## ')]
for k,(i,l) in enumerate(heads):
    end=heads[k+1][0] if k+1<len(heads) else len(L)
    print('%6d B  %s'%(len('\n'.join(L[i:end]).encode('utf-8')),l[:40]))
