
# -*- coding: utf-8 -*-
import io, collections
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
k=[i for i,l in enumerate(L) if l.startswith('**GAP-60 进展登记')][0]
print('--- GAP-60 row 1406 tail ---')
print(L[1405][-160:])
print('--- subsection bullets ---')
for j in range(k, k+14):
    l=L[j]
    if l.startswith('- '):
        print(j+1,'len',len(l),'|tail:',repr(l[-110:]))
        print('   head:',repr(l[:110]))
print('--- duplicate long lines ---')
c=collections.Counter(l for l in L if len(l)>60 and not l.startswith('|'))
dups=[(n,l[:80]) for l,n in c.items() if n>1]
print('dup long lines:',len(dups))
for d in dups[:8]: print(d[0],d[1])
print('--- lines with double separator ---')
print([ (i+1,L[i][:70]) for i in range(len(L)) if '||' in L[i] and L[i].startswith('|')][:6])
print('--- A.5 index ---')
for i,l in enumerate(L):
    if 'R1531–R158' in l or 'R1190–R158' in l: print(i+1,l[:140])
