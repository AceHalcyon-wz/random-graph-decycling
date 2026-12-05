
# -*- coding: utf-8 -*-
import io, re, collections
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('bytes',len(s.encode('utf-8')),'split',len(L))
heads=[(i+1,l) for i,l in enumerate(L) if l.startswith('#')]
print('headings',len(heads))
for i,l in heads:
    if l.startswith('## ') or l.startswith('# '): print(i, l[:80])
print('--- odd-$ lines ---')
for i,l in enumerate(L):
    if l.count('$')%2==1: print(i+1, l[:160])
print('--- long lines > 2000 chars ---')
ls=[(len(l),i+1) for i,l in enumerate(L) if len(l)>2000]
print(sorted(ls,reverse=True)[:8])
print('--- table rows with odd pipe count (sample) ---')
bad=collections.Counter()
for i,l in enumerate(L):
    if l.startswith('|') and l.rstrip().endswith('|'):
        bad[l.count('|')]+=1
print(sorted(bad.items()))
