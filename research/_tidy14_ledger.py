
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
A=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
B=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
print('header lines:')
for i in range(A,A+8): print(i+1,'|',L[i][:160])
rows=[(i,l) for i,l in enumerate(L[A:B],start=A) if l.startswith('| R')]
print('rows',len(rows))
import collections
cnt=collections.Counter(l.count('|') for _,l in rows)
print('pipe counts',cnt)
# show rows with unusual pipe counts
for i,l in rows:
    if l.count('|')!=4: print('ODD',i+1,l.count('|'),l[:200])
# show content cell length distribution
import statistics
lens=[]
for i,l in rows:
    cs=[c.strip() for c in l.strip().strip('|').split('|')]
    if len(cs)>=3: lens.append(len(cs[1]))
print('content len: n',len(lens),'mean',round(statistics.mean(lens)),'max',max(lens),'>100',sum(1 for x in lens if x>100))
