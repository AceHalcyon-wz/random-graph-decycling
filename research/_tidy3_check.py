
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('tabs',sum(1 for l in L if chr(9) in l),'CR',sum(1 for l in L if chr(13) in l))
odd=[i+1 for i,l in enumerate(L) if l.count('$')%2]
print('odd-$ lines',odd)
# table column consistency per table block
bad=[]
i=0
while i<len(L):
    if L[i].startswith('|'):
        j=i
        while j<len(L) and L[j].startswith('|'): j+=1
        head=L[i].count('|')
        for k in range(i,j):
            if L[k].count('|')!=head:
                bad.append((k+1,head,L[k].count('|'),len(L[k])))
        i=j
    else: i+=1
print('table mismatch rows',len(bad))
for b in bad[:10]: print(b)
ids=['R%d'%k for k in range(1502,1584)]
txt=s
miss=[x for x in ['R1502','R1509','R1513','R1515','R1518','R1520','R1521','R1522','R1562','R1563','R1569','R1570','R1571','R1573','R1574','R1576','R1578','R1579','R1580','R1581','R1582','R1583'] if x not in txt]
print('milestone ids missing',miss)
# check paragraph lengths now
paras=[(len(l),i+1) for i,l in enumerate(L) if not l.startswith('|') and len(l)>1200]
print('paragraphs >1200 chars:',len(paras),'max',max(paras) if paras else None)
