
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split(chr(10))
def trunc(cell, cap):
    if len(cell)<=cap: return cell
    cut=None
    for sep in ['；','。','，','、',' ']:
        pos=cell.rfind(sep,0,cap)
        if pos>cap*0.5: cut=pos; break
    if cut is None: cut=cap
    t=cell[:cut+1]
    if t.count('$')%2==1:
        j=t.rfind('$')
        if j>0: t=t[:j]
        else: return cell[:cap]
    return t.rstrip()+' …'
def project(rows, caps):
    old=sum(len(r.encode('utf-8')) for r in rows); new=0
    for r in rows:
        cs=[c.strip() for c in r.strip().strip('|').split('|')]
        n=len(caps)
        cs=(cs+['']*n)[:n]
        nc=[trunc(c,caps[i]) for i,c in enumerate(cs)]
        new+=len(('| '+' | '.join(nc)+' |').encode('utf-8'))
    return old,new
A=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
B=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
C=next(i for i,l in enumerate(L) if l.startswith('## 附录 C'))
led=[l for l in L[A:B] if l.startswith('| R')]
print('ledger', project(led,[24,80,60]))
Brows=[l for l in L[B:C] if l.startswith('| D-')]
for caps in ([24,150,70],[24,120,60]):
    print('appB',caps, project(Brows,caps))
a=next(i for i,l in enumerate(L) if l.startswith('## 12.')); bb=A
Hrows=[l for l in L[a:bb] if l.startswith('| **H-')]
print('Hrows',len(Hrows),project(Hrows,[24,110,70]))
c=next(i for i,l in enumerate(L) if l.startswith('## 10.')); d=next(i for i,l in enumerate(L) if l.startswith('## 11.'))
G=[l for l in L[c:d] if l.lstrip().startswith('| **GAP-') or l.lstrip().startswith('| GAP-')]
print('GAP',len(G),project(G,[26,120,60,60]))
