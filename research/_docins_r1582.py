
# -*- coding: utf-8 -*-
import io, os, shutil, time, json
P='随机图去环数.md'
d=json.load(open('research/_r1582_payload.json',encoding='utf-8'))
BT='§BT§'
def fx(x): return x.replace(BT, chr(96))
stamp=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1582_%s.md'%stamp)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def find(prefix):
    hit=[i for i,l in enumerate(L) if l.startswith(prefix)]
    assert len(hit)==1,(prefix,hit)
    return hit[0]
i=find('**审稿结论（R1579–R1581 里程碑）**')
L[i:i]=['']+[fx(b) for b in d['blocks']]+['']
i=find('| **GAP-60**'); L[i]=L[i].rstrip()+fx(d['gap'])
i=find('| R1581-A |'); L[i+1:i+1]=[fx(d['ledger'])]
i=find('| D-266 |'); L[i+1:i+1]=[fx(x) for x in d['appB']]
c=0
for a,b in d['idx']:
    for j,l in enumerate(L):
        if a in l: L[j]=l.replace(a,b); c+=1
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('idx',c,'bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
print('tabs',sum(1 for l in L if '\t' in l),'CR',sum(1 for l in L if '\r' in l))
for pref in ['**R1582-A','**审稿结论（R1582','| R1582-A |','| D-267 |','| D-268 |','| D-269 |']:
    print(pref,'->',[k+1 for k,l in enumerate(L) if l.startswith(pref)])
