
# -*- coding: utf-8 -*-
import io,shutil,time,json
P='随机图去环数.md'
d=json.load(open('research/_r1583_payload.json',encoding='utf-8'))
def fx(x): return x.replace('§BT§', chr(96))
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1583_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def find(p):
    h=[i for i,l in enumerate(L) if l.startswith(p)]
    assert len(h)==1,(p,h)
    return h[0]
i=find('**审稿结论（R1582 里程碑）**')
L[i:i]=['']+[fx(b) for b in d['blocks']]+['']
i=find('| **GAP-60**'); L[i]=L[i].rstrip()+fx(d['gap'])
i=find('| R1582-A |'); L[i+1:i+1]=[fx(d['ledger'])]
i=find('| D-269 |'); L[i+1:i+1]=[fx(x) for x in d['appB']]
c=0
for a,b in d['idx']:
    for j,l in enumerate(L):
        if a in l: L[j]=l.replace(a,b); c+=1
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('idx',c,'bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
print('tabs',sum(1 for l in L if '\t' in l),'CR',sum(1 for l in L if '\r' in l))
for p in ['**R1583-A','| R1583-A |','| D-270 |']:
    print(p,'->',[k+1 for k,l in enumerate(L) if l.startswith(p)])
