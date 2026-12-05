
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split(chr(10))
A=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
B=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
rows=[(i,l) for i,l in enumerate(L[A:B],start=A) if l.startswith('| R')]
import collections
ids=[]
for i,l in rows:
    cs=[c.strip() for c in l.strip().strip('|').split('|')]
    ids.append(cs[0])
print('rows',len(ids))
print('sample ids',ids[:12],'...',ids[-6:])
body='\n'.join(L[:A])
pres=[(rid, body.count('**'+rid)) for rid in ids]
inbody=[r for r,c in pres if c>1]
print('ids occurring >1 in body:',len(inbody),'of',len(ids))
notin=[r for r,c in pres if c==1]
print('ids appearing exactly once in body (=only ledger):',len(notin))
print(notin[:40])
# projected: drop content where inbody>=2, else cap 100
old=sum(len(l.encode('utf-8')) for i,l in rows); new=0; saved=0
for (i,l),rid in zip(rows,ids):
    cs=[c.strip() for c in l.strip().strip('|').split('|')]
    content=cs[1]; status=cs[2]
    cnt=body.count('**'+rid)
    if cnt>=2: nc='| '+rid+' | '+status+' |'
    else:
        c=content if len(content)<=100 else content[:100].rstrip()+' …'
        nc='| '+rid+' | '+c+' | '+status+' |'
    new+=len(nc.encode('utf-8'))
print('old',old,'new',new,'save',old-new)
