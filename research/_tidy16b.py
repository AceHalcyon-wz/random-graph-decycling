
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split(chr(10))
A=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
B=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
body='\n'.join(L[:A])
rows=[]
for i,l in enumerate(L[A:B],start=A):
    if not l.startswith('| R'): continue
    cs=[c.strip() for c in l.strip().strip('|').split('|')]
    if cs[0]=='R': continue
    rows.append((i,cs))
print('data rows',len(rows))
inb=[cs[0] for i,cs in rows if body.count('**'+cs[0])>=1]
notinb=[cs[0] for i,cs in rows if body.count('**'+cs[0])==0]
print('in body',len(inb),'not in body',len(notinb))
print('not in body ids:',notinb)
# project
old=sum(len(L[i].encode('utf-8')) for i,cs in rows); new=0
for i,cs in rows:
    if body.count('**'+cs[0])>=1:
        nc='| '+cs[0]+' | '+cs[2]+' |'
    else:
        c=cs[1]
        if len(c)>120: 
            tt=c[:120]
            if tt.count('$')%2==1:
                j=tt.rfind('$'); tt=tt[:j] if j>0 else c
            c=tt.rstrip()+' …'
        nc='| '+cs[0]+' | '+c+' | '+cs[2]+' |'
    new+=len(nc.encode('utf-8'))
print('old',old,'new',new,'save',old-new)
