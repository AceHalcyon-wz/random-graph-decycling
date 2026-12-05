
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
s0=io.open(P,'r',encoding='utf-8',newline='').read()
L=s0.split(chr(10))
A=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
B=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
body='\n'.join(L[:A])
BK='logs/backups/随机图去环数.md_pre_tidy7_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,BK)

def cap_math(c, cap):
    if len(c)<=cap: return c
    t=c[:cap]
    if t.count('$')%2==1:
        j=t.rfind('$'); t=t[:j] if j>0 else c[:cap]
    return t.rstrip()+' …'

n_drop=0; n_cap=0
for i in range(A,B):
    l=L[i]
    if not l.startswith('| R'): continue
    cs=[c.strip() for c in l.strip().strip('|').split('|')]
    if cs[0]=='R': continue
    if len(cs)!=3: continue
    rid,content,status=cs
    if body.count('**'+rid)>=1:
        L[i]='| '+rid+' | 见正文 | '+status+' |'; n_drop+=1
    else:
        c2=cap_math(content,120)
        if c2!=content: n_cap+=1
        L[i]='| '+rid+' | '+c2+' | '+status+' |'
# header note
for i in range(A,B):
    if L[i].strip()=='| R | 结论 | 状态 |':
        L[i]='| R | 结论（正文同名条目为唯一权威） | 状态｜脚本 |'
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('dropped',n_drop,'capped',n_cap)
print('POST bytes',len(s.encode('utf-8')),'split',len(L))
print('odd',[i+1 for i,l in enumerate(L) if l.count('$')%2==1])
print('tabs',sum(1 for l in L if chr(9) in l),'CR',sum(1 for l in L if chr(13) in l))
