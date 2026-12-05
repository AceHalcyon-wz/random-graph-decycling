
# -*- coding: utf-8 -*-
import io, re, shutil, time
P='随机图去环数.md'
bk='logs/backups/随机图去环数.md_pre_tidyfix_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bk)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
log=[]
# fix H-bq: insert pipe before the consequence
hits=[i for i,l in enumerate(L) if l.startswith('| **H-bq** |')]
assert len(hits)==1
r=L[hits[0]]
assert r.count('|')==3
assert '形状定理路线见 R1580-C' in r
L[hits[0]]=r[:-1].rstrip(' ')+' |'+' 形状定理路线见 R1580-C（$n\\le8$ 已闭合），不得把 $\\Delta\\equiv0$ 当已证引理引用 |'
log.append('H-bq pipes=%d'%L[hits[0]].count('|'))
# fix 补偿/亏空 phrase
n=0
for i,l in enumerate(L):
    if '补偿$/\\vert $亏空$\\vert $' in l:
        L[i]=l.replace('补偿$/\\vert $亏空$\\vert $','补偿与亏空之比'); n+=1
    elif '补偿$/' in l and '亏空' in l:
        log.append('CHECK line %d: %s'%(i+1,l[:160]))
log.append('phrase fixed %d'%n)
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('\n'.join(log))
# verification
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
odd=[(i+1,l[:80]) for i,l in enumerate(L) if l.count('$')%2==1]
print('VERIFY bytes=%d split=%d tabs=%d CR=%d odd_dollar=%d'%(len('\n'.join(L).encode('utf-8')),len(L),sum(l.count(chr(9)) for l in L),sum(l.count(chr(13)) for l in L),len(odd)))
for o in odd[:5]: print('ODD',o)
# table mismatch recount
i=0; probs=[]
while i<len(L):
    if L[i].startswith('|') and i+1<len(L) and set(L[i+1].replace('|','').replace('-','').replace(':','').strip())==set():
        hdr=L[i].count('|'); j=i
        while j<len(L) and L[j].startswith('|'):
            if L[j].count('|')!=hdr: probs.append((j+1,hdr,L[j].count('|'),L[j][:70]))
            j+=1
        i=j
    else: i+=1
print('table mismatches:',len(probs))
for p in probs[:12]: print(p)
# long lines
print('longest:',sorted([(len(l),i+1) for i,l in enumerate(L) if l.startswith('|')],reverse=True)[:3])
