
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
bk='logs/backups/随机图去环数.md_pre_tidyfix2_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bk)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
BT=chr(96)
fixed=[]
for idx in [1578,1579,1580,1581,1582,1583,1693]:
    i=idx-1; r=L[i]
    cells=r.split('|')
    if len(cells)!=6:  # '',c1,c2,c3,c4,''
        fixed.append(('skip',idx,len(cells))); continue
    new='|'+cells[1]+'|'+cells[2]+'|'+(cells[3].rstrip()+'；'+cells[4].strip())+'|'
    L[i]=new
    fixed.append((idx,r.count('|'),new.count('|')))
# compensation phrase
nph=0
for i,l in enumerate(L):
    if '补偿$/\\vert $亏空$\\vert ' in l:
        L[i]=l.replace('补偿$/\\vert $亏空$\\vert ','补偿与亏空之比'); nph+=1
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('merged:',fixed)
print('phrase fixed:',nph)
# verify
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
odd=sum(1 for l in L if l.count('$')%2==1)
i=0; probs=[]
while i<len(L):
    if L[i].startswith('|') and i+1<len(L) and set(L[i+1].replace('|','').replace('-','').replace(':','').strip())==set():
        hdr=L[i].count('|'); j=i
        while j<len(L) and L[j].startswith('|'):
            if L[j].count('|')!=hdr: probs.append((j+1,hdr,L[j].count('|'),L[j][:60]))
            j+=1
        i=j
    else: i+=1
print('VERIFY bytes=%d split=%d odd=%d tabs=%d mismatches=%d'%(len('\n'.join(L).encode('utf-8')),len(L),odd,sum(l.count(chr(9)) for l in L),len(probs)))
for p in probs[:6]: print(p)
print('longest table line:',max((len(l),i+1) for i,l in enumerate(L) if l.startswith('|')))
