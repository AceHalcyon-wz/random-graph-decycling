
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
bk='logs/backups/随机图去环数.md_pre_tidypolish_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bk)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')

# 1. fix D-211 dangling dollar
i=[k for k,l in enumerate(L) if l.startswith('| D-211 |')]
assert len(i)==1
r=L[i[0]]
assert '补偿与亏空之比=1.1113' in r and r.count('$')%2==1
L[i[0]]=r.replace('补偿与亏空之比=1.1113','$补偿与亏空之比=1.1113',1)
print('D-211 dollars',L[i[0]].count('$'))

# 2. polish GAP-60 bullets: stray '）。' at end
k=[i for i,l in enumerate(L) if l.startswith('**GAP-60 进展登记')][0]
for j in range(k+1, min(k+20,len(L))):
    l=L[j]
    if l.startswith('- '):
        nl=l
        while nl.endswith('）。'): nl=nl[:-2]+'。'
        if nl.endswith('）'): nl=nl[:-1]
        if nl!=l:
            L[j]=nl; print('polished bullet at',j+1,'len',len(l),'->',len(nl))
# 3. stabilise governance row numbers
rowi=[i for i,l in enumerate(L) if l.startswith('| 2026-10-23 全文整理')][0]
orig='2285 → 2306 段 / 517942 → 519209 B'
for _ in range(4):
    s='\n'.join(L)
    newtxt='2285 → %d 段 / 517942 → %d B'%(len(L),len(s.encode('utf-8')))
    L[rowi]=L[rowi].replace(L[rowi].split('⑦ ')[1].split('，tabs')[0], newtxt)
    s2='\n'.join(L)
    if s2==s: break
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('governance row:',L[rowi][-120:])
# verify
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
odd=[i+1 for i,l in enumerate(L) if l.count('$')%2==1]
i=0; probs=[]
while i<len(L):
    if L[i].startswith('|') and i+1<len(L) and set(L[i+1].replace('|','').replace('-','').replace(':','').strip())==set():
        hdr=L[i].count('|'); j=i
        while j<len(L) and L[j].startswith('|'):
            if L[j].count('|')!=hdr: probs.append((j+1,hdr,L[j].count('|')))
            j+=1
        i=j
    else: i+=1
print('FINAL bytes=%d split=%d odd=%s tabs=%d CR=%d mismatch=%d'%(len(s.encode('utf-8')),len(L),odd,sum(l.count(chr(9)) for l in L),sum(l.count(chr(13)) for l in L),len(probs)))
