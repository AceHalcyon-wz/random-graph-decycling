# -*- coding: utf-8 -*-
import io, os, shutil, time
BASE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(BASE); os.chdir(ROOT)
DOC='随机图去环数.md'
s=io.open(DOC,encoding='utf-8',newline='').read()
lines=s.split('\n')
def unbalanced(ls):
    return [(i,L) for i,L in enumerate(ls,1) if L.count('$')%2==1]
base_bad=[L for i,L in unbalanced(lines)]
print('before: lines',len(lines),'bytes',len(s.encode('utf-8')),'usd_unbalanced_n',len(base_bad))
def rd(f):
    return io.open(os.path.join(BASE,f),encoding='utf-8').read().rstrip('\n')
# block1: 4.5 paragraphs
blk1=rd('_blk_r1555.txt')
idx=[i for i,L in enumerate(lines) if L.startswith('### 4.6 拟阵口径')]
assert len(idx)==1, idx
pos=idx[0]; ins=pos
while lines[ins-1].strip()=='': ins-=1
new1=['']+blk1.split('\n')
lines=lines[:ins]+new1+lines[ins:]
print('4.5 insert at',ins+1,'added',len(new1))
# block2: GAP-72
gi=[i for i,L in enumerate(lines) if L.startswith('| GAP-72 |')]
assert len(gi)==1, gi
lines[gi[0]]=rd('_blk_r1555_gap.txt'); print('GAP-72 at',gi[0]+1)
# block3: H-be
hi=[i for i,L in enumerate(lines) if L.startswith('| **H-bd** |')]
assert len(hi)==1, hi
hnew=rd('_blk_r1555_hnote.txt').split('\n')
lines=lines[:hi[0]+1]+hnew+lines[hi[0]+1:]; print('H-be after',hi[0]+1)
# block4: ledger
li=[i for i,L in enumerate(lines) if L.startswith('| R1553-A |')]
assert len(li)==1, li
lnew=rd('_blk_r1555_ledger.txt').split('\n')
lines=lines[:li[0]+1]+lnew+lines[li[0]+1:]; print('ledger after',li[0]+1)
# block5: pitfalls
di=[i for i,L in enumerate(lines) if L.startswith('| D-223 |')]
assert len(di)==1, di
dnew=rd('_blk_r1555_pitf.txt').split('\n')
lines=lines[:di[0]+1]+dnew+lines[di[0]+1:]; print('pitfalls after',di[0]+1)
# block6: A.5 index
ai=[i for i,L in enumerate(lines) if L.startswith('| $(L)$ 计数与塌缩 |')]
assert len(ai)==1, ai
old=lines[ai[0]]; assert 'R1531–R1551' in old, old
lines[ai[0]]=old.replace('R1531–R1551','R1531–R1555'); print('A.5 at',ai[0]+1)
new_s='\n'.join(lines)
bad=unbalanced(lines)
print('after: lines',len(lines),'bytes',len(new_s.encode('utf-8')),'usd_unbalanced_n',len(bad))
assert len(bad)==len(base_bad) and set(L for i,L in bad)<=set(base_bad), [L for i,L in bad]
assert '\t' not in new_s and '\r' not in new_s
print('counts: R1554 head',sum(1 for L in lines if L.startswith('**R1554')),'R1555 head',sum(1 for L in lines if L.startswith('**R1555')))
print('ledger rows',sum(1 for L in lines if L.startswith('| R1554-') or L.startswith('| R1555-')))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(DOC, os.path.join(ROOT,'logs','backups','随机图去环数.md_pre_r1555_%s.md'%ts))
io.open(DOC,'w',encoding='utf-8',newline='\n').write(new_s)
print('WROTE backup_pre_r1555_'+ts)
