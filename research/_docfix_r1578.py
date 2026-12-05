
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1578fix_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
# 1) move the errata from line 1337 (index 1336) to end of line 1339 (index 1338)
i=1336
mark='（**勘误（R1578-C，独立审计）**'
assert mark in L[i], L[i][-200:]
pos=L[i].index(mark)
errata=L[i][pos:]
assert errata.endswith('）')
L[i]=L[i][:pos]
assert L[i].endswith('故') or L[i].endswith('故'), repr(L[i][-40:])
L[1338]=L[1338]+errata
# 2) clean GAP-60 double punctuation
h=[k for k,l in enumerate(L) if l.startswith('| **GAP-60**')]
assert len(h)==1
L[h[0]]=L[h[0]].replace('证明仍缺。；R1578-A','证明仍缺。R1578-A')
out='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(out)
data=io.open(P,'r',encoding='utf-8',newline='').read()
lines=data.split('\n')
print('bytes',len(data.encode('utf-8')),'split',len(lines))
print('tabs',sum(1 for l in lines if chr(9) in l),'CR',sum(1 for l in lines if chr(13) in l))
odd=[i+1 for i,l in enumerate(lines) if l.count('$')%2==1]
print('odd',len(odd),odd[:6])
print('1337 tail:', lines[1336][-90:])
print('1339 tail:', lines[1338][-160:])
print('GAP tail:', lines[h[0]][-90:])
