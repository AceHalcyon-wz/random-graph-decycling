
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
i=[k for k,l in enumerate(L) if l.startswith('| D-211 |')]
assert len(i)==1
r=L[i[0]]
assert '补偿与亏空之比=1.1113' in r
L[i[0]]=r.replace('补偿与亏空之比=1.1113','$补偿与亏空之比=1.1113',1)
print('line2064 dollars',L[i[0]].count('$'))
# appendix H
h=[k for k,l in enumerate(L) if l.startswith('## 附录 H')]
print('appendix H at',h[0]+1 if h else None)
for k in range(h[0], min(h[0]+30,len(L))):
    print(k+1, L[k][:130])
