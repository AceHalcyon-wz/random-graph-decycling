
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
def sec(i):
    cur=None
    for j in range(i,-1,-1):
        if L[j].startswith('## '): return L[j][:24]
    return '?'
longs=[(i,len(l)) for i,l in enumerate(L) if len(l)>700]
print('lines>700',len(longs),'bytes',sum(n for _,n in longs))
for i,n in sorted(longs,key=lambda x:-x[1])[:25]:
    print(i+1,n,'|',sec(i),'|',L[i][:110])
print('--- sections bytes in long lines ---')
import collections
c=collections.Counter()
for i,n in longs: c[sec(i)]+=n
for k,v in c.most_common(): print(k,v)
