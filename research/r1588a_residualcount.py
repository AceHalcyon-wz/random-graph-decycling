
# -*- coding: utf-8 -*-
# R1588: size/structure of residual class (all non-terminal deg >=4) at level 4
import itertools, collections
def residual_profile(n, m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    cnt=0; prof=collections.Counter(); samples=[]
    for E in itertools.combinations(allE, m):
        deg=[0]*n
        for (a,b) in E: deg[a]+=1; deg[b]+=1
        if all(deg[z]>=4 for z in range(3,n)):
            cnt+=1
            ds=tuple(sorted(deg[3:])); ts=tuple(sorted(deg[:3]))
            prof[(ds,ts)]+=1
            if len(samples)<6: samples.append((E,ds,ts))
    return cnt, prof, samples
for (n,m) in [(5,6),(6,8)]:
    cnt,prof,samples=residual_profile(n,m)
    print('n,m',n,m,'residual count',cnt,'total',len(list(itertools.combinations([(i,j) for i in range(n) for j in range(i+1,n)],m))))
    for k,v in prof.most_common(10): print('   ',k,v)
    for s in samples[:3]: print('   sample',s)
