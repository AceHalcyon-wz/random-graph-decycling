import sys, itertools, math
sys.stdout.reconfigure(encoding='utf-8')
n=8
def cycles_of(p):
    seen=[False]*n; cyc=[]
    for i in range(n):
        if not seen[i]:
            c=[]; j=i
            while not seen[j]:
                seen[j]=True; c.append(j); j=p[j]
            cyc.append(c)
    return cyc
graphs={}
for p in itertools.permutations(range(n)):
    cyc=cycles_of(p)
    if any(len(c)<3 for c in cyc): continue
    E=frozenset(frozenset((c[i],c[(i+1)%len(c)])) for c in cyc for i in range(len(c)))
    graphs[E]=1
print('2-regular labeled graphs on 8 vertices =',len(graphs))
tot=0
for E in graphs:
    tri=sum(1 for S in itertools.combinations(range(n),3)
            if frozenset((S[0],S[1])) in E and frozenset((S[1],S[2])) in E and frozenset((S[0],S[2])) in E)
    tot+=tri
print('E_simple[X_3] (5,8) = %.8f  (DP 0.191617)'%(tot/len(graphs)))
S=[0,1,2]
nc=sum(1 for E in graphs if not any(frozenset((S[i],S[j])) in E for i in range(3) for j in range(i+1,3)))
print('Ncross(fixed 3-set indep)=',nc,' E_simple=%d/3507*56=%.8f'%(nc,nc/len(graphs)*56))
