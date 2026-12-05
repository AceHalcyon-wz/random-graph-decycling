import sys, itertools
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
graphs=set()
for p in itertools.permutations(range(n)):
    cyc=cycles_of(p)
    if any(len(c)<3 for c in cyc): continue
    graphs.add(frozenset(frozenset((c[i],c[(i+1)%len(c)])) for c in cyc for i in range(len(c))))
S=(0,1,2)
nc=sum(1 for E in graphs if all(frozenset((S[i],S[j])) in E for i in range(3) for j in range(i+1,3)))
print('Ncross(fixed 3-set triangle in complement)=',nc,' E_simple(C(8,3)*nc/3507)=%.8f'%(nc*56/len(graphs)))
