
import sys,random,itertools,time
sys.stdout.reconfigure(encoding='utf-8')
def simple_reg(n,d,rng):
    while True:
        stubs=[v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        edges=set(); ok=True
        for i in range(0,len(stubs),2):
            a,b=stubs[i],stubs[i+1]
            if a==b: ok=False;break
            e=(a,b) if a<b else (b,a)
            if e in edges: ok=False;break
            edges.add(e)
        if ok:
            adj=[set() for _ in range(n)]
            for a,b in edges: adj[a].add(b); adj[b].add(a)
            return adj
def count_indep(adj,n,m):
    cnt=0
    for B in itertools.combinations(range(n),m):
        s=set(B)
        if all(not (adj[v]&s) for v in B): cnt+=1
    return cnt
rng=random.Random(2024); d=4
for n,G in ((12,4000),(15,2500)):
    m=n//3; Xs=[]; t0=time.time()
    for _ in range(G):
        adj=simple_reg(n,d,rng); Xs.append(count_indep(adj,n,m))
    EX=sum(Xs)/G; EX2=sum(x*x for x in Xs)/G
    print('n=%d m=%d G=%d  E[X]=%.3f  E[X2]=%.1f  ratio=%.5f  (jackknife-ish sd of ratio via split)'%(n,m,G,EX,EX2,EX2/EX**2))
    h=G//2
    for part in (Xs[:h],Xs[h:]):
        e1=sum(part)/len(part); e2=sum(x*x for x in part)/len(part)
        print('    half: E=%.3f ratio=%.5f'%(e1,e2/e1**2))
