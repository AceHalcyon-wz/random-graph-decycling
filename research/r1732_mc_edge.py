
import sys,random,math,itertools
sys.stdout.reconfigure(encoding='utf-8')
def random_reg(n,d,rng,max_swap=None):
    while True:
        stubs=[v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        edges=set(); ok=True
        for i in range(0,len(stubs),2):
            a,b=stubs[i],stubs[i+1]
            if a==b: ok=False;break
            e=(min(a,b),max(a,b))
            if e in edges: ok=False;break
            edges.add(e)
        if ok: break
    adj=[set() for _ in range(n)]
    for a,b in edges: adj[a].add(b); adj[b].add(a)
    # swap chain to randomize
    el=list(edges); m=len(el)
    for _ in range(20*n*m):
        i,j=rng.randrange(m),rng.randrange(m)
        if i==j: continue
        (a,b),(c,e)=el[i],el[j]
        if len({a,b,c,e})<4: continue
        if b==c or a==e: 
            # swap differently
            pass
        # try (a,c),(b,e)
        if c in adj[a] or e in adj[b]: 
            cand=[(a,c),(b,e)]
        else:
            cand=[(a,c),(b,e)]
        if rng.random()<0.5: cand=[(a,e),(b,c)]
        x,y=cand[0]; u,v=cand[1]
        if x==y or u==v: continue
        if y in adj[x] or v in adj[u]: continue
        if {x,y}=={u,v}: continue
        adj[a].discard(b); adj[b].discard(a); adj[c].discard(e); adj[e].discard(c)
        adj[x].add(y); adj[y].add(x); adj[u].add(v); adj[v].add(u)
        el[i]=(min(x,y),max(x,y)); el[j]=(min(u,v),max(u,v))
    return adj
def count_indep_sets(adj,n,m):
    # count m-subsets independent
    cnt=0
    verts=range(n)
    for B in itertools.combinations(verts,m):
        s=set(B); ok=True
        for v in B:
            if adj[v] & s: ok=False;break
        if ok: cnt+=1
    return cnt
rng=random.Random(12345)
d=4
for n in (12,15,18):
    m=n*1//3
    k=n-m
    G=400 if n<=15 else 200
    Xs=[]
    for _ in range(G):
        adj=random_reg(n,d,rng)
        Xs.append(count_indep_sets(adj,n,m))
    EX=sum(Xs)/G; EX2=sum(x*x for x in Xs)/G
    print('n=%d m=%d graphs=%d  E[X]=%.3f E[X2]=%.1f  ratio=%.5f  (per-graph E[X] mean %.3f)'%(n,m,G,EX,EX2,EX2/EX**2,EX))
