
import sys,random,itertools
sys.stdout.reconfigure(encoding='utf-8')
def cm_graph(n,d,rng):
    stubs=[v for v in range(n) for _ in range(d)]; rng.shuffle(stubs)
    adj=[[] for _ in range(n)]
    for i in range(0,len(stubs),2):
        a,b=stubs[i],stubs[i+1]; adj[a].append(b); adj[b].append(a)
    return adj
def simple_graph(n,d,rng):
    while True:
        stubs=[v for v in range(n) for _ in range(d)]; rng.shuffle(stubs)
        edges=set(); ok=True
        for i in range(0,len(stubs),2):
            a,b=stubs[i],stubs[i+1]
            if a==b: ok=False;break
            e=(a,b) if a<b else (b,a)
            if e in edges: ok=False;break
            edges.add(e)
        if ok:
            adj=[[] for _ in range(n)]
            for a,b in edges: adj[a].append(b); adj[b].append(a)
            return adj
def is_pf(adj,A):
    S=set(A); e=0
    for v in A:
        for u in adj[v]:
            if u in S: e+=1
    e//=2
    # components via BFS
    seen=set(); comps=0
    for v in A:
        if v in seen: continue
        comps+=1; stack=[v]; seen.add(v)
        while stack:
            x=stack.pop()
            for y in adj[x]:
                if y in S and y not in seen: seen.add(y); stack.append(y)
    v_total=len(A)
    # pf iff every component unicyclic: e(comp)=v(comp) each. Compute per component.
    seen=set(); ok=True
    for v in A:
        if v in seen: continue
        stack=[v]; seen.add(v); cv=0; ce=0; nodes=[]
        while stack:
            x=stack.pop(); nodes.append(x)
            for y in adj[x]:
                if y in S:
                    ce+=1
                    if y not in seen: seen.add(y); stack.append(y)
        ce//=2
        if ce!=len(nodes): ok=False; break
    return ok
def count_pf(adj,n,k):
    c=0
    for A in itertools.combinations(range(n),k):
        if is_pf(adj,A): c+=1
    return c
rng=random.Random(31415); d=4
for n,G in ((12,400),):
    k=2*n//3
    for name,gen in (('CM',cm_graph),('simple',simple_graph)):
        Xs=[count_pf(gen(n,d,rng),n,k) for _ in range(G)]
        EX=sum(Xs)/G; EX2=sum(x*x for x in Xs)/G
        print('%s n=%d k=%d G=%d  E[X_pf]=%.3f  ratio_pf=%.5f'%(name,n,k,G,EX,EX2/EX**2))
