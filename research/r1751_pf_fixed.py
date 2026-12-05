
import sys,random,itertools
sys.stdout.reconfigure(encoding='utf-8')
def cm_graph(n,d,rng):
    stubs=[v for v in range(n) for _ in range(d)]; rng.shuffle(stubs)
    edges=[]; adj=[[] for _ in range(n)]
    for i in range(0,len(stubs),2):
        a,b=stubs[i],stubs[i+1]; edges.append((a,b))
        adj[a].append(b); adj[b].append(a)
    return edges
def is_pf_edges(edges_tuple,A):
    A=set(A)
    sub=[(a,b) for (a,b) in edges_tuple if a in A and b in A]
    comp={}; 
    parent={v:v for v in A}
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    for a,b in sub:
        ra,rb=find(a),find(b)
        if ra!=rb: parent[ra]=rb
    for v in A: comp.setdefault(find(v),[0,0])[0]+=1
    for a,b in sub: comp[find(a)][1]+=1
    return all(e==v for v,e in comp.values()), len(sub)
def count_pf(n,d,rng,k,G):
    tot=0
    for _ in range(G):
        edges=cm_graph(n,d,rng)
        c=0
        for A in itertools.combinations(range(n),k):
            ok,e=is_pf_edges(edges,A)
            if ok: c+=1
        tot+=c
    return tot/G
rng=random.Random(999); d=4
for n,G in ((12,400),):
    k=2*n//3
    EX=count_pf(n,d,rng,k,G)
    print('CM direct MC (fixed self-loop counting): n=%d k=%d E[X_pf]=%.4f  (=> U_n=EX/E_raw_exact)'%(n,k,EX))
