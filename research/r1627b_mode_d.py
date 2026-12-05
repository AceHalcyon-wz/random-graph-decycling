
# r1626g_mode.py : probe WHICH graph-level statistic drives the pf-count fluctuation.
# For each 4-regular graph: exact X_raw (#independent m-sets, m=n-k), X_pf (complement all-unicyclic),
# X_c1 (complement connected unicyclic), plus graph stats T3,T4,T5 and tail profile (mean/sd of e(A) over random k-sets).
import json, sys, time
from itertools import combinations

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def sample_dregular(n, d, rng, swaps):
    stubs = list(range(n)) * d
    edges = None
    for _ in range(300):
        perm = stubs[:]
        for i in range(len(perm) - 1, 0, -1):
            j = rng.below(i + 1); perm[i], perm[j] = perm[j], perm[i]
        ok = True; es = []; used = set()
        for i in range(0, len(perm), 2):
            a, b = perm[i], perm[i + 1]
            if a == b: ok = False; break
            key = (min(a, b), max(a, b))
            if key in used: ok = False; break
            used.add(key); es.append(key)
        if ok: edges = es; break
    if edges is None: return None
    m = len(edges); eset = set(edges)
    for _ in range(swaps):
        i = rng.below(m); j = rng.below(m)
        if i == j: continue
        (a, b) = edges[i]; (cc, dd) = edges[j]
        if len({a, b, cc, dd}) < 4: continue
        n1 = (min(a, cc), max(a, cc)); n2 = (min(b, dd), max(b, dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i] = n1; edges[j] = n2; eset.add(n1); eset.add(n2)
    return edges

def graph_stats(n, edges):
    adj = [0]*n
    for (a,b) in edges: adj[a] |= 1<<b; adj[b] |= 1<<a
    bc = int.bit_count
    T3 = 0
    for (a,b) in edges: T3 += bc(adj[a] & adj[b])
    T3 //= 3
    # 4-cycles: sum over unordered pairs of common-neighbour pairs
    T4 = 0
    for u in range(n):
        nb = [v for v in range(n) if (adj[u]>>v)&1]
        for i in range(len(nb)):
            for j in range(i+1,len(nb)):
                T4 += bc(adj[nb[i]] & adj[nb[j]])
    T4 //= 2   # each 4-cycle counted twice at opposite vertex pairs
    # 5-cycles: DFS paths of length 4 from each vertex back to it, /10
    T5 = 0
    for v0 in range(n):
        def dfs(v, depth, mask):
            nonlocal T5
            if depth == 4:
                if (adj[v]>>v0)&1: T5 += 1
                return
            w = adj[v] & ~mask
            while w:
                lb = w & (-w); u = lb.bit_length()-1; w ^= lb
                dfs(u, depth+1, mask | (1<<u))
        dfs(v0, 0, 1<<v0)
    T5 //= 10
    return T3, T4, T5, adj

def comps_of(mask, adj, n):
    # returns list of (size, edges) for induced subgraph on mask
    seen = 0; res = []
    for s in range(n):
        if not ((mask>>s)&1) or ((seen>>s)&1): continue
        stack=[s]; seen |= 1<<s; vs=[]; ecount=0
        while stack:
            v=stack.pop(); vs.append(v); w=adj[v]&mask; ecount += int.bit_count(w)
            while w:
                lb=w&(-w); u=lb.bit_length()-1; w^=lb
                if not ((seen>>u)&1): seen |= 1<<u; stack.append(u)
        res.append((len(vs), ecount//2))
    return res

def indep_sets_size(n, m, adj):
    """DFS enumerate independent sets of size exactly m (increasing index)."""
    out=[]
    order=list(range(n))
    def dfs(start, chosen, cnt):
        if cnt==m:
            out.append(chosen); return
        need=m-cnt
        for v in range(start, n-need+1):
            if chosen & adj[v]: continue
            dfs(v+1, chosen | (1<<v), cnt+1)
    dfs(0,0,0)
    return out

def run(n, G, seed, d=4, swaps=800, outjson=None, nrand=200):
    rng=Rng(seed); k=d*n//(2*d-2); m=n-k
    rows=[]
    t0=time.time()
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        T3,T4,T5,adj=graph_stats(n,e)
        sets=indep_sets_size(n,m,adj)
        X_raw=len(sets); X_pf=0; X_c1=0
        for B in sets:
            A=((1<<n)-1)^B
            comps=comps_of(A,adj,n)
            if all(sz==ed for sz,ed in comps):
                X_pf+=1
                if len(comps)==1: X_c1+=1
        # tail profile: e(A) over random k-sets (complement of random m-set)
        vals=[]
        for _ in range(nrand):
            S=0; t=set()
            while len(t)<m: t.add(rng.below(n))
            for v in t: S |= 1<<v
            A=((1<<n)-1)^S
            ec=0
            for v in range(n):
                if (A>>v)&1: ec += int.bit_count(adj[v]&A)
            vals.append(ec//2)
        mu=sum(vals)/len(vals); sd=(sum((x-mu)**2 for x in vals)/max(1,len(vals)-1))**0.5
        rows.append(dict(n=n,gi=gi,X_raw=X_raw,X_pf=X_pf,X_c1=X_c1,T3=T3,T4=T4,T5=T5,mu_e=mu,sd_e=sd))
    res=dict(n=n,d=d,G=len(rows),secs=time.time()-t0,rows=rows)
    print('n=%d G=%d done in %.1fs  mean X_raw=%.2f mean X_pf=%.2f'%(n,len(rows),res['secs'],sum(r['X_raw'] for r in rows)/len(rows),sum(r['X_pf'] for r in rows)/len(rows)))
    if outjson: json.dump(res,open(outjson,'w'))
    return res

if __name__=='__main__':
    n=int(sys.argv[1]); G=int(sys.argv[2]); seed=int(sys.argv[3])
    out=sys.argv[4] if len(sys.argv)>4 else 'logs/r1626g_n%d.json'%n
    d=int(sys.argv[5]) if len(sys.argv)>5 else 4
    run(n,G,seed,d=d,outjson=out)
