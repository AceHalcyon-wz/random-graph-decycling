
# r1626h_lean.py : LEAN exact PF/c1/anom enumerator (independent-set DFS + fast component check).
# Emits far-compatible json so logs/r1624a_far*.json poolers pick it up.
# usage: r1626h_lean.py n G seed outjson [d] [swaps]
import json, sys, time
from math import comb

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

def scan(n, d, edges, k):
    """Return (X_raw, X_c1, X_pf) exactly:
       X_raw = #independent B (|B|=n-k);  X_pf = #B with complement all-unicyclic; X_c1 = #B with complement connected unicyclic."""
    adj = [0]*n
    for (a,b) in edges: adj[a] |= 1<<b; adj[b] |= 1<<a
    m = n - k
    bc = int.bit_count
    FULL = (1<<n) - 1
    X_raw = 0; X_pf = 0; X_c1 = 0
    # DFS over independent sets of size m
    stack = [(0, 0, 0)]
    while stack:
        start, chosen, cnt = stack.pop()
        if cnt == m:
            X_raw += 1
            A = FULL ^ chosen
            rem = A; comps = 0; ok = True
            while rem:
                lb = rem & (-rem); v = lb.bit_length()-1
                rem ^= lb; comps += 1
                comp = 1; degsum = 0
                st = [v]
                while st:
                    x = st.pop()
                    degsum += bc(adj[x] & A)
                    w = adj[x] & rem
                    while w:
                        l2 = w & (-w); u = l2.bit_length()-1; w ^= l2
                        rem ^= 1<<u; comp += 1; st.append(u)
                if degsum != 2*comp:
                    ok = False; break
            if ok:
                X_pf += 1
                if comps == 1: X_c1 += 1
            continue
        need = m - cnt
        for v in range(start, n - need + 1):
            if chosen & adj[v]: continue
            stack.append((v+1, chosen | (1<<v), cnt+1))
    return X_raw, X_c1, X_pf

def run(n, G, seed, d=4, swaps=800, outjson=None):
    rng = Rng(seed)
    k = n*d//(2*d-2) if (n*d) % (2*d-2) == 0 else (n*d)//(2*d-2)
    Ns=[]; c1s=[]; pfs=[]; t0=time.time()
    for gi in range(G):
        e = sample_dregular(n, d, rng, swaps)
        if e is None: continue
        Nr, c1, pf = scan(n, d, e, k)
        Ns.append(Nr); c1s.append(c1); pfs.append(pf)
    cnt = [[c, p-c, N-p] for N,c,p in zip(Ns,c1s,pfs)]
    EX = sum(Ns)/len(Ns)
    ratio = sum(x*x for x in Ns)/len(Ns)/EX**2
    res = dict(n=n, d=d, m=n-k, beta=k/n, G=len(Ns), EX=EX, ratio=ratio, excess=ratio-1,
               sqrtn_excess=(ratio-1)*(n**0.5), seed=seed, swaps=swaps,
               pg=dict(N=Ns, cnt=cnt), secs=time.time()-t0)
    print('n=%d d=%d m=%2d G=%3d EX=%10.2f ratio=%.6f excess=%+.5f  %.1fs'%(n,d,n-k,len(Ns),EX,ratio,ratio-1,res['secs']))
    if outjson:
        try: old=json.load(open(outjson))
        except Exception: old=[]
        old.append(res); json.dump(old, open(outjson,'w'))
    return res

if __name__=='__main__':
    n=int(sys.argv[1]); G=int(sys.argv[2]); seed=int(sys.argv[3]); out=sys.argv[4]
    d=int(sys.argv[5]) if len(sys.argv)>5 else 4
    sw=int(sys.argv[6]) if len(sys.argv)>6 else 800
    run(n,G,seed,d,sw,out)
