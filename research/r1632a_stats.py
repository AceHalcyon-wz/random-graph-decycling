# r1631a_lean.py : LEAN exact PF/c1/anom enumerator + graph-level ring counts T3,T4,T5
# emits probe-compatible json (dict with n,G,rows) so r1629a-style geometry analysis globs it
# usage: r1632a_stats.py n G seed outjson [d] [swaps]  (adds T6, K4, BF, lam2, lamn)
import json, sys, time, itertools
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

def rings(n, edges):
    adj = [0]*n
    for (a, b) in edges: adj[a] |= 1<<b; adj[b] |= 1<<a
    bc = int.bit_count
    # triangles: each counted once via its smallest-labelled edge (u<v<w)
    T3 = 0
    for (u, v) in edges:
        c = adj[u] & adj[v] & ~((1<<(v+1))-1)
        T3 += bc(c)
    # K4 count via edges: 6 per K4
    k4six = 0
    for (u, v) in edges:
        C = adj[u] & adj[v]
        s = 0; rem = C
        while rem:
            lb = rem & (-rem); x = lb.bit_length()-1; rem ^= lb
            s += bc(adj[x] & C)
        k4six += s
    K4 = k4six // 6
    # 4-cycles: sum_{u<v} C(c_uv,2) counts each C4 twice (two opposite pairs), each K4 6 times as 'degenerate'
    pairs = 0
    for u in range(n):
        au = adj[u]
        for v in range(u+1, n):
            cuv = bc(au & adj[v])
            if cuv >= 2: pairs += cuv*(cuv-1)//2
    T4 = pairs//2 - 3*K4
    # 5-cycles: DFS paths of length 4, start = minimum label, divide by 2 (directions)
    T5 = 0
    for s in range(n):
        msk = ~((1<<s)-1)
        st = [(adj[s] & msk, 1<<s, 1)]
        while st:
            cand, vis, ln = st.pop()
            if ln == 4:
                T5 += bc(cand & adj[s])
                continue
            r = cand
            while r:
                lb = r & (-r); x = lb.bit_length()-1; r ^= lb
                st.append((adj[x] & msk & ~vis, vis | lb, ln+1))
    T5 //= 2
    # 6-cycles: DFS paths of length 5 with start = minimum label, divide by 2 (directions)
    T6 = 0
    for s in range(n):
        msk = ~((1<<s)-1)
        st = [(adj[s] & msk, 1<<s, 1)]
        while st:
            cand, vis, ln = st.pop()
            if ln == 5:
                T6 += bc(cand & adj[s])
                continue
            r = cand
            while r:
                lb = r & (-r); x = lb.bit_length()-1; r ^= lb
                st.append((adj[x] & msk & ~vis, vis | lb, ln+1))
    T6 //= 2
    # butterflies: pairs of triangles sharing an edge (K4 counted 6 times)
    BF = 0
    for (u, v) in edges:
        c = bc(adj[u] & adj[v])
        if c >= 2: BF += c*(c-1)//2
    return T3, T4, T5, K4, T6, BF

def scan(n, d, edges, k):
    adj = [0]*n
    for (a,b) in edges: adj[a] |= 1<<b; adj[b] |= 1<<a
    m = n - k
    bc = int.bit_count
    FULL = (1<<n) - 1
    X_raw = 0; X_pf = 0; X_c1 = 0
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
    rows = []; t0 = time.time()
    for gi in range(G):
        e = sample_dregular(n, d, rng, swaps)
        if e is None: continue
        Nr, c1, pf = scan(n, d, e, k)
        T3, T4, T5, K4, T6, BF = rings(n, e)
        import numpy as _np
        Amat = _np.zeros((n,n))
        for (a,b) in e: Amat[a,b]=1.0; Amat[b,a]=1.0
        ev = _np.linalg.eigvalsh(Amat)
        rows.append(dict(n=n, gi=gi, X_raw=Nr, X_pf=pf, X_c1=c1, T3=T3, T4=T4, T5=T5, T6=T6,
                         K4=K4, BF=BF, lam2=float(ev[-2]), lamn=float(ev[0])))
    secs = time.time()-t0
    res = dict(n=n, d=d, G=len(rows), rows=rows, secs=secs, seed=seed, swaps=swaps)
    EX = sum(r['X_raw'] for r in rows)/max(1,len(rows))
    expf = sum(r['X_pf'] for r in rows)/max(1,len(rows))
    print('n=%d d=%d G=%3d EX_raw=%10.2f EX_pf=%9.2f  %.1fs (%.2fs/g)'%(n,d,len(rows),EX,expf,secs,secs/max(1,len(rows))))
    if outjson:
        old = []
        try: old = json.load(open(outjson))
        except Exception: old = []
        if isinstance(old, dict): old = [old]
        old.append(res)
        json.dump(old, open(outjson,'w'))
    return res

if __name__=='__main__':
    n=int(sys.argv[1]); G=int(sys.argv[2]); seed=int(sys.argv[3]); out=sys.argv[4]
    d=int(sys.argv[5]) if len(sys.argv)>5 else 4
    sw=int(sys.argv[6]) if len(sys.argv)>6 else 800
    run(n,G,seed,d,sw,out)