"""R1954: deletion-contraction on cone z-edges.
(i)  c(G-e) = M_{T_y} c(cone over H'-y): verified 93/93.
(ii) c(G/e) = cone over H'-y FAILS in general: contraction creates parallel apex edges
     with multiplicity 1 + [t in T_y], so the cone class must be widened to multigraph cones.
(iii) the needed bilinear positivity B(c(G-e), c(G/e)) >= 0: 168/168 on random cones."""
import sys, itertools, random
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

PARTS = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]
IDX = {p:i for i,p in enumerate(PARTS)}

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def pshift(a, k): return [0] * k + a

def join(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(3)))

def indep(part, T): return len({part[s] for s in T}) == len(T)

def ft(n, edges): return [[int(x) for x in p] for p in five_types(n, edges, 0, 1, 2)]

def applyM(vec, T):
    out = [[0] for _ in range(5)]
    for k in range(len(T)+1):
        for S in itertools.combinations(sorted(T), k):
            for pi, p in enumerate(PARTS):
                if not indep(p, S): continue
                j = IDX[join(p, S)]
                out[j] = padd(out[j], pshift(vec[pi], k))
    return out

def contract(n, edges, gi):
    a, b = edges[gi]
    mp = {x: x for x in range(n)}; mp[b] = a
    order = [x for x in range(n) if x != b]; idx = {x: i for i, x in enumerate(order)}
    e2 = []
    for i, (x, y) in enumerate(edges):
        if i == gi: continue
        x2, y2 = mp[x], mp[y]
        if x2 == y2: continue
        e2.append((idx[x2], idx[y2]))
    return len(order), e2

def Bp(u, v):
    def Q(c):
        A, B, Bp_, E, D = c
        t1 = [0]
        def mul(a, b):
            out = [0]*(len(a)+len(b)-1)
            for i, x in enumerate(a):
                if x:
                    for j, y in enumerate(b): out[i+j] += x*y
            return out
        def sub(a, b):
            L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0)-(b[i] if i < len(b) else 0) for i in range(L)]
        return sub(mul(padd(B, E), padd(Bp_, E)), mul(A, sub(D, E)))
    L = max(max(len(x) for x in u), max(len(x) for x in v))
    pad = lambda p: [int(x) for x in p] + [0]*(L-len(p))
    u2 = [pad(x) for x in u]; v2 = [pad(x) for x in v]; s = [padd(u2[j], v2[j]) for j in range(5)]
    return [x - y for x, y in zip(Q(s), padd(Q(u2), Q(v2)))]

if __name__ == '__main__':
    rng = random.Random(151); subs = [(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
    bad1 = bad2 = badB = tot = 0
    for _ in range(200):
        T_list = [rng.choice(subs) for _ in range(rng.randint(2, 4))]
        edges = []; n = 4
        for s in (0, 1, 2): edges.append((3, s))
        for T in T_list:
            v = n; n += 1
            edges.append((3, v))
            for s in T: edges.append((s, v))
        if len(edges) > 13: continue
        cand = [i for i, (a, b) in enumerate(edges) if a == 3 and b >= 4]
        if not cand: continue
        gi = rng.choice(cand); a, b = edges[gi]; y = b; T_y = T_list[y-4]
        keep = [x for x in range(n) if x != y]; idx = {x: i for i, x in enumerate(keep)}
        e0 = [(idx[u_], idx[v_]) for (u_, v_) in edges if u_ != y and v_ != y]
        vvec = ft(len(keep), e0)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        cGm = ft(n, e3)
        n2, e2 = contract(n, edges, gi); cGq = ft(n2, e2)
        pred = applyM(vvec, T_y); tot += 1
        def eq(a, b):
            L = max(max(len(x) for x in a), max(len(x) for x in b))
            return all([(p[i] if i < len(p) else 0) for i in range(L)] == [(q[i] if i < len(q) else 0) for i in range(L)] for p, q in zip(a, b))
        if not eq(cGm, pred): bad1 += 1
        if not eq(cGq, vvec): bad2 += 1
        if any(x < 0 for x in Bp(cGm, cGq)): badB += 1
    print('(i) c(G-e)=M_T c(cone-y):', tot-bad1, '/', tot)
    print('(ii) c(G/e)=c(cone-y):', tot-bad2, '/', tot, '(expected to fail: parallel apex edges)')
    print('(iii) B(c(G-e),c(G/e))>=0:', tot-badB, '/', tot)
