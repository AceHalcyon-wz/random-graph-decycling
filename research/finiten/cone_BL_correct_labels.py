"""R1958: (BL) on cones and multigraph-cones with the contract-correct terminal labels.

Lemma: if g has exactly one terminal endpoint u, contracting g preserves the partition of
{u,v,w} (u* = image of u), so c(G/g) must be computed with the image triple (u*,v,w).
Using a naive relabel (v,w,u*) yields a different vector and can fake a negative Phi.
"""
import sys, random
sys.path.insert(0, '.')
from type_engine import five_types

def padd(a, b):
    L = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) for i in range(L)]

def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def pshift(a, k):
    return [0] * k + list(a)

def peq(a, b):
    L = max(len(a), len(b))
    for i in range(L):
        if (a[i] if i < len(a) else 0) != (b[i] if i < len(b) else 0):
            return False
    return True

def nonneg(a):
    return all(c >= 0 for c in a)

def Q(c):
    A, B, Bp, E, D = c
    return psub(padd(pmul(padd(B, E), padd(Bp, E)), [0]), pmul(A, psub(D, E)))

def ft(n, edges, u, v, w):
    return [[int(x) for x in p] for p in five_types(n, edges, u, v, w)]

def contract_img(n, edges, gi):
    a, b = edges[gi]
    mapping = list(range(n))
    mapping[b] = a
    order = [x for x in range(n) if x != b]
    idx = {x: i for i, x in enumerate(order)}
    e2 = []
    for i, (x, y) in enumerate(edges):
        if i == gi:
            continue
        x2, y2 = idx[mapping[x]], idx[mapping[y]]
        if x2 == y2:
            continue
        e2.append((x2, y2))
    return len(order), e2, [idx[mapping[x]] for x in range(n)]

def check_edge(n, edges, gi, u=0, v=1, w=2, naive=False):
    n2, e2, img = contract_img(n, edges, gi)
    e3 = [e for i, e in enumerate(edges) if i != gi]
    cH = ft(n, edges, u, v, w)
    cD = ft(n, e3, u, v, w)
    if naive:
        cC = ft(n2, e2, 0, 1, 2)
    else:
        cC = ft(n2, e2, img[u], img[v], img[w])
    dc = all(peq(cH[j], padd(cD[j], pshift(cC[j], 1))) for j in range(5))
    Phi = psub(psub(Q([padd(cH[j], cC[j]) for j in range(5)]), Q(cH)), Q(cC))
    dH, dD, dC = Q(cH), Q(cD), Q(cC)
    ident = peq(psub(padd(dH, pshift(dC, 2)), dD), pshift(Phi, 1))
    return Phi, dc, ident, cH, cD, cC

def simple_cone(T_list):
    n = 4 + len(T_list)
    edges = [(3, 0), (3, 1), (3, 2)]
    for j, T in enumerate(T_list):
        y = 4 + j
        edges.append((3, y))
        for s in T:
            edges.append((s, y))
    return n, edges

def mc_cone(mt, ys):
    """mt=(m0,m1,m2) apex-terminal multiplicities; ys=list of (m_y, {s: mult}) with m_y>=1."""
    n = 4 + len(ys)
    edges = []
    for s in (0, 1, 2):
        edges += [(3, s)] * mt[s]
    for j, (my, Tm) in enumerate(ys):
        y = 4 + j
        edges += [(3, y)] * my
        for s, mu in Tm.items():
            edges += [(s, y)] * mu
    return n, edges

def main():
    print('--- erratum instance: T=[(2,),(1,2),(1,)], g=(3,0) ---')
    n, edges = simple_cone([(2,), (1, 2), (1,)])
    gi = edges.index((3, 0))
    Phi, dc, ident, cH, cD, cC = check_edge(n, edges, gi)
    Phin, _, _, _, _, cCn = check_edge(n, edges, gi, naive=True)
    print('labels ok: dc', dc, 'ident', ident, 'Phi nonneg', nonneg(Phi))
    print('cC correct ', cC)
    print('cC naive   ', cCn)
    print('Phi correct', Phi)
    print('Phi naive  ', Phin)

    print('--- simple cones: all edges with <=1 terminal endpoint ---')
    rng = random.Random(211)
    subs = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
    tot = neg = badDC = badId = 0
    for _ in range(200):
        T_list = [rng.choice(subs) for _ in range(rng.randint(1, 3))]
        n, edges = simple_cone(T_list)
        for gi, (a, b) in enumerate(edges):
            if (a < 3) + (b < 3) > 1:
                continue
            tot += 1
            Phi, dc, ident, _, _, _ = check_edge(n, edges, gi)
            if not nonneg(Phi):
                neg += 1
            badDC += 0 if dc else 1
            badId += 0 if ident else 1
    print('edges', tot, 'Phi<0', neg, 'dc-fail', badDC, 'ident-fail', badId)

    print('--- multigraph cones (R1956-A class): all edges with <=1 terminal endpoint ---')
    tot = neg = badDC = badId = 0
    for _ in range(200):
        mt = (rng.randint(1, 2), rng.randint(0, 2), rng.randint(1, 2))
        ys = []
        for _ in range(rng.randint(1, 3)):
            T = rng.choice(subs)
            Tm = {s: rng.randint(1, 2) for s in T}
            ys.append((rng.randint(1, 2), Tm))
        n, edges = mc_cone(mt, ys)
        if len(edges) > 13:
            continue
        for gi, (a, b) in enumerate(edges):
            if (a < 3) + (b < 3) > 1:
                continue
            tot += 1
            Phi, dc, ident, _, _, _ = check_edge(n, edges, gi)
            if not nonneg(Phi):
                neg += 1
            badDC += 0 if dc else 1
            badId += 0 if ident else 1
    print('edges', tot, 'Phi<0', neg, 'dc-fail', badDC, 'ident-fail', badId)

if __name__ == '__main__':
    main()
