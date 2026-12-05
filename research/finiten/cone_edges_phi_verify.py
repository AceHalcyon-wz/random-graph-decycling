"""R1958 verification: correct terminal labels under contraction for cone y-terminal edges.

Conventions (doc 5.9, R1861-A/R1867-A):
  c(H) = c(H-g) + t c(H/g)  (componentwise, same terminal roles),
  Phi = Q(c(H)+c(H/g)) - Q(c(H)) - Q(c(H/g)),
  t*Phi = Delta(H) - Delta(H-g) + t^2 Delta(H/g).
Terminal roles in H/g are the images of (u,v,w) under the contraction map.
"""
import sys, random
sys.path.insert(0, '.')
from type_engine import five_types, delta_poly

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

def nonneg(a):
    return all(c >= 0 for c in a)

def Q(c):
    A, B, Bp, E, D = c
    return psub(padd(pmul(padd(B, E), padd(Bp, E)), [0]), pmul(A, psub(D, E)))

def ft(n, edges, u, v, w):
    return [[int(x) for x in p] for p in five_types(n, edges, u, v, w)]

def contract_full(n, edges, gi):
    """merge second endpoint into first; return (n', edges', img) with img[x] the new label of x."""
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

def phi_of(n, edges, gi, u=0, v=1, w=2):
    n2, e2, img = contract_full(n, edges, gi)
    e3 = [e for i, e in enumerate(edges) if i != gi]
    cH = ft(n, edges, u, v, w)
    cD = ft(n, e3, u, v, w)
    cC = ft(n2, e2, img[u], img[v], img[w])
    # deletion-contraction at vector level
    dc_ok = all(psub(cH[j], padd(cD[j], pshift(cC[j], 1))) == [0] * max(len(cH[j]), len(cD[j]) + len(cC[j])) for j in range(5))
    Phi = psub(psub(Q([padd(cH[j], cC[j]) for j in range(5)]), Q(cH)), Q(cC))
    tPhi = pshift(Phi, 1)
    dH = Q(cH); dD = Q(cD); dC = Q(cC)
    ident = psub(padd(dH, pshift(dC, 2)), dD)  # Delta(H)-Delta(H-g)+t^2 Delta(H/g)
    ident_ok = (psub(ident, tPhi) == [0] * max(len(ident), len(tPhi)))
    return Phi, dc_ok, ident_ok

def cone_graph(T_list):
    n = 4 + len(T_list)
    edges = [(3, 0), (3, 1), (3, 2)]
    for j, T in enumerate(T_list):
        y = 4 + j
        edges.append((3, y))
        for s in T:
            edges.append((s, y))
    return n, edges

def main(trials=200, seed=211):
    print('--- specific instance T=[(2,),(1,2),(1,)], edge (3,0) ---')
    n, edges = cone_graph([(2,), (1, 2), (1,)])
    gi = edges.index((3, 0))
    Phi, dc_ok, ident_ok = phi_of(n, edges, gi)
    print('edges', edges, 'g', edges[gi], 'dc', dc_ok, 'ident', ident_ok)
    print('Phi', Phi)
    print('Phi nonneg', nonneg(Phi))

    print('--- random cone ensemble, all edges with <=1 terminal endpoint ---')
    rng = random.Random(seed)
    subs = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
    tot = bad = badDC = badIdent = 0
    worst = None
    for _ in range(trials):
        T_list = [rng.choice(subs) for _ in range(rng.randint(1, 3))]
        n, edges = cone_graph(T_list)
        for gi, (a, b) in enumerate(edges):
            nterm = (a < 3) + (b < 3)
            if nterm > 1:
                continue
            tot += 1
            Phi, dc_ok, ident_ok = phi_of(n, edges, gi)
            if not dc_ok:
                badDC += 1
            if not ident_ok:
                badIdent += 1
            if not nonneg(Phi):
                bad += 1
                if worst is None:
                    worst = (T_list[:], edges[gi], Phi)
    print('total', tot, 'Phi<0', bad, 'dc-fail', badDC, 'ident-fail', badIdent)
    if worst:
        print('first worst', worst)

if __name__ == '__main__':
    main()
