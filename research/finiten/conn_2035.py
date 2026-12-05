"""R2035: connection form of MTP.

Claim: with H = G-e-f (e=uv, f=vw),  Z = Z_H, R^{xy} = sum over forests of H that
connect x,y,  D = R^{uvw} = forests connecting all three,  one has identically
    Delta_ef(G) = R^{uv}_H R^{vw}_H + Z_H R^{uw}_H - 2 Z_H R^{uvw}_H .
Hence  MTP <=> R^{uv}R^{vw} + Z R^{uw} - 2 Z R^{uvw} >= 0 coefficientwise,
for ALL graphs H and ALL triples (u,v,w) of distinct vertices.
Also tests the candidate product inequality R^{uv}R^{vw}R^{uw} >= Z D^2.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import forests_masks, pmul_dict, psub_dict, delta_multivar

K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
P5 = [(0, 1), (1, 2), (2, 3), (3, 4)]
K5 = [(a, b) for a in range(5) for b in range(a + 1, 5)]


def conn_sums(n, edges, labels, slot, nvar, triples):
    """one pass: return dicts Z, R(tp) for tp in triples (tp = tuple of vertices)."""
    m = len(edges)
    out = {tp: defaultdict(int) for tp in triples}
    Zp = defaultdict(int)
    for mask in forests_masks(n, edges):
        key = [0] * nvar
        for i in range(m):
            if (mask >> i) & 1:
                key[slot[labels[i]]] += 1
        k = tuple(key)
        Zp[k] += 1
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        for tp in triples:
            for t in tp[1:]:
                if find(t) != find(tp[0]):
                    break
            else:
                out[tp][k] += 1
    return dict(Zp), {tp: dict(d) for tp, d in out.items()}


def conn_form_check(name, n, G, ie, jf, verbose=True):
    a_, b_ = G[ie]
    c_, d_ = G[jf]
    shared = list({a_, b_} & {c_, d_})
    if len(shared) != 1:
        return None
    v = shared[0]
    u = a_ if b_ == v else b_
    w = c_ if d_ == v else d_
    H = [e for i, e in enumerate(G) if i not in (ie, jf)]
    hidx = [i for i in range(len(G)) if i not in (ie, jf)]
    slot = {orig: k for k, orig in enumerate(hidx)}
    nv = len(hidx)
    triples = [(u, v), (v, w), (u, w), (u, v, w)]
    Zp, RS = conn_sums(n, H, hidx, slot, nv, triples)
    Ruv, Rvw, Ruw, D = RS[(u, v)], RS[(v, w)], RS[(u, w)], RS[(u, v, w)]
    A = pmul_dict(Ruv, Rvw)
    B = pmul_dict(Zp, Ruw)
    C = pmul_dict(Zp, D)
    rhs = {}
    for k in set(A) | set(B) | set(C):
        val = A.get(k, 0) + B.get(k, 0) - 2 * C.get(k, 0)
        if val:
            rhs[k] = val
    Dlt = delta_multivar(n, G, ie, jf)
    ok = (rhs == Dlt)
    L = pmul_dict(A, Ruw)
    R = pmul_dict(Zp, pmul_dict(D, D))
    diff = psub_dict(L, R)
    prod_ok = all(x >= 0 for x in diff.values())
    if verbose:
        print('%-8s (u,v,w)=(%d,%d,%d) H_m=%d id=%s negDelta=%d prodIneq=%s min=%d' %
              (name, u, v, w, len(H), ok, sum(1 for x in Dlt.values() if x < 0), prod_ok,
               min(diff.values()) if diff else 0), flush=True)
    return ok, prod_ok


if __name__ == '__main__':
    tests = [('K4', 4, K4, 0, 3), ('C4', 4, C4, 0, 1), ('K33', 6, K33, 0, 4),
             ('W4', 5, W4, 4, 5), ('P5', 5, P5, 0, 2), ('K5', 5, K5, 0, 1)]
    nid = np_ = 0
    for nm, n, E, ie, jf in tests:
        r = conn_form_check(nm, n, E, ie, jf)
        if r:
            nid += r[0]
            np_ += r[1]
    rng = random.Random(2035)
    okc = prodc = cnt = 0
    for trial in range(12):
        n = rng.randint(4, 7)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = min(len(allE), n + rng.randint(0, 2))
        E = allE[:m]
        adj = defaultdict(list)
        for i, (a, b) in enumerate(E):
            adj[a].append((i, b))
            adj[b].append((i, a))
        vs = [vv for vv in range(n) if len(adj[vv]) >= 2]
        if not vs:
            continue
        vv = rng.choice(vs)
        (i1, a1), (i2, a2) = rng.sample(adj[vv], 2)
        if a1 == a2:
            continue
        r = conn_form_check('rand%d' % trial, n, E, i1, i2)
        if r:
            cnt += 1
            okc += r[0]
            prodc += r[1]
    print('named id %d/%d prod %d/%d ; random id %d/%d prod %d/%d' %
          (nid, len(tests), np_, len(tests), okc, cnt, prodc, cnt), flush=True)
