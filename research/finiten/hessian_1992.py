"""R2002: Hessian (supermodularity) test for Delta_ef in two edge weights.

Delta(w1,w2) is multiaffine in the weights of h1,h2, so
  Hess = Delta(1,1) - Delta(1,0) - Delta(0,1) + Delta(0,0)
equals d^2 Delta / d w1 d w2 at 0 (other edges at weight t).
Test Hess >= 0 coefficientwise for random small graphs, e,f adjacent.
"""
import sys, random, itertools
sys.path.insert(0, '.')
from second_shell_electrical import forest_counts
from b_c_structure import padd, psub

def _reduce(n, edges, drop=(), contract=()):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in contract:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: k for k, v in enumerate(verts)}
    E = []
    for i, (a, b) in enumerate(edges):
        if i in drop or i in contract:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x != y:
            E.append((x, y, i))
    return len(verts), E, idx, find

def forests_weighted(nn, E, special):
    """Return dict (a,b)->poly over t: weight of forests, where edges in `special`
    (subset of edge labels) contribute w^a instead of t."""
    m = len(E)
    Z = {}
    for a in range(2):
        for b in range(2):
            Z[(a, b)] = [0] * (m + 4)
    for mask in range(1 << m):
        par = list(range(nn))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        ok = True
        k = 0
        aa = bb = 0
        for i in range(m):
            if (mask >> i) & 1:
                a, b, lab = E[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
                k += 1
        if not ok:
            continue
        for i in range(m):
            if (mask >> i) & 1 and E[i][2] in special:
                if E[i][2] == special[0]:
                    aa = 1
                else:
                    bb = 1
        Z[(aa, bb)][k - aa - bb] += 1
    return Z

def Zweighted(n, edges, special, w1, w2):
    nn, E, _, _ = _reduce(n, edges, (), ())
    Z = forests_weighted(nn, E, special)
    out = [0] * (len(edges) + 4)
    for (a, b), poly in Z.items():
        c = (w1 ** a) * (w2 ** b)
        if c == 0:
            continue
        for k, v in enumerate(poly):
            if v:
                out[k] += c * v
    return out

def Zc(n, edges, special, w1, w2, contract=()):
    nn, E, _, _ = _reduce(n, edges, (), contract)
    # labels preserved in E
    Z = forests_weighted(nn, E, special)
    out = [0] * (len(edges) + 4)
    for (a, b), poly in Z.items():
        c = (w1 ** a) * (w2 ** b)
        if c == 0:
            continue
        for k, v in enumerate(poly):
            if v:
                out[k] += c * v
    return out

def Delta(n, edges, ie, jf, special, w1, w2):
    Ze = Zc(n, edges, special, w1, w2, (ie,))
    Zf = Zc(n, edges, special, w1, w2, (jf,))
    Z0 = Zc(n, edges, special, w1, w2, ())
    Zef = Zc(n, edges, special, w1, w2, (ie, jf))
    # Delta = (1/t^2)(Ze*Zf - Z0*Zef)
    num = psub(_pm(Ze, Zf), _pm(Z0, Zef))
    return num[2:]

def _pm(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def nonneg(p):
    return all(x >= 0 for x in p)

def rand_graph(rng, nlo=5, nhi=6):
    n = rng.randint(nlo, nhi)
    e = []
    for v in range(1, n):
        e.append((rng.randrange(v), v))
    for _ in range(rng.randint(1, n)):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b:
            continue
        if (a, b) in e or (b, a) in e:
            continue
        e.append((a, b))
    return n, e

def sanity():
    import sympy as sp
    tt = sp.symbols('t')
    # single edge graph with special weight w: Z = 1 + w
    n, edges = 2, [(0, 1)]
    z00 = Zc(n, edges, (0,), 0, 0, ())
    z10 = Zc(n, edges, (0,), 1, 0, ())
    print('sanity single edge: Z(w=0)=[%d], Z(w=1)=%s' % (z00[0], z10[:3]))
    # triangle: Z(t)=1+3t+3t^2
    n, edges = 3, [(0, 1), (1, 2), (0, 2)]
    zt = Zc(n, edges, (0, 1), 0, 0, ())  # weights 0 for h1,h2 -> path
    print('sanity triangle minus two edges (single edge):', zt[:3])
    zall = Zc(n, edges, (0, 1), 0, 0, ())
    return

def main():
    sanity()
    rng = random.Random(171717)
    tot = ok = 0
    ex = []
    for trial in range(60):
        n, edges = rand_graph(rng)
        m = len(edges)
        # adjacent pair not touching vertex 0/1 only if possible
        pair = None
        for i in range(m):
            a, b = edges[i]
            for j in range(m):
                if j == i:
                    continue
                c, d = edges[j]
                if len({a, b} & {c, d}) == 1:
                    pair = (i, j)
                    break
            if pair:
                break
        if not pair:
            continue
        i, j = pair
        others = [x for x in range(m) if x not in pair]
        if len(others) < 2:
            continue
        # sample a few pairs h1,h2
        for _ in range(3):
            h1, h2 = rng.sample(others, 2)
            # mixed derivative at weights 0 for a polynomial quadratic in each
            # variable: (f(1,1)-f(1,-1)-f(-1,1)+f(-1,-1))/4
            dpp = Delta(n, edges, i, j, (h1, h2), 1, 1)
            dpm = Delta(n, edges, i, j, (h1, h2), 1, -1)
            dmp = Delta(n, edges, i, j, (h1, h2), -1, 1)
            dmm = Delta(n, edges, i, j, (h1, h2), -1, -1)
            H4 = psub(padd(dpp, dmm), padd(dpm, dmp))
            assert all(x % 4 == 0 for x in H4)
            H = [x // 4 for x in H4]
            tot += 1
            if nonneg(H):
                ok += 1
            elif len(ex) < 4:
                ex.append((n, edges, (i, j), (h1, h2), list(H)[:8]))
    print('Hessian of Delta: cases', tot, 'nonneg', ok)
    for e in ex:
        print(' fail:', e)

if __name__ == '__main__':
    main()
