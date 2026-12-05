"""R2005: third mixed derivative of Delta in three distinct edge weights (SUP3).

For a polynomial of degree <=2 in each weight, the mixed third derivative at 0 equals
  (1/8) * sum_{signs} (prod signs) * Delta(s1,s2,s3).
Test sign coefficientwise on random small graphs.
"""
import sys, random, itertools
sys.path.insert(0, '.')
from hessian_1992 import _reduce, _pm
from b_c_structure import padd, psub

def forests_weighted3(nn, E, specials):
    """Z[(mask)] = poly in t with t^{|F|-popcount(mask)}."""
    m = len(E)
    sidx = {lab: i for i, lab in enumerate(specials)}
    Z = {}
    for mask_f in range(1 << m):
        par = list(range(nn))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        ok = True
        k = 0
        sm = 0
        for i in range(m):
            if (mask_f >> i) & 1:
                a, b, lab = E[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
                k += 1
                if lab in sidx:
                    sm |= (1 << sidx[lab])
        if not ok:
            continue
        key = sm
        if key not in Z:
            Z[key] = [0] * (m + 6)
        Z[key][k - bin(sm).count('1')] += 1
    return Z

def Z3(n, edges, specials, ws, contract=()):
    nn, E, _, _ = _reduce(n, edges, (), contract)
    Z = forests_weighted3(nn, E, specials)
    out = [0] * (len(edges) + 6)
    for mask, poly in Z.items():
        c = 1
        for i in range(3):
            if (mask >> i) & 1:
                c *= ws[i]
        if c == 0:
            continue
        for k, v in enumerate(poly):
            if v:
                out[k] += c * v
    return out

def Delta3(n, edges, ie, jf, specials, ws):
    Ze = Z3(n, edges, specials, ws, (ie,))
    Zf = Z3(n, edges, specials, ws, (jf,))
    Z0 = Z3(n, edges, specials, ws, ())
    Zef = Z3(n, edges, specials, ws, (ie, jf))
    num = psub(_pm(Ze, Zf), _pm(Z0, Zef))
    return num[2:]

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

def main():
    # sanity: single edge with special weight w -> Z = 1 + w
    n, edges = 2, [(0, 1)]
    z0 = Z3(n, edges, (0,), (0, 0, 0))
    z1 = Z3(n, edges, (0,), (1, 0, 0))
    print('sanity single edge Z(w=0)=%d Z(w=1)=%d' % (z0[0], z1[0]))
    rng = random.Random(112358)
    tot = ok = 0
    ex = []
    for trial in range(50):
        n, edges = rand_graph(rng)
        m = len(edges)
        if m < 5:
            continue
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
        if len(others) < 3:
            continue
        h = rng.sample(others, 3)
        acc = None
        for sg in itertools.product([1, -1], repeat=3):
            sgprod = sg[0] * sg[1] * sg[2]
            d = Delta3(n, edges, i, j, tuple(h), sg)
            term = [sgprod * x for x in d]
            acc = term if acc is None else padd(acc, term)
        assert all(x % 8 == 0 for x in acc)
        H = [x // 8 for x in acc]
        tot += 1
        if nonneg(H):
            ok += 1
        elif len(ex) < 4:
            ex.append((n, edges, (i, j), tuple(h), H[:8]))
    print('(SUP3) third mixed derivative: cases', tot, 'nonneg', ok)
    for e in ex:
        print(' fail:', e)

if __name__ == '__main__':
    main()
