import numpy as np, itertools, random, sys, json

sys.path.insert(0, 'research/finiten')
from type_engine import five_types

def delta_of(n, edges, u, v, w):
    if n == 0:
        return np.array([0], dtype=np.int64)
    A, B, Bp, E, D = five_types(n, edges, u, v, w)
    def mul(a, b):
        return np.convolve(a, b)
    def sub(a, b):
        L = max(len(a), len(b))
        return np.pad(a, (0, L - len(a))) - np.pad(b, (0, L - len(b)))
    return sub(mul(A + Bp + E, A + B + E), mul(A, D - E))

def relabel(n, edges, keep):
    """drop vertices not in keep, reindex"""
    idx = {x: i for i, x in enumerate(keep)}
    return [(idx[a], idx[b]) for (a, b) in edges if a in idx and b in idx]

def diff_poly(n, edges, terms, x):
    """Delta(G) - Delta(G-x), coefficient array"""
    d0 = delta_of(n, edges, *terms)
    keep = [y for y in range(n) if y != x]
    e1 = relabel(n, edges, keep)
    t1 = tuple(keep.index(t) for t in terms)
    d1 = delta_of(n - 1, e1, *t1)
    L = max(len(d0), len(d1))
    return np.pad(d0, (0, L - len(d0))) - np.pad(d1, (0, L - len(d1)))

def check(n, edges, terms, label, out):
    bad = []
    for x in range(n):
        if x in terms:
            continue
        d = diff_poly(n, edges, terms, x)
        if np.any(d < 0):
            bad.append({'label': label, 'terms': list(terms), 'x': int(x), 'diff': d.tolist()})
    if bad:
        out.extend(bad)
    return bad

def main():
    out = []
    tested = 0

    # ---------- A: vertex-splitting identity (forest factorization) ----------
    # c(G+x+S) = sum_F t^|F| prod_C (1 + t |S cap C|) e_{tau(F)}
    from fractions import Fraction

    def factor_formula(n, edges, u, v, w, S, tval):
        """sum over forests F of G: t^|F| prod_C (1+t|S cap C|), five types"""
        m = len(edges); par = list(range(n))
        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]; a = par[a]
            return a
        A=B=Bp=E=D=0
        for mask in range(1 << m):
            par[:] = list(range(n)); ok = True; wt = 1
            for i in range(m):
                if (mask >> i) & 1:
                    a, b = edges[i]
                    ra, rb = find(a), find(b)
                    if ra == rb:
                        ok = False; break
                    par[ra] = rb; wt *= tval
            if not ok: continue
            comp = {}
            for y in range(n):
                comp.setdefault(find(y), []).append(y)
            for c in comp.values():
                wt *= (1 + tval * sum(1 for y in c if y in S))
            ru, rv, rw = find(u), find(v), find(w)
            if ru == rv and rv == rw: D += wt
            elif ru == rv: B += wt
            elif rv == rw: Bp += wt
            elif ru == rw: E += wt
            else: A += wt
        return A, B, Bp, E, D

    rng = random.Random(11)
    ident_ok = ident_tot = 0
    for _ in range(60):
        n = rng.choice([3, 4, 5, 6])
        pairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(0, min(len(pairs), 9))
        edges = rng.sample(pairs, m)
        u, v, w = rng.sample(range(n), 3)
        k = rng.randint(0, n)
        S = set(rng.sample(range(n), k))
        x = n
        e2 = edges + [(x, s) for s in S]
        eng = five_types(n + 1, e2, u, v, w)
        from fractions import Fraction as Fr
        tv = Fr(3, 2)
        def ev(p, tt):
            s = Fr(0)
            for c in reversed([int(z) for z in p]):
                s = s * tt + c
            return s
        got = [ev(p, tv) for p in eng]
        want = factor_formula(n, edges, u, v, w, S, tv)
        ident_tot += 1
        if got == list(want):
            ident_ok += 1
        else:
            print('IDENTITY FAIL', n, edges, (u, v, w), sorted(S), got, want)
    print('identity', ident_ok, '/', ident_tot)

    # ---------- B: structured monotonicity battery ----------
    def edges_path(k):
        return [(i, i + 1) for i in range(k - 1)]
    def edges_cycle(k):
        return [(i, (i + 1) % k) for i in range(k)]

    def add_x(n, edges, S):
        return edges + [(n, s) for s in S]

    # paths with terminals in all positions, x attached to all subsets of terminals
    for k in range(3, 9):
        E0 = edges_path(k)
        for terms in itertools.combinations(range(k), 3):
            for r in range(0, 4):
                for S in itertools.combinations(terms, r):
                    n = k + 1
                    total = add_x(k, E0, S)
                    tested += 1
                    check(n, total, terms, 'path%d' % k, out)
    # cycles
    for k in range(3, 9):
        E0 = edges_cycle(k)
        for terms in itertools.combinations(range(k), 3):
            for r in range(0, 4):
                for S in itertools.combinations(terms, r):
                    tested += 1
                    check(k + 1, add_x(k, E0, S), terms, 'cycle%d' % k, out)
    print('structured tested', tested, 'bad', len(out))
    for b in out[:10]:
        print(json.dumps(b)[:400])

    json.dump({'tested': tested, 'bad': out}, open('research/finiten/vertex_mono_structured.json', 'w'))

if __name__ == '__main__':
    main()
