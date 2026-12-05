# -*- coding: utf-8 -*-
"""R2166-A probe: DC-cross B(z(H-e), z(H/e)) >= 0.

Battery: exhaustive n<=4 connected labelled graphs + named graphs + random sparse.
For every ordered terminal triple (u,v,w) and every edge e with at most one
terminal endpoint, compute x = z(H-e), y = z(H/e), B = polarisation of
Q(a,b,c,n,e) = ab+ac+bc+c^2+cn-ne, and test coefficientwise nonnegativity.
Record: violation info, shell profile (zero shells / min coeff), and the
"risky part" Rpart = x_n*(y_c-y_e) + y_n*(x_c-x_e) (may have negative coeffs).
"""
import sys, json, itertools, random
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp
from r2164_dccross import vec, contract, Q, Bpol, nonneg

t = sp.symbols('t')


def coeffs(p):
    P = sp.Poly(sp.expand(p), t)
    return P.all_coeffs()[::-1]   # index = degree


def connected(n, E):
    par = list(range(n))

    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for a, b in E:
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return len({f(i) for i in range(n)}) == 1


def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    out = []
    for msk in range(1 << len(pairs)):
        E = [pairs[i] for i in range(len(pairs)) if msk >> i & 1]
        if connected(n, E):
            out.append(E)
    return out


def probe(n, E, tr, e, tag, store):
    """one DC test; returns dict or None if e has 2 terminal endpoints."""
    if sum(1 for q in tr if q in e) > 1:
        return None
    x0, y0 = e
    n2, E2, lab = contract(n, E, x0, y0)
    tr2 = tuple(lab[(x0 if q == y0 else q)] for q in tr)
    E1 = [f for f in E if f != e]
    x = vec(n, E1, tr)
    y = vec(n2, E2, tr2)
    B = sp.expand(Bpol(x, y))
    cs = coeffs(B)
    negs = [(i, c) for i, c in enumerate(cs) if c < 0]
    zeros = [i for i, c in enumerate(cs) if c == 0]
    # risky part
    Rp = sp.expand(x[3] * (y[2] - y[4]) + y[3] * (x[2] - x[4]))
    rcs = coeffs(Rp) if Rp != 0 else [0]
    rnegs = [(i, c) for i, c in enumerate(rcs) if c < 0]
    rec = dict(tag=tag, n=n, E=[list(f) for f in E], tr=list(tr), e=list(e),
               B=str(B), coeffs=cs, neg=negs, nzero=len(zeros),
               topdeg=len(cs) - 1, zeros_at_top=[i for i in zeros if i >= len(cs) - 3],
               risky_neg=rnegs, Bfac=str(sp.factor(B)))
    store.append(rec)
    return negs


def main():
    store = []
    bad = []
    cnt = 0
    # (a) exhaustive n<=4
    for n in range(3, 5):
        Gs = all_graphs(n)
        for E in Gs:
            for tr in itertools.permutations(range(n), 3):
                for e in E:
                    r = probe(n, E, tr, e, 'exh%d' % n, store)
                    if r is None:
                        continue
                    cnt += 1
                    if r:
                        bad.append(store[-1])
    # (b) named graphs
    named = {}
    named['K4'] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    named['W4'] = (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)])
    named['C5'] = (5, [(i, (i + 1) % 5) for i in range(5)])
    named['C6'] = (6, [(i, (i + 1) % 6) for i in range(6)])
    named['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    named['prism'] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])
    named['Q3'] = (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))])
    named['K5'] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    named['K4p'] = (4, [(0, 1), (0, 1), (0, 2), (1, 3), (2, 3)])
    named['C4pp'] = (4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0), (3, 0)])
    named['theta222'] = (5, [(0, 2), (2, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)] if False else None)
    # theta(2,2,2): s=0,t=1, three inner vertices 2,3,4
    named['theta222'] = (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)])
    named['theta223'] = (6, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 5), (5, 1)])
    for nm, (n, E) in named.items():
        if E is None:
            continue
        trs = list(itertools.permutations(range(n), 3))
        if n >= 8:
            trs = trs[:120]
        for tr in trs:
            for e in E:
                r = probe(n, E, tr, e, nm, store)
                if r is None:
                    continue
                cnt += 1
                if r:
                    bad.append(store[-1])
    # (c) random sparse
    rng = random.Random(20261114)
    for trial in range(120):
        n = rng.randint(5, 9)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        m = rng.randint(n, min(len(pairs), 11))
        E = pairs[:m]
        if not connected(n, E):
            continue
        trs = [rng.sample(range(n), 3) for _ in range(6)]
        for tr in trs:
            tr = tuple(tr)
            for e in E:
                r = probe(n, E, tr, e, 'rnd', store)
                if r is None:
                    continue
                cnt += 1
                if r:
                    bad.append(store[-1])
    print('DC tests:', cnt, 'violations:', len(bad))
    if bad:
        for b in bad[:8]:
            print('BAD', b['tag'], b['n'], b['E'], b['tr'], b['e'], b['neg'])
    # shell statistics
    top = {}
    for s in store:
        top[s['tag']] = top.get(s['tag'], 0) + 1
    zsh = sum(1 for s in store if s['nzero'] > 0)
    print('cases', len(store), 'with any zero shell:', zsh)
    print('risky-part negative cases:', sum(1 for s in store if s['risky_neg']),
          '/', len(store))
    json.dump(store, open('r2166_dcprobe.json', 'w'), indent=0)
    print('written r2166_dcprobe.json')


if __name__ == '__main__':
    main()
