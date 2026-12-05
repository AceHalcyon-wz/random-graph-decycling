# -*- coding: utf-8 -*-
"""R1837: end-to-end verification of the Kahn k=2 induction skeleton (R1832-A).

The recursion
    Delta(H) = Delta(H-h) + t*Xi(h) + t^2*Delta(H/h)
with the base case (all edges join pairs of terminals: Delta = m*t*(1+m*t),
m = multiplicity of the uw edge) must reproduce the direct polynomial
    Delta = C_uv*C_vw + Z*C_uw - 2*Z*C_uvw.

usage: python research/r1837_induction_e2e.py [ntrials]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

t = sp.symbols('t', positive=True)


def types(n, edges, u, v, w):
    m = len(edges)
    c = [sp.Integer(0)] * 5
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                k += 1
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        wt = t ** k
        uv, vw, uw = find(u) == find(v), find(v) == find(w), find(u) == find(w)
        if uv and vw:
            c[4] += wt
        elif uv:
            c[1] += wt
        elif vw:
            c[2] += wt
        elif uw:
            c[3] += wt
        else:
            c[0] += wt
    return [sp.expand(x) for x in c]


def Delta(n, E, u, v, w):
    A, B, Bp, Ee, D = types(n, E, u, v, w)
    return sp.expand((B + Ee) * (Bp + Ee) - A * (D - Ee))


def contract(n, E, hidx, u, v, w):
    a, b = sorted(E[hidx])
    mp = {i: (a if i == b else i) for i in range(n)}
    out = []
    for i, (p, q) in enumerate(E):
        if i == hidx:
            continue
        p2, q2 = mp[p], mp[q]
        if p2 != q2:
            out.append((min(p2, q2), max(p2, q2)))
    return out, mp[u], mp[v], mp[w]


def induction(n, E, u, v, w, depth=0):
    if depth > 60:
        raise RuntimeError('depth')
    elig = [i for i, (p, q) in enumerate(E)
            if not (p in (u, v, w) and q in (u, v, w))]
    if not elig:
        mult = {}
        for (p, q) in E:
            key = tuple(sorted((p, q)))
            mult[key] = mult.get(key, 0) + 1
        m_ = mult.get(tuple(sorted((u, w))), 0)
        return sp.expand(m_ * t * (1 + m_ * t))
    hidx = elig[0]
    Em = [e for i, e in enumerate(E) if i != hidx]
    Ec, u2, v2, w2 = contract(n, E, hidx, u, v, w)
    C1 = types(n, Em, u, v, w)
    C2 = types(n, Ec, u2, v2, w2)
    X1a, X2a, Aa, Ya = C1[1] + C1[3], C1[2] + C1[3], C1[0], C1[4] - C1[3]
    X1b, X2b, Ab, Yb = C2[1] + C2[3], C2[2] + C2[3], C2[0], C2[4] - C2[3]
    Xi = sp.expand(X1a * X2b + X1b * X2a - Aa * Yb - Ab * Ya)
    return sp.expand(induction(n, Em, u, v, w, depth + 1) + t * Xi
                     + t ** 2 * induction(n, Ec, u2, v2, w2, depth + 1))


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 45
    rng = random.Random(2027)
    ok = bad = 0
    for _ in range(ntrials):
        n = rng.choice([5, 6])
        allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
        m = rng.randint(3, min(len(allp), 7))
        E = rng.sample(allp, m)
        if rng.random() < 0.3:
            E = E + [rng.choice(E)]
        u, v, w = rng.sample(range(n), 3)
        try:
            a = induction(n, E, u, v, w)
            b = Delta(n, E, u, v, w)
        except RuntimeError:
            continue
        if sp.expand(a - b) == 0:
            ok += 1
        else:
            bad += 1
            print('MISMATCH', n, E, (u, v, w), sp.factor(a - b))
    print('[e2e] ok=%d bad=%d' % (ok, bad))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1837_induction_e2e.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(dict(ok=ok, bad=bad), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
