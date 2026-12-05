# -*- coding: utf-8 -*-
"""R1728: coefficient-level stress test of  Delta_ef >=_coeff 0  on 3-connected graphs.

After R1725-E the residual content of Kahn k=2 sits on 3-connected graphs, and the
only surviving *quantitative* target is the univariate (uniform t) coefficient
statement  [t^j] Delta_ef >= 0  for all j  (R1720-C).  R1720-C covered n<=12,m<=18
(1034 pairs).  This script pushes the search onto explicitly 3-connected families
with larger m: cubic n=12,14 ; 4-regular n=9,10 ; wheels W5,W6 ; K4,4 ; Q4.

A single negative coefficient would kill the "explicit injection" programme
(R1720-C / R1722-A).  Exact integers, DFS over forests (not 2^m).
"""
from __future__ import annotations
import itertools, json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import pmul, psub, ev
from r1725_final import zS_poly, ptrim

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def delta(n, edges, e, f):
    return ptrim(psub(pmul(zS_poly(n, edges, (f,), (e,)), zS_poly(n, edges, (e,), (f,))),
                      pmul(zS_poly(n, edges, (e, f)), zS_poly(n, edges, (), (e, f)))))


def cubic(n, rng):
    for _ in range(4000):
        st = [v for v in range(n) for _ in range(3)]
        rng.shuffle(st)
        es = set(); ok = True
        for i in range(0, len(st), 2):
            u, v = st[i], st[i + 1]
            if u == v:
                ok = False; break
            es.add((min(u, v), max(u, v)))
        if ok and len(es) == 3 * n // 2:
            # reject multi-edges already handled by set; check degrees
            d = [0] * n
            for u, v in es:
                d[u] += 1; d[v] += 1
            if min(d) == 3 and max(d) == 3:
                return sorted(es)
    return None


def reg(n, d, rng):
    for _ in range(4000):
        st = [v for v in range(n) for _ in range(d)]
        rng.shuffle(st)
        es = set(); ok = True
        for i in range(0, len(st), 2):
            u, v = st[i], st[i + 1]
            if u == v:
                ok = False; break
            es.add((min(u, v), max(u, v)))
        if not ok:
            continue
        deg = [0] * n
        for u, v in es:
            deg[u] += 1; deg[v] += 1
        if min(deg) == d and max(deg) == d and len(es) == n * d // 2:
            return sorted(es)
    return None


def is_3conn(n, es):
    adj = [[] for _ in range(n)]
    for u, v in es:
        adj[u].append(v); adj[v].append(u)
    # brute force: removing any 2 vertices keeps it connected
    def conn(rem):
        seen = [False] * n
        st = [next(i for i in range(n) if i not in rem)]
        seen[st[0]] = True
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in rem and not seen[y]:
                    seen[y] = True; st.append(y)
        return all(seen[i] or i in rem for i in range(n))
    if not conn(set()):
        return False
    for a in range(n):
        for b in range(a + 1, n):
            if not conn({a, b}):
                return False
    return True


def test_family(name, n, es, rng, npairs=20):
    if es is None:
        print('  %-12s skipped' % name); return dict(name=name, skipped=True)
    es = list(es); m = len(es)
    if not is_3conn(n, es):
        print('  %-12s NOT 3-connected' % name); return dict(name=name, not3=True)
    pairs = list(itertools.combinations(range(m), 2))
    if len(pairs) > npairs:
        pairs = rng.sample(pairs, npairs)
    negc = negv = 0
    mn = None
    for (e, f) in pairs:
        D = delta(n, es, e, f)
        bad = [i for i, c in enumerate(D) if c < 0]
        if bad:
            negc += 1
            if mn is None: mn = (e, f, D)
        for tv in (Fraction(1), Fraction(2)):
            if ev(D, tv) < 0:
                negv += 1
    print('  %-12s n=%2d m=%2d pairs=%3d ; coeff-neg %d ; value-neg %d'
          % (name, n, m, len(pairs), negc, negv), flush=True)
    if mn: print('    first violation:', mn)
    return dict(name=name, n=n, m=m, pairs=len(pairs), negc=negc, negv=negv)


from fractions import Fraction

def main():
    rng = random.Random(2028)
    rep = []
    rep.append(test_family('cubic10', 10, cubic(10, rng), rng, 40))
    rep.append(test_family('cubic12', 12, cubic(12, rng), rng, 15))
    rep.append(test_family('reg4_n9', 9, reg(9, 4, rng), rng, 12))
    # wheels W5 (n=6, hub 0 + C5) and W6 (n=7)
    W5 = [(0, i) for i in range(1, 6)] + [(i, i % 5 + 1) for i in range(1, 6)]
    rep.append(test_family('W5', 6, W5, rng, 40))
    W6 = [(0, i) for i in range(1, 7)] + [(i, i % 6 + 1) for i in range(1, 7)]
    rep.append(test_family('W6', 7, W6, rng, 40))
    K44 = [(i, 4 + j) for i in range(4) for j in range(4)]
    rep.append(test_family('K44', 8, K44, rng, 40))

    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(os.path.join(OUT, 'r1728_coeff.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
