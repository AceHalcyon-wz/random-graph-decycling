# -*- coding: utf-8 -*-
"""R2166-A: unified identification-pair conjecture (CP).

CP: for every (multi)graph K, distinct vertices x,y (at most one of them a
terminal) and terminal triple (u,v,w),
        B( z(K), z(K/(x~y)) ) >= 0   coefficientwise in t,
where K/(x~y) is K with x,y identified (loops dropped).

Consequences (exact):
  * DC(H,e): take K = H-e, identify the two endpoints of e  (x,y non-adjacent).
  * CCP(H,xy): take K = H, identify a non-terminal pair x,y  (= H/xy).
Hence CP => DC and CCP => (with R2164-A) T_c >= 0 for all multigraphs.
This script tests CP on an exhaustive/sampled battery and reports violations.
"""
import sys, json, itertools, random
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp
from r2164_dccross import vec, contract, Q, Bpol, nonneg

t = sp.symbols('t')


def all_graphs(n, connected_only=False):
    pairs = list(itertools.combinations(range(n), 2))
    out = []
    for msk in range(1 << len(pairs)):
        E = [pairs[i] for i in range(len(pairs)) if msk >> i & 1]
        if connected_only and not is_conn(n, E):
            continue
        out.append(E)
    return out


def is_conn(n, E):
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


def test_case(n, E, tr, x, y, tag, out):
    if sum(1 for q in tr if q in (x, y)) > 1:
        return None
    K = vec(n, E, tr)
    n2, E2, lab = contract(n, E, x, y)
    tr2 = tuple(lab[(x if q == y else q)] for q in tr)
    if len(set(tr2)) < 3:
        return None
    Z = vec(n2, E2, tr2)
    B = sp.expand(Bpol(K, Z))
    out['n'] += 1
    if not nonneg(B):
        out['bad'].append(dict(tag=tag, n=n, E=[list(f) for f in E], tr=list(tr),
                               xy=[x, y], B=str(B), fac=str(sp.factor(B))))
        return B
    return B


def main():
    out = dict(n=0, bad=[])
    # exhaustive n=3,4 (all graphs, connected or not)
    for n in (3, 4):
        for E in all_graphs(n):
            for tr in itertools.permutations(range(n), 3):
                for x in range(n):
                    for y in range(x + 1, n):
                        test_case(n, E, tr, x, y, 'exh%d' % n, out)
    # n=5: all pairs/graphs is 728*10*60 ~ 437k -> sample graphs (connected) + all pairs
    rng = random.Random(20261115)
    for n in (5, 6):
        Gs = all_graphs(n, connected_only=True)
        rng.shuffle(Gs)
        for E in Gs[:220 if n == 5 else 120]:
            trs = list(itertools.permutations(range(n), 3))
            rng.shuffle(trs)
            for tr in trs[:10]:
                for x in range(n):
                    for y in range(x + 1, n):
                        test_case(n, E, tr, x, y, 'rnd%d' % n, out)
    # named graphs
    named = {
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        'K5': (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'theta223': (6, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 5), (5, 1)]),
        'K4p': (4, [(0, 1), (0, 1), (0, 2), (1, 3), (2, 3)]),
        'C4pp': (4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0), (3, 0)]),
        'Q3': (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))]),
    }
    for nm, (n, E) in named.items():
        trs = list(itertools.permutations(range(n), 3))
        if n >= 8:
            trs = trs[:60]
        for tr in trs:
            for x in range(n):
                for y in range(x + 1, n):
                    test_case(n, E, tr, x, y, nm, out)
    print('CP tests', out['n'], 'violations', len(out['bad']))
    for b in out['bad'][:10]:
        print('CPBAD', b['tag'], b['n'], b['E'], b['tr'], b['xy'])
        print('   ', b['B'])
    json.dump(dict(n=out['n'], nbad=len(out['bad']), bad=out['bad'][:30]),
              open('r2166_cp.json', 'w'), indent=1)
    print('written r2166_cp.json')


if __name__ == '__main__':
    main()
