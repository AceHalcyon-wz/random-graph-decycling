# -*- coding: utf-8 -*-
"""R2168-A (ii): shell-wise tightness profile of the Kahn ratio.

For each (G,e,f,triple): r_m = [t^m](Z_H Z_1) / [t^m](n1 n2)  (n1 n2 = good coupling),
recorded per m; report the global max over the battery, the degree where it occurs,
and the mean profile. Also record the max of r_m over m per case (the "tight shell").
"""
import sys, itertools, json
from fractions import Fraction
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp

t = sp.symbols('t')


def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for msk in range(1 << len(pairs)):
        yield [pairs[i] for i in range(len(pairs)) if msk >> i & 1]


def conn(n, E):
    par = list(range(n))

    def fd(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for a, b in E:
        ra, rb = fd(a), fd(b)
        if ra != rb:
            par[ra] = rb
    return len({fd(i) for i in range(n)}) == 1


def coeffs(p):
    P = sp.Poly(sp.expand(p), t)
    return P.all_coeffs()[::-1]


def main():
    best = (-1, None)
    prof_num = {}
    prof_cnt = {}
    cases = 0
    percase_max = []

    def run(n, E, tr, e, f, tag):
        nonlocal best, cases
        u, v, w = tr
        H = [g for g in E if g != e and g != f]
        ZcH, CH = classes(n, H, u, v, w)
        nn = zp(CH['1'], t); a = zp(CH['uv'], t); b = zp(CH['vw'], t)
        c = zp(CH['uw'], t); ee = zp(CH['5'], t)
        ZH = nn + a + b + c + ee
        n1 = nn + b + c
        n2 = nn + a + c
        num = coeffs(ZH * nn)
        den = coeffs(n1 * n2)
        L = max(len(num), len(den))
        num += [0] * (L - len(num))
        den += [0] * (L - len(den))
        cases += 1
        cmax = (-1, None)
        for m in range(L):
            if den[m] > 0:
                r = float(Fraction(int(num[m]), int(den[m])))
                prof_num[m] = prof_num.get(m, 0.0) + r
                prof_cnt[m] = prof_cnt.get(m, 0) + 1
                if r > best[0]:
                    best = (r, (tag, n, E, tr, e, f, m))
                if r > cmax[0]:
                    cmax = (r, m)
        percase_max.append((cmax[0], cmax[1], tag, n))

    for n in (3, 4):
        for E in all_graphs(n):
            if not conn(n, E):
                continue
            for tr in itertools.permutations(range(n), 3):
                for e, f in itertools.combinations(E, 2):
                    if len(set(e) & set(f)) != 1:
                        continue
                    v = [x for x in e if x in f][0]
                    u = [x for x in e if x != v][0]
                    w = [x for x in f if x != v][0]
                    run(n, E, (u, v, w), e, f, 'exh%d' % n)
    named = {
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'theta223': (6, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 5), (5, 1)]),
    }
    for nm, (n, E) in named.items():
        for tr in list(itertools.permutations(range(n), 3))[:30]:
            for e, f in itertools.combinations(E, 2):
                if len(set(e) & set(f)) != 1:
                    continue
                v = [x for x in e if x in f][0]
                u = [x for x in e if x != v][0]
                w = [x for x in f if x != v][0]
                run(n, E, (u, v, w), e, f, nm)
    print('cases', cases)
    print('global max ratio %.6f at %s' % (best[0], best[1]))
    print('mean profile (degree: mean ratio, count):')
    for m in sorted(prof_num):
        if prof_cnt[m] >= 10:
            print('  m=%d mean=%.4f n=%d' % (m, prof_num[m] / prof_cnt[m], prof_cnt[m]))
    percase_max.sort(reverse=True)
    print('top per-case max ratios:')
    for x in percase_max[:8]:
        print('  %.6f shell %s %s n=%d' % (x[0], x[1], x[2], x[3]))
    json.dump(dict(cases=cases, best=best, profile={str(m): [prof_num[m], prof_cnt[m]] for m in prof_num},
                   top=[list(x) for x in percase_max[:20]]),
              open('r2168_profile.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
