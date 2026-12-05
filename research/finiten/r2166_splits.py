# -*- coding: utf-8 -*-
"""R2166-A: candidate certificate splits for B (DC).

B = W1 + (x_n*y_c + y_n*x_c) with W1 = x_A*y_B + y_A*x_B - x_n*y_e - y_n*x_e.
If W1 >= 0 always, then B >= 0 is immediate from the trivial block.
Also test V1 = x_A*y_B + x_A*y_c + y_A*x_c - x_n*y_e - y_n*x_e etc.
Pure diagnostics: which candidate blocks are coefficientwise nonneg on the battery.
"""
import sys, itertools, random
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp
from r2164_dccross import vec, contract, Q, Bpol, nonneg

t = sp.symbols('t')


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
        out.append(E)
    return out


def one(n, E, tr, e):
    x0, y0 = e
    n2, E2, lab = contract(n, E, x0, y0)
    tr2 = tuple(lab[(x0 if q == y0 else q)] for q in tr)
    E1 = [f for f in E if f != e]
    x = vec(n, E1, tr)
    y = vec(n2, E2, tr2)
    return x, y


def main():
    stats = {}
    names = ['W1', 'W1a', 'W1b', 'V1', 'V2', 'Z1x', 'Z1y']
    fail_ex = {}
    cnt = 0

    def run(n, E, tr, e, tag):
        nonlocal cnt
        if sum(1 for q in tr if q in e) > 1:
            return
        x, y = one(n, E, tr, e)
        xa, xb, xc, xn, xe = x
        ya, yb, yc, yn, ye = y
        xA = xa + xc; xB = xb + xc; yA = ya + yc; yB = yb + yc
        cand = {
            'W1': xA * yB + yA * xB - xn * ye - yn * xe,
            'W1a': xA * yB - xn * ye,
            'W1b': yA * xB - yn * xe,
            'V1': xA * yB + xA * yc + yA * xc - xn * ye - yn * xe,
            'V2': xB * yA + xB * yc + yB * xc - xn * ye - yn * xe,
            'Z1x': xA * yB + xn * yc - xn * ye - yn * xe,
            'Z1y': yA * xB + yn * xc - xn * ye - yn * xe,
        }
        cnt += 1
        for k, v in cand.items():
            v = sp.expand(v)
            stats[k] = stats.get(k, [0, 0])
            if nonneg(v):
                stats[k][0] += 1
            else:
                stats[k][1] += 1
                if k not in fail_ex:
                    fail_ex[k] = [tag, n, E, tr, e, str(v)]

    for n in (3, 4):
        for E in all_graphs(n):
            for tr in itertools.permutations(range(n), 3):
                for e in E:
                    run(n, E, tr, e, 'exh%d' % n)
    named = {
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        'K5': (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'theta223': (6, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 5), (5, 1)]),
        'Q3': (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))]),
    }
    for nm, (n, E) in named.items():
        trs = list(itertools.permutations(range(n), 3))
        if n >= 8:
            trs = trs[:40]
        for tr in trs:
            for e in E:
                run(n, E, tr, e, nm)
    rng = random.Random(20261116)
    for _ in range(100):
        n = rng.randint(6, 9)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        E = pairs[:rng.randint(n, min(len(pairs), 11))]
        if not connected(n, E):
            continue
        for _ in range(3):
            tr = tuple(rng.sample(range(n), 3))
            for e in E:
                run(n, E, tr, e, 'rnd')
    print('cases', cnt)
    for k in names:
        if k in stats:
            print(k, 'nonneg', stats[k][0], 'neg', stats[k][1])
    for k, v in fail_ex.items():
        print('FIRSTFAIL', k, v[0], v[1], v[2], v[3], v[4])
        print('   ', v[5])


if __name__ == '__main__':
    main()
