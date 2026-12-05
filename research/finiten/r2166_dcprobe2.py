# -*- coding: utf-8 -*-
"""R2166-A probe 2: split tests + shell profiles + e-position stratification.

Tests on the same battery:
  P1 = x_A*y_B - x_n*(y_e-y_c)   (should pay the x_n*y_e danger)
  P2 = y_A*x_B - y_n*(x_e-x_c)
If P1,P2 >= 0 then DC follows by one-line algebra (B = P1+P2+x_n*y_c+y_n*x_c).
Also records whether DC holds for edges with TWO terminal endpoints (outside DC).
Prints factored B for a sample; stores JSON with str() coefficients.
"""
import sys, json, itertools, random
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp
from r2164_dccross import vec, contract, Q, Bpol, nonneg

t = sp.symbols('t')


def coeffs(p):
    P = sp.Poly(sp.expand(p), t)
    return P.all_coeffs()[::-1]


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


def one(n, E, tr, e):
    x0, y0 = e
    n2, E2, lab = contract(n, E, x0, y0)
    tr2 = tuple(lab[(x0 if q == y0 else q)] for q in tr)
    E1 = [f for f in E if f != e]
    x = vec(n, E1, tr)
    y = vec(n2, E2, tr2)
    B = sp.expand(Bpol(x, y))
    xA = x[0] + x[2]; yB = y[1] + y[2]
    yA = y[0] + y[2]; xB = x[1] + x[2]
    P1 = sp.expand(xA * yB - x[3] * (y[4] - y[2]))
    P2 = sp.expand(yA * xB - y[3] * (x[4] - x[2]))
    return B, P1, P2, x, y


def main():
    res = dict(n=0, dc=0, dc_bad=[], p1=0, p1_bad=[], p2=0, p2_bad=[],
               two_term=0, two_term_bad=[])
    samples = []

    def run(n, E, tr, e, tag):
        two = sum(1 for q in tr if q in e) > 1
        try:
            B, P1, P2, x, y = one(n, E, tr, e)
        except KeyError:
            return
        if two:
            res['two_term'] += 1
            if not nonneg(B):
                res['two_term_bad'].append([tag, n, E, tr, e, str(B)])
            return
        res['n'] += 1
        if not nonneg(B):
            res['dc_bad'].append([tag, n, E, tr, e, str(B)])
        if not nonneg(P1):
            res['p1_bad'].append([tag, n, E, tr, e, str(P1)])
        if not nonneg(P2):
            res['p2_bad'].append([tag, n, E, tr, e, str(P2)])
        if len(samples) < 40 and n <= 5:
            samples.append([tag, n, E, tr, e, str(B), str(sp.factor(B)),
                            coeffs(B)])

    for n in range(3, 5):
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
        'Q3': (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'theta223': (6, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 5), (5, 1)]),
        'K4p': (4, [(0, 1), (0, 1), (0, 2), (1, 3), (2, 3)]),
        'C4pp': (4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0), (3, 0)]),
    }
    for nm, (n, E) in named.items():
        trs = list(itertools.permutations(range(n), 3))
        if n >= 8:
            trs = trs[:120]
        for tr in trs:
            for e in E:
                run(n, E, tr, e, nm)
    rng = random.Random(20261114)
    for trial in range(150):
        n = rng.randint(6, 10)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        m = rng.randint(n, min(len(pairs), 12))
        E = pairs[:m]
        if not connected(n, E):
            continue
        for _ in range(4):
            tr = tuple(rng.sample(range(n), 3))
            for e in E:
                run(n, E, tr, e, 'rnd%d' % trial)
    print('DC tests', res['n'], 'bad', len(res['dc_bad']))
    print('P1 bad', len(res['p1_bad']), 'P2 bad', len(res['p2_bad']))
    print('two-terminal-edge tests', res['two_term'], 'bad', len(res['two_term_bad']))
    for b in res['p1_bad'][:5]:
        print('P1BAD', b[0], b[1], b[2], b[3], b[4])
        print('  ', b[5])
    for b in res['dc_bad'][:5]:
        print('DCBAD', b[0], b[1], b[2], b[3], b[4])
        print('  ', b[5])
    for b in res['two_term_bad'][:5]:
        print('TTBAD', b[0], b[1], b[2], b[3], b[4])
        print('  ', b[5])
    json.dump(dict(res=dict(n=res['n'], dc_bad=len(res['dc_bad']),
                            p1_bad=len(res['p1_bad']), p2_bad=len(res['p2_bad']),
                            two_term=res['two_term'],
                            two_term_bad=len(res['two_term_bad'])),
                   p1_bad=res['p1_bad'][:20], p2_bad=res['p2_bad'][:20],
                   two_term_bad=res['two_term_bad'][:20],
                   samples=samples),
              open('r2166_dcprobe2.json', 'w'), indent=1)
    print('written r2166_dcprobe2.json')


if __name__ == '__main__':
    main()
