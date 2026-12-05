# -*- coding: utf-8 -*-
"""R1748-B: stress test of the coefficient-wise Kahn conjecture on dense /
structured / multi graphs.

Conjecture (R1748-A): for every multigraph G and distinct edges e,f, the integer
polynomial Delta_ef = z10*z01 - z00*z11 has all coefficients >= 0, where
z_S = sum over forests F of E\\{e,f} with F u S a forest of t^|F|.

Equivalent reading (R1748-B): with mu' the t-weighted forest measure on
E\\{e,f} and A_e = {F : F+e forest}, A_f likewise,
    z11/z10 <= z01/z00   <=>   mu'(A_e cap A_f)/mu'(A_e) <= mu'(A_f)/mu'(A_e-complement-free)
i.e. "e addable" and "f addable" are negatively associated; the coefficient
version is the *graded* (by |F_1|+|F_2|) form of that.
"""
from __future__ import annotations
import json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import forests_poly_flags, polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def delta_of(n, edges, e, f):
    z00, z10, z01, z11 = forests_poly_flags(n, edges, e, f)
    d = polymul(z10, z01)
    s = polymul(z00, z11)
    L = max(len(d), len(s))
    return [((d[i] if i < len(d) else 0) - (s[i] if i < len(s) else 0)) for i in range(L)]


def evalp(c, t):
    v = 0.0
    for x in reversed(c):
        v = v * t + x
    return v


def run(name, n, edges, bad, stats, ts=(0.25, 0.5, 1.0, 2.0, 10.0)):
    m = len(edges)
    if m > 16:
        print('  %-22s skipped (m=%d > 16)' % (name, m), flush=True)
        return
    for e in range(m):
        for f in range(e + 1, m):
            d = delta_of(n, edges, e, f)
            stats['pairs'] += 1
            if any(c < 0 for c in d):
                bad.append(dict(graph=name, n=n, m=m, edges=[list(x) for x in edges],
                                e=e, f=f, delta=d))
            else:
                stats['ok'] += 1
            if min(evalp(d, t) for t in ts) < -1e-9:
                stats['value_neg'] += 1
    print('  %-22s n=%-2d m=%-3d  cum pairs=%d ok=%d neg_coeff=%d value_neg=%d'
          % (name, n, m, stats['pairs'], stats['ok'], len(bad), stats['value_neg']),
          flush=True)


def main():
    rep = dict(bad=[], stats={})
    stats = dict(pairs=0, ok=0, value_neg=0)
    bad = []

    # dense / structured simple graphs
    K = lambda n: [(u, v) for u in range(n) for v in range(u + 1, n)]
    run('K5', 5, K(5), bad, stats)
    run('K6', 6, K(6), bad, stats)
    run('K3,3', 6, [(u, 3 + v) for u in range(3) for v in range(3)], bad, stats)
    run('K3,4', 7, [(u, 3 + v) for u in range(3) for v in range(4)], bad, stats)
    run('Q3-cube', 8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))],
        bad, stats)
    run('Petersen', 10,
        [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)]
        + [(5 + i, 5 + (i + 2) % 5) for i in range(5)], bad, stats)
    # K6 minus a perfect matching
    km = [e for e in K(6) if not (e[0] + 3 == e[1])]
    run('K6-M3', 6, km, bad, stats)
    # wheel W5 = C5 + hub
    run('W5', 6, [(0, i) for i in range(1, 6)] + [(i, i % 5 + 1) for i in range(1, 6)], bad, stats)

    # random cubic graphs, n = 10..12 (bounded edges for speed)
    rng = random.Random(7)
    for n in (10, 12):
        for trial in range(3):
            stubs = [v for v in range(n) for _ in range(3)]
            for _ in range(400):
                rng.shuffle(stubs)
                es = set()
                okk = True
                for i in range(0, len(stubs), 2):
                    a, b = stubs[i], stubs[i + 1]
                    if a == b or (min(a, b), max(a, b)) in es:
                        okk = False
                        break
                    es.add((min(a, b), max(a, b)))
                if okk:
                    run('rand3_n%d_t%d' % (n, trial), n, sorted(es), bad, stats)
                    break

    # multigraphs: doubled edges (parallel pairs must be handled)
    run('K4+double', 4, K(4) + [(0, 1)], bad, stats)
    run('C4+double', 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 1)], bad, stats)

    rep['stats'] = stats
    rep['bad'] = bad[:10]
    print()
    print('pairs            :', stats['pairs'])
    print('coefficient-wise :', stats['ok'])
    print('value-negative   :', stats['value_neg'])
    print('counterexamples  :', len(bad))
    for b in bad[:6]:
        print('   ', b['graph'], 'n=%d' % b['n'], 'e=%d f=%d' % (b['e'], b['f']),
              b['delta'])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748b_coeff_kahn_stress.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
