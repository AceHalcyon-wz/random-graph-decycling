# -*- coding: utf-8 -*-
"""R1520a: microscopic anatomy of the SI <-> negative balance at m = 2n-4.

For a small instance (n=5, m=6), print for every (S,I) coloring:
  - its A-edge set and B-edge set,
  - the list of forward neighbours (flip one B-edge to A) with target classes,
and search for a *derived* bijection SI -> negatives using two-move neighbourhoods
(Hamming distance <= 2 preserving validity), plus degree/bookkeeping invariants.
"""
import importlib.util
import itertools


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


med = load('research/r1517a_median.py', 'med')


def analyze(n, E, g, a, b, verbose=True):
    m = len(E)
    cols = set(med.enumerate_colorings(n, E))
    info = {}
    for mask in cols:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        info[mask] = dict(tA=tA, tB=tB, cA=cA, cB=cB, eta=med.eta(tA, tB))
    SI = [x for x in cols if info[x]['eta'] == 1]
    neg = [x for x in cols if info[x]['eta'] == -1]
    zero = [x for x in cols if info[x]['eta'] == 0]
    # distance<=2 neighbourhood: valid masks at Hamming distance 2, same |A| +-1...
    dist2 = {}
    for x in SI:
        cand = set()
        for i in range(m):
            y = x ^ (1 << i)
            if y not in cols:
                continue
            for j in range(i + 1, m):
                z = y ^ (1 << j)
                if z in cols:
                    cand.add(z)
        dist2[x] = [z for z in cand if info[z]['eta'] == -1]
    if verbose:
        print('valid=%d SI=%d neg=%d zero=%d  S=%d' % (len(cols), len(SI), len(neg), len(zero),
                                                       len(SI) - len(neg)))
        print('graph', n, E, 'terminals', g, a, b)
        for x in SI:
            tgt = sorted(set((info[y]['tA'], info[y]['tB']) for y in
                             [x ^ (1 << i) for i in range(m) if (x ^ (1 << i)) in cols]))
            print('  SI mask=%s A=%s  fwd targets=%s  dist2neg=%d' % (
                format(x, '0%db' % m), [E[i] for i in range(m) if x >> i & 1], tgt, len(dist2[x])))
        for x in neg:
            print('  NEG mask=%s type=%s' % (format(x, '0%db' % m), (info[x]['tA'], info[x]['tB'])))
    return info, SI, neg, dist2


def small_search(max_try=4000):
    """exhaustive-ish scan over 5-vertex 6-edge simple graphs for SI>0 instances."""
    n = 5
    allE = list(itertools.combinations(range(n), 2))
    found = 0
    for tri in itertools.combinations(range(n), 3):
        g, a, b = tri
        for es in itertools.combinations(allE, 6):
            info, SI, neg, dist2 = analyze(n, list(es), g, a, b, verbose=(found == 0))
            if len(SI) > 0:
                found += 1
            if found > 0:
                return
            # limit work
    print('no SI instance among scanned')


if __name__ == '__main__':
    # a random-ish instance first
    n = 5
    E = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]
    analyze(n, E, 0, 2, 4)
    print('==== search ====')
    small_search()