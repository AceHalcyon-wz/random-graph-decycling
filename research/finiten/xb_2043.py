"""R2043: broader gate for XB (CROSS0 >= 0) and for T >= 0, on denser/3-connected-ish H.

Uses edge2_2040.five / Tform.  For each instance: random H (n=6..8, m=9..13), random triple with
uv, vw not in E(H), random g avoiding {u,v,w}; compute T(H) and CROSS0; report minima.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict
from edge2_2040 import five, Tform, shift, combine


def build(rng, n, m):
    allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
    rng.shuffle(allE)
    return allE[:m]


if __name__ == '__main__':
    rng = random.Random(112233)
    tot = 0
    badC = 0
    badT = 0
    worstC = 10 ** 9
    worstT = 10 ** 9
    for trial in range(40):
        n = rng.randint(6, 8)
        m = rng.randint(8, min(11, n * (n - 1) // 2))
        E0 = build(rng, n, m)
        E = [(i, a, b) for i, (a, b) in enumerate(E0)]
        nv = m
        ES = set(tuple(sorted(e)) for e in E0)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(n), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        if not cand:
            continue
        u, v, w = rng.choice(cand)
        free = [i for i, (orig, a, b) in enumerate(E) if a not in (u, v, w) and b not in (u, v, w)]
        if not free:
            continue
        gi = rng.choice(free)
        g_orig, ga, gb = E[gi]
        fH = five(n, E, nv, u, v, w)
        TH = Tform(fH)
        E1 = [e for i, e in enumerate(E) if i != gi]
        f1 = five(n, E1, nv, u, v, w)
        E2 = []
        for (orig, a, b) in E1:
            a2 = ga if a == gb else a
            b2 = ga if b == gb else b
            if a2 == b2:
                continue
            E2.append((orig, a2, b2))
        f2 = five(n, E2, nv, u, v, w)
        pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
               pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
        neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
        cross = combine(*pos, *[{k: -x for k, x in t.items()} for t in neg])
        minC = min(cross.values()) if cross else 0
        minT = min(TH.values()) if TH else 0
        tot += 1
        badC += (minC < 0)
        badT += (minT < 0)
        worstC = min(worstC, minC)
        worstT = min(worstT, minT)
        if minC < 0 or minT < 0:
            print('NEG', n, m, (u, v, w), (ga, gb), 'minC', minC, 'minT', minT, flush=True)
        if tot % 5 == 0:
            print('progress %d worstC=%d worstT=%d negC=%d negT=%d' % (tot, worstC, worstT, badC, badT), flush=True)
    print('DONE instances=%d  CROSS0-neg=%d (worst %d)  T-neg=%d (worst %d)' % (tot, badC, worstC, badT, worstT), flush=True)
