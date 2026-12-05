"""Debug: check additivity Z(H) = Z(H-g) + Z(H/g) and partition additivity on a failing instance."""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import forests_masks


def ztot(n, edges):
    return len(forests_masks(n, [(a, b) for (_, a, b) in edges]))


rng = random.Random(515)
for trial in range(6):
    n = rng.randint(5, 7)
    allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
    rng.shuffle(allE)
    m = rng.randint(4, 8)
    E = [(i, a, b) for i, (a, b) in enumerate(allE[:m])]
    ES = set(tuple(sorted((a, b))) for (_, a, b) in E)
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
    E1 = [e for i, e in enumerate(E) if i != gi]
    E2 = []
    for (orig, a, b) in E1:
        a2 = ga if a == gb else a
        b2 = ga if b == gb else b
        if a2 == b2:
            continue
        E2.append((orig, a2, b2))
    zH, z1, z2 = ztot(n, E), ztot(n, E1), ztot(n, E2)
    print('trial %d n=%d m=%d tp=%s g=%s | Z(H)=%d Z(H-g)=%d Z(H/g)=%d  additive=%s' %
          (trial, n, m, (u, v, w), (ga, gb), zH, z1, z2, zH == z1 + z2), flush=True)
    print('   E =', [(a, b) for (_, a, b) in E], flush=True)
