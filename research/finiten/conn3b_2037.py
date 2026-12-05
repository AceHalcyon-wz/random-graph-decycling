"""R2037b: 3-connected gate, guaranteed construction (vertex addition + edge addition).

Start from K4; repeatedly either add a missing edge or add a new vertex joined to 3 existing
vertices (both operations preserve 3-connectivity).  For random valid triples (uv, vw not edges)
check (a) Delta3 (R-form) has no negative coefficient, (b) the partition (T) form equals it.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks
from conn_2035 import conn_sums


def build(rng, target_n, extra_edges):
    n = 4
    E = set()
    for a in range(4):
        for b in range(a + 1, 4):
            E.add((a, b))
    while n < target_n:
        v = n
        n += 1
        for x in rng.sample(range(v), min(3, v)):
            E.add((min(x, v), max(x, v)))
    allpairs = [(a, b) for a in range(n) for b in range(a + 1, n) if (a, b) not in E]
    rng.shuffle(allpairs)
    for e in allpairs[:extra_edges]:
        E.add(e)
    return n, sorted(E)


def five_and_delta(n, E, u, v, w):
    nv = len(E)
    labels = list(range(nv))
    slot = {i: i for i in range(nv)}
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    m = nv
    for mask in forests_masks(n, E):
        key = [0] * nv
        for i in range(m):
            if (mask >> i) & 1:
                key[i] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {cc: find(cc) for cc in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    Z1, Zuv, Zuw, Zvw, Z5 = [dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']]
    Zc, RS = conn_sums(n, E, labels, slot, nv, [(u, v), (v, w), (u, w), (u, v, w)])
    A = pmul_dict(RS[(u, v)], RS[(v, w)])
    B = pmul_dict(Zc, RS[(u, w)])
    C = pmul_dict(Zc, RS[(u, v, w)])
    Dlt = {}
    for k in set(A) | set(B) | set(C):
        val = A.get(k, 0) + B.get(k, 0) - 2 * C.get(k, 0)
        if val:
            Dlt[k] = val
    ZmZ5 = psub_dict(Z, Z5)
    t1 = pmul_dict(Zuv, Zvw)
    t2 = pmul_dict(Zuw, ZmZ5)
    t3 = pmul_dict(Z5, Z1)
    rhs = {}
    for k in set(t1) | set(t2) | set(t3):
        val = t1.get(k, 0) + t2.get(k, 0) - t3.get(k, 0)
        if val:
            rhs[k] = val
    return Dlt, (rhs == Dlt)


if __name__ == '__main__':
    rng = random.Random(777)
    T = BAD = ID = 0
    G = 0
    for trial in range(16):
        n = rng.choice([5, 6])
        extra = 0
        n, E = build(rng, n, extra)
        ES = set(tuple(sorted(e)) for e in E)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(n), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        rng.shuffle(cand)
        G += 1
        for (u, v, w) in cand[:3]:
            Dlt, okT = five_and_delta(n, E, u, v, w)
            T += 1
            ID += okT
            BAD += (not all(x >= 0 for x in Dlt.values()))
            if not okT:
                print('TID FAIL', n, len(E), (u, v, w), flush=True)
        print('graph %d n=%d m=%d done (triples=%d neg=%d tid=%d)' % (G, n, len(E), T, BAD, ID), flush=True)
    print('DONE graphs=%d triples=%d neg=%d Tidentity=%d' % (G, T, BAD, ID), flush=True)
