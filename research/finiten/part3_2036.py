"""R2036: three-terminal partition identity and the log-concavity reduction.

Partitions of {u,v,w} in a forest F of H: 5 classes
  Z1 = all separate, Zuv = {u,v} together (w separate), Zuw = {u,w} (v sep),
  Zvw = {v,w} (u sep), Z5 = all three together.
Then  R^{uv}=Zuv+Z5, R^{vw}=Zvw+Z5, R^{uw}=Zuw+Z5, D=Z5, Z = Z1+Zuv+Zuw+Zvw+Z5, and
  Delta3 = Zuv*Zvw + Zuw*(Z - Z5) - Z5*Z1        (T-identity)
Sufficient condition (LC):  Zuw^2 >= Z5*Z1  (coefficientwise)  ==>  Delta3 >= 0.
Tests: (a) T-identity, (b) LC, (c) Delta3 >= 0 on random in-domain triples.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict
from conn_2035 import conn_sums


def parts(n, E, labels, slot, nv, u, v, w):
    triples = [(u, v), (v, w), (u, w), (u, v, w)]
    Z, RS = conn_sums(n, E, labels, slot, nv, triples)
    allp, _ = conn_sums(n, E, labels, slot, nv, [])
    return Z, RS


def classify(name, n, E, u, v, w, verbose=True):
    labels = list(range(len(E)))
    slot = {i: i for i in range(len(E))}
    nv = len(E)
    # enumerate forests and classify
    from mtp_2012 import forests_masks
    Zp = defaultdict(int)
    cls = {k: defaultdict(int) for k in ['1', 'uv', 'uw', 'vw', '5']}
    m = len(E)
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
        su = {c: find(c) for c in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        if same == (True, True, True):
            tag = '5'
        elif same == (True, False, False):
            tag = 'uv'
        elif same == (False, True, False):
            tag = 'uw'
        elif same == (False, False, True):
            tag = 'vw'
        else:
            tag = '1'
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    Z1, Zuv, Zuw, Zvw, Z5 = [dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']]
    # Delta3 directly
    Zc, RS = conn_sums(n, E, labels, slot, nv, [(u, v), (v, w), (u, w), (u, v, w)])
    A = pmul_dict(RS[(u, v)], RS[(v, w)])
    B = pmul_dict(Zc, RS[(u, w)])
    C = pmul_dict(Zc, RS[(u, v, w)])
    Dlt = {}
    for k in set(A) | set(B) | set(C):
        val = A.get(k, 0) + B.get(k, 0) - 2 * C.get(k, 0)
        if val:
            Dlt[k] = val
    # T-identity: Zuv*Zvw + Zuw*(Z - Z5) - Z5*Z1
    ZmZ5 = psub_dict(Z, Z5)
    t1 = pmul_dict(Zuv, Zvw)
    t2 = pmul_dict(Zuw, ZmZ5)
    t3 = pmul_dict(Z5, Z1)
    rhs = {}
    for k in set(t1) | set(t2) | set(t3):
        val = t1.get(k, 0) + t2.get(k, 0) - t3.get(k, 0)
        if val:
            rhs[k] = val
    okT = (rhs == Dlt)
    LC = psub_dict(pmul_dict(Zuw, Zuw), pmul_dict(Z5, Z1))
    okLC = all(x >= 0 for x in LC.values())
    okD = all(x >= 0 for x in Dlt.values())
    if verbose:
        print('%-6s tp=%s m=%d  T-id=%s  LC=%s (min %d)  Delta3>=0=%s  Z1=%d Zuw=%d Z5=%d' %
              (name, (u, v, w), m, okT, okLC, min(LC.values()) if LC else 0, okD,
               sum(Z1.values()), sum(Zuw.values()), sum(Z5.values())), flush=True)
    return okT, okLC, okD


K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4)]
C5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]

if __name__ == '__main__':
    t = [0, 0, 0]
    n = 0
    for nm, nn, EE, tp in [('K4', 4, K4, (0, 1, 2)), ('C4', 4, C4, (0, 1, 2)),
                           ('W4', 5, W4, (0, 1, 4)), ('C5', 5, C5, (2, 0, 3)),
                           ('K33', 6, K33, (0, 1, 3))]:
        r = classify(nm, nn, EE, *tp)
        t = [a + b for a, b in zip(t, r)]
        n += 1
    rng = random.Random(31337)
    for trial in range(14):
        nn = rng.randint(4, 7)
        allE = [(a, b) for a in range(nn) for b in range(a + 1, nn)]
        rng.shuffle(allE)
        mm = min(len(allE), rng.randint(4, 9))
        EE = allE[:mm]
        ES = set(tuple(sorted(e)) for e in EE)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(nn), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        if not cand:
            continue
        u, v, w = rng.choice(cand)
        r = classify('r%d' % trial, nn, EE, u, v, w)
        t = [a + b for a, b in zip(t, r)]
        n += 1
    print('TOTALS over %d cases: T-id %d, LC %d, Delta3 %d' % (n, t[0], t[1], t[2]), flush=True)
