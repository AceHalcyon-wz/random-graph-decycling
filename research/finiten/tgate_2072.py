"""R2072: T >= 0 coefficient scan on denser / 3-connected graphs (n = 7..9, m <= 13).

T = ab + ac + bc + n1*c - n1*e over exact connectivity classes of {u,v,w}.
Counts per monomial (edge multiset) of the four positive classes minus n1*e.
Reports negative monomial counts.  Deterministic seeds.
"""
import random
from collections import Counter
import sys
sys.path.insert(0, '.')
from rep_2071 import forests, clsmask


def tsign(n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS:
        by.setdefault(cls[mk], []).append(mk)
    mono = lambda mk: tuple(i for i in range(len(E)) if (mk >> i) & 1)
    P = Counter()
    for c1, c2 in (('uv', 'vw'), ('uv', 'uw'), ('vw', 'uw'), ('1', 'uw')):
        for F in by.get(c1, []):
            mf = mono(F)
            for G in by.get(c2, []):
                P[tuple(sorted(mf + mono(G)))] += 1
    N = Counter()
    for F in by.get('1', []):
        mf = mono(F)
        for G in by.get('5', []):
            N[tuple(sorted(mf + mono(G)))] += 1
    keys = set(P) | set(N)
    neg = sum(1 for k in keys if P.get(k, 0) - N.get(k, 0) < 0)
    zeros = sum(1 for k in keys if P.get(k, 0) == N.get(k, 0))
    return neg, len(keys), zeros, len(by.get('1', [])), len(by.get('5', []))


def is3conn(n, E):
    adj = [set() for _ in range(n)]
    for a, b in E:
        adj[a].add(b)
        adj[b].add(a)

    def conn(skip):
        st = [next(i for i in range(n) if i != skip)]
        seen = set(st)
        while st:
            x = st.pop()
            for y in adj[x]:
                if y != skip and y not in seen:
                    seen.add(y)
                    st.append(y)
        return len(seen) == n - 1
    if not all(conn(s) for s in range(n)):
        return False
    for a, b in E:
        seen = {a}
        st = [a]
        while st:
            x = st.pop()
            for y in adj[x]:
                yy = a if y == b else y
                if yy not in seen:
                    seen.add(yy)
                    st.append(yy)
        if len(seen) != n - 1:
            return False
    return True


def rc(n, m, seed):
    rnd = random.Random(seed)
    al = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rnd.shuffle(al)
    E = al[:m]
    vs = list(range(n))
    rnd.shuffle(vs)
    return E, vs[0], vs[1], vs[2]


def rc3(n, m, seed):
    rnd = random.Random(seed)
    al = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for _ in range(800):
        rnd.shuffle(al)
        E = al[:m]
        if is3conn(n, E):
            vs = list(range(n))
            rnd.shuffle(vs)
            return E, vs[0], vs[1], vs[2]
    return None


if __name__ == '__main__':
    tot_neg = 0
    tot_mono = 0
    ncase = 0
    print('--- random (not necessarily 3-connected) ---')
    for k, (n, m) in enumerate([(7, 10), (7, 11), (8, 10), (8, 11), (8, 12), (8, 13), (9, 11), (9, 12)]):
        for s in range(2):
            E, u, v, w = rc(n, m, 700100 + 10 * k + s)
            neg, nk, z, a, b = tsign(n, E, u, v, w)
            tot_neg += neg
            tot_mono += nk
            ncase += 1
            print(f'n={n} m={m} s={s}: mono={nk} neg={neg} zeros={z} |1|={a} |5|={b}')
    print('--- random 3-connected ---')
    for k, (n, m) in enumerate([(7, 12), (8, 12), (8, 12), (8, 13), (8, 13), (9, 12)]):
        r = rc3(n, m, 800100 + 10 * k)
        if r is None:
            print(f'n={n} m={m} k={k}: no 3-connected draw')
            continue
        E, u, v, w = r
        neg, nk, z, a, b = tsign(n, E, u, v, w)
        tot_neg += neg
        tot_mono += nk
        ncase += 1
        print(f'3conn n={n} m={m} k={k}: mono={nk} neg={neg} |1|={a} |5|={b}')
    print('TOTAL cases', ncase, 'negative monomials', tot_neg, 'monomials scanned', tot_mono)
