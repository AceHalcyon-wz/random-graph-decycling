"""R2076: arm-repartition map rho on the T-form two-forest injection.

rho(F,G) = (F + A_u, G - A_u) (u-arm, else w-arm) where A_* are arms of the
{ u,v,w } Steiner tree of G from its true median.

Reports per graph: #bad pairs, how many have a defined rho image (valid forest
pair in an allowed class), collision count (#pairs - #distinct images, per
bucket), number of tight buckets (P == N > 0) and how many are bijective.
"""
from collections import defaultdict
import sys
sys.path.insert(0, '.')
from rep_2071 import forests, clsmask, OK


def pathv(n, E, G, a, b):
    adj = defaultdict(list)
    for i, (x, y) in enumerate(E):
        if (G >> i) & 1:
            adj[x].append((y, i))
            adj[y].append((x, i))
    prev = {a: None}
    dq = [a]
    while dq:
        x = dq.pop(0)
        if x == b:
            break
        for y, i in adj[x]:
            if y not in prev:
                prev[y] = (x, i)
                dq.append(y)
    if b not in prev:
        return None
    vs = []
    cur = b
    while cur is not None:
        vs.append(cur)
        cur = prev[cur][0] if prev[cur] else None
    return vs


def tmed(n, E, G, u, v, w):
    a = pathv(n, E, G, u, v)
    b = pathv(n, E, G, v, w)
    c = pathv(n, E, G, u, w)
    if not a or not b or not c:
        return None
    s = set(a) & set(b) & set(c)
    return list(s)[0] if s else None


def arm_edges(n, E, G, m, t):
    vs = pathv(n, E, G, m, t)
    if vs is None:
        return None
    A = 0
    for i in range(len(vs) - 1):
        for j, (p, q) in enumerate(E):
            if (G >> j) & 1 and {p, q} == {vs[i], vs[i + 1]}:
                A |= 1 << j
                break
    return A


def arm_img(n, E, F, G, u, v, w):
    m = tmed(n, E, G, u, v, w)
    for t in (u, w):
        A = arm_edges(n, E, G, m, t) if m is not None else None
        if A:
            Fp, Gp = F | A, G & ~A
            if (clsmask(n, E, Fp, u, v, w, True), clsmask(n, E, Gp, u, v, w, True)) in OK:
                return (Fp, Gp)
    return None


def analyse(name, n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS:
        by.setdefault(cls[mk], []).append(mk)
    if not by.get('1') or not by.get('5'):
        print(name, ': degenerate (no class-1 or class-5 forest)')
        return
    mono = lambda mk: tuple(i for i in range(len(E)) if (mk >> i) & 1)
    pos = defaultdict(int)
    for c1, c2 in (('uv', 'vw'), ('uv', 'uw'), ('vw', 'uw'), ('1', 'uw')):
        for F in by.get(c1, []):
            mf = mono(F)
            for G in by.get(c2, []):
                pos[tuple(sorted(mf + mono(G)))] += 1
    neg = defaultdict(list)
    for F in by.get('1', []):
        mf = mono(F)
        for G in by.get('5', []):
            neg[tuple(sorted(mf + mono(G)))].append((F, G))
    defined = coll = tight = tightfull = 0
    for k, bs in neg.items():
        imgs = defaultdict(int)
        for F, G in bs:
            im = arm_img(n, E, F, G, u, v, w)
            if im is None:
                continue
            defined += 1
            imgs[im] += 1
        coll += sum(v - 1 for v in imgs.values() if v > 1)
        if len(bs) == pos.get(k, 0) > 0:
            tight += 1
            if len(imgs) == len(bs) and all(v == 1 for v in imgs.values()):
                tightfull += 1
    print(f'{name}: bad={sum(len(b) for b in neg.values())} arm_defined={defined} '
          f'arm_collisions={coll} tight={tight} tight_bijective={tightfull}')


def cycle(k):
    return [(i, (i + 1) % k) for i in range(k)]


if __name__ == '__main__':
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
    K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
    analyse('C4', 4, cycle(4), 0, 1, 2)
    analyse('C5', 5, cycle(5), 0, 1, 2)
    analyse('C6', 6, cycle(6), 0, 2, 4)
    analyse('C7', 7, cycle(7), 0, 1, 3)
    analyse('C8', 8, cycle(8), 0, 2, 5)
    analyse('C9', 9, cycle(9), 0, 2, 4)
    analyse('K4', 4, K4, 0, 2, 3)
    analyse('W4', 5, W4, 0, 1, 2)
    analyse('K33', 6, K33, 0, 1, 3)
