"""R2039b: verify per-class additivity Z_pi(H) = Z_pi(H-g) + Z_pi(H/g) (g avoiding u,v,w)
and test the CROSS bracket   CROSS = A1*B2 + A2*B1 + C1*D2 + C2*D1 - E1*F2 - E2*F1 >= 0
where A=Z_uv, B=Z_vw, C=Z_uw, D=Z-Z_5, E=Z_5, F=Z_1 and sub 1/2 refer to H-g / H/g.
All polynomials live in slots = original edge ids (0..m-1), g's slot never used.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks


def five(n, edges, nv, u, v, w):
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    m = len(edges)
    for mask in forests_masks(n, [(a, b) for (_, a, b) in edges]):
        key = [0] * nv
        for i, (orig, a, b) in enumerate(edges):
            if (mask >> i) & 1:
                key[orig] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, (orig, a, b) in enumerate(edges):
            if (mask >> i) & 1:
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
    out = {t: dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']}
    out['d'] = psub_dict(Z, dict(cls['5']))
    return out


def eqp(A, B):
    K = set(A) | set(B)
    return all(A.get(k, 0) == B.get(k, 0) for k in K)


def addp(A, B):
    o = dict(A)
    for k, x in B.items():
        o[k] = o.get(k, 0) + x
    return {k: x for k, x in o.items() if x}


if __name__ == '__main__':
    rng = random.Random(31415)
    okA = 0
    okC = 0
    tot = 0
    for trial in range(30):
        n = rng.randint(5, 7)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = rng.randint(4, 8)
        E = [(i, a, b) for i, (a, b) in enumerate(allE[:m])]
        nv = m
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
        fH = five(n, E, nv, u, v, w)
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
        ok = all(eqp(fH[t], addp(f1[t], f2[t])) for t in ['1', 'uv', 'uw', 'vw', '5', 'd'])
        pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
               pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
        neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
        cross = {}
        for t in pos:
            for k, x in t.items():
                cross[k] = cross.get(k, 0) + x
        for t in neg:
            for k, x in t.items():
                cross[k] = cross.get(k, 0) - x
        cross = {k: x for k, x in cross.items() if x}
        okc = all(x >= 0 for x in cross.values())
        tot += 1
        okA += ok
        okC += okc
        print('t%02d n=%d m=%d tp=(%d,%d,%d) g=(%d,%d)  additivity=%s  CROSS>=0=%s (min %d)' %
              (trial, n, m, u, v, w, ga, gb, ok, okc, min(cross.values()) if cross else 0), flush=True)
    print('TOTALS %d: additivity %d, CROSS>=0 %d' % (tot, okA, okC), flush=True)
