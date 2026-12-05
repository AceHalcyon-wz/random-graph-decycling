"""R2040: corrected edge-elimination identity for the T-form.

For g not incident to u,v,w:  every forest of H either avoids g or contains g, and
Z_pi(H)(x) = Z_pi(H-g)(x) + x_g * Z_pi(H/g)(x')   (x' = weights of E-g).
Since T is quadratic in the Z's:
    T(H) = T(H-g) + x_g^2 T(H/g) + x_g * CROSS0(H,g),
    CROSS0 = A1*B2 + A2*B1 + C1*D2 + C2*D1 - E1*F2 - E2*F1
             (A=Z_uv, B=Z_vw, C=Z_uw, D=Z-Z_5, E=Z_5, F=Z_1; sub 1 = H-g, 2 = H/g).
Hence T(H) >= 0 follows from T(H-g)>=0, T(H/g)>=0, CROSS0>=0.
Test both the identity and CROSS0 >= 0.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks


def five(n, edges, nv, u, v, w):
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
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


def Tform(f):
    T1 = pmul_dict(f['uv'], f['vw'])
    T2 = pmul_dict(f['uw'], f['d'])
    T3 = pmul_dict(f['5'], f['1'])
    T = {}
    for k in set(T1) | set(T2) | set(T3):
        x = T1.get(k, 0) + T2.get(k, 0) - T3.get(k, 0)
        if x:
            T[k] = x
    return T


def shift(poly, slot, amount, nv):
    out = {}
    for k, x in poly.items():
        k2 = list(k)
        k2[slot] += amount
        out[tuple(k2)] = out.get(tuple(k2), 0) + x
    return out


def combine(*terms):
    o = {}
    for t in terms:
        for k, x in t.items():
            o[k] = o.get(k, 0) + x
    return {k: x for k, x in o.items() if x}


if __name__ == '__main__':
    rng = random.Random(2718)
    okI = okC = tot = 0
    for trial in range(26):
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
        TH, T1v, T2v = Tform(fH), Tform(f1), Tform(f2)
        pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
               pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
        neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
        cross = combine(*pos, *[{k: -x for k, x in t.items()} for t in neg])
        rhs = combine(T1v, shift(shift(T2v, g_orig, 2, nv), 0, 0, nv), shift(cross, g_orig, 1, nv))
        okI = (rhs == TH)
        okc = all(x >= 0 for x in cross.values())
        tot += 1
        okC += okc
        print('t%02d n=%d m=%d tp=(%d,%d,%d) g=(%d,%d)  identity=%s  CROSS0>=0=%s (min %d)' %
              (trial, n, m, u, v, w, ga, gb, okI, okc, min(cross.values()) if cross else 0), flush=True)
    print('TOTALS %d: identity %d, CROSS0>=0 %d' % (tot, okI, okC), flush=True)
