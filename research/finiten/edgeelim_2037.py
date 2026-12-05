"""R2037: edge-elimination for the three-vertex form (variable slots = ORIGINAL edge ids).

For g not incident to u,v,w every forest splits into (avoid g) or (contain g), and the partition
of {u,v,w} is preserved by g-contraction, so each Z_pi(H) = Z_pi(H-g) + Z_pi(H/g). Hence
  Delta3(H) = Delta3(H-g) + Delta3(H/g) + CROSS,
  CROSS = a1*b2 + a2*b1 + c1*d2 + c2*d1 - e1*f2 - e2*f1,
a=Z_uv, b=Z_vw, c=Z_uw, d=Z-Z_5, e=Z_5, f=Z_1, sub 1 = H-g, 2 = H/g.
Test (A) master identity, (B) CROSS >= 0 coefficientwise.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks


def five(n, edges, nv, u, v, w):
    m = len(edges)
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
    out = {t: dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']}
    out['d'] = psub_dict(Z, dict(cls['5']))
    return out


def delta3_from_five(f):
    t1 = pmul_dict(f['uv'], f['vw'])
    t2 = pmul_dict(f['uw'], f['d'])
    t3 = pmul_dict(f['5'], f['1'])
    out = {}
    for k in set(t1) | set(t2) | set(t3):
        val = t1.get(k, 0) + t2.get(k, 0) - t3.get(k, 0)
        if val:
            out[k] = val
    return out


if __name__ == '__main__':
    rng = random.Random(515)
    goodA = goodB = tot = 0
    for trial in range(20):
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
        # contract: relabel gb -> ga
        E2 = []
        for (orig, a, b) in E1:
            a2 = ga if a == gb else a
            b2 = ga if b == gb else b
            if a2 == b2:
                continue
            E2.append((orig, a2, b2))
        f2 = five(n, E2, nv, u, v, w)
        DH = delta3_from_five(fH)
        D1 = delta3_from_five(f1)
        D2 = delta3_from_five(f2)
        pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
               pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
        neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
        cross = {}
        for t in pos:
            for k, val in t.items():
                cross[k] = cross.get(k, 0) + val
        for t in neg:
            for k, val in t.items():
                cross[k] = cross.get(k, 0) - val
        cross = {k: val for k, val in cross.items() if val}
        rhs = {}
        for t in [D1, D2, cross]:
            for k, val in t.items():
                rhs[k] = rhs.get(k, 0) + val
        rhs = {k: val for k, val in rhs.items() if val}
        okA = (rhs == DH)
        okB = all(x >= 0 for x in cross.values())
        tot += 1
        goodA += okA
        goodB += okB
        print('t%d n=%d m=%d tp=(%d,%d,%d) g=%s master=%s cross>=0=%s min=%d' %
              (trial, n, m, u, v, w, (ga, gb), okA, okB, min(cross.values()) if cross else 0), flush=True)
    print('TOTALS %d: master %d, cross>=0 %d' % (tot, goodA, goodB), flush=True)
