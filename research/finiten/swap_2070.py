"""R2070: basis-exchange injection probe for T >= 0.

T = ab+ac+bc+n1*c - n1*e  (exact classes).  Coefficientwise >=0 iff an
injection exists from pairs (F in class 1, G in class 5) into pairs whose
class pair lies in S = {(uv,vw),(vw,uv),(uv,uw),(uw,uv),(vw,uw),(uw,vw),(1,uw)}
with the same edge MULTISET (so total weight per monomial is preserved).

Moves tested per bad pair (F,G):
  T1 transfer : F+e, G-e for e in G\\F.
  SW swap     : F-e'+e, G-e+e' for e in G\\F, e' in F\\G  (|.| preserved).
Check (i) every bad pair has >=1 valid move, (ii) augmenting-path matching per
monomial bucket, (iii) report residual bad pairs with diagnostic.
"""
import sys
from collections import defaultdict
sys.path.insert(0, '.')


def forests(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            out.append(mask)
    return out


def clsmask(n, edges, mask, u, v, w):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    su, sv, sw = find(u), find(v), find(w)
    if su == sv == sw:
        return '5'
    if su == sv:
        return 'uv'
    if su == sw:
        return 'uw'
    if sv == sw:
        return 'vw'
    return '1'


OK = {('uv', 'vw'), ('vw', 'uv'), ('uv', 'uw'), ('uw', 'uv'),
      ('vw', 'uw'), ('uw', 'vw'), ('1', 'uw')}


def analyse(name, n, edges, u, v, w, want_diag=False):
    FS = forests(n, edges)
    cls = {mk: clsmask(n, edges, mk, u, v, w) for mk in FS}
    bycls = defaultdict(list)
    for mk in FS:
        bycls[cls[mk]].append(mk)
    n1, e5 = bycls['1'], bycls['5']
    # T sign scan
    P = defaultdict(int)
    for F in bycls['uv']:
        for G in bycls['vw']:
            P[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    for F in bycls['uv']:
        for G in bycls['uw']:
            P[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    for F in bycls['vw']:
        for G in bycls['uw']:
            P[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    for F in bycls['uw']:
        for G in n1:
            P[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    N = defaultdict(int)
    for F in n1:
        for G in e5:
            N[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    neg = sum(1 for k in set(P) | set(N) if P.get(k, 0) - N.get(k, 0) < 0)

    def moves(F, G):
        out = []
        gf, fg = G & ~F, F & ~G
        for i in range(len(edges)):
            if not (gf >> i) & 1:
                continue
            Fp, Gp = F | (1 << i), G & ~(1 << i)
            if (clsmask(n, edges, Fp, u, v, w), clsmask(n, edges, Gp, u, v, w)) in OK:
                out.append((Fp, Gp))
            for j in range(len(edges)):
                if not (fg >> j) & 1:
                    continue
                Fq, Gq = Fp & ~(1 << j), Gp | (1 << j)
                if (clsmask(n, edges, Fq, u, v, w), clsmask(n, edges, Gq, u, v, w)) in OK:
                    out.append((Fq, Gq))
        return out

    bad_by = defaultdict(list)
    good_by = defaultdict(set)
    for F in n1:
        for G in e5:
            key = tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))
            bad_by[key].append((F, G))
            for mv in moves(F, G):
                good_by[key].add(mv)
    no_move = sum(1 for key, bs in bad_by.items() for F, G in bs if not moves(F, G))
    fail = []
    for key, bs in bad_by.items():
        matchG = {}

        def aug(bi, seen):
            for gp in moves(*bi):
                if gp in seen:
                    continue
                seen.add(gp)
                if gp not in matchG or aug(matchG[gp], seen):
                    matchG[gp] = bi
                    return True
            return False
        ok = all(aug(bi, set()) for bi in bs)
        if not ok:
            fail.append((key, len(bs), len(good_by[key])))
    print(f"{name}: |1|={len(n1)} |5|={len(e5)} negT={neg} bad={sum(len(b) for b in bad_by.values())} "
          f"no_move={no_move} unmatched_buckets={len(fail)}/{len(bad_by)}")
    if want_diag and fail[:3]:
        print("   ", fail[:3])
    return neg == 0, no_move == 0, not fail


def rand_graph(n, m, seed):
    import random
    rnd = random.Random(seed)
    alled = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rnd.shuffle(alled)
    return alled[:m]


C3 = [(0, 1), (1, 2), (2, 0)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
C5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
pent = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]
tests = [('C3', 3, C3, 0, 1, 2), ('C4', 4, C4, 0, 1, 2), ('C5', 5, C5, 0, 1, 2),
         ('K4', 4, K4, 0, 2, 3), ('W4', 5, W4, 0, 1, 2), ('K33', 6, K33, 0, 1, 3),
         ('K4b', 4, K4, 0, 1, 2), ('penta', 5, pent, 0, 1, 2)]
res = [analyse(*t, want_diag=(t[0] == 'K33')) for t in tests]
print("T>=0:", sum(r[0] for r in res), "/", len(res), "| move always:", sum(r[1] for r in res), "/", len(res),
      "| matching:", sum(r[2] for r in res), "/", len(res))
