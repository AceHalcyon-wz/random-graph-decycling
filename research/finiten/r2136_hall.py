"""R2136 per-bucket Hall test (unordered-pair bookkeeping).

Cells (R2133-A, re-derived):  bad {-1}: {1,5};  good {+1}: {1,uw},{uv,vw},{uv,uw},{vw,uw};
good {+2}: {uw,uw} with two distinct forests; good {+1}: {uw,uw} diagonal (F=G in uw).
For every bucket mu (multiset of edge indices) build the bipartite graph
   bad pairs (F in 1, G in 5, F+G=mu)  ->  good slots (weight = cell weight)
with an edge for every legal transfer A subset of G\\F, |A| <= width, F+A acyclic, target cell good.
Report: N~ vs P~ per bucket agreement with Delta coefficients, and Hall success at width 1 and 2.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def cls_of(n, E, F, u, v, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    x = f(u) == f(v)
    y = f(v) == f(w)
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if f(u) == f(w):
        return 'uw'
    return '1'


W = {frozenset(('1', 'uw')): 1, frozenset(('uv', 'vw')): 1, frozenset(('uv', 'uw')): 1,
     frozenset(('vw', 'uw')): 1, frozenset(('uw', 'uw')): 1}


def bounds(n, E, u, v, w):
    Fs = [frozenset(S) for r in range(len(E) + 1) for S in combinations(range(len(E)), r)
          if acyclic(n, E, S)]
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    return Fs, cls


def splits(mu, Fs_set, cls):
    """all unordered pairs {F,G} partitioning mu (as multiset), both forests."""
    supp = sorted(set(mu))
    mult = {i: mu.count(i) for i in supp}
    forced = frozenset(i for i in supp if mult[i] == 2)
    free = [i for i in supp if mult[i] == 1]
    out = []
    for r in range(len(free) + 1):
        for S in combinations(free, r):
            F = forced | frozenset(S)
            G = forced | frozenset(set(free) - set(S))
            if F not in Fs_set or G not in Fs_set:
                continue
            a, b = cls[F], cls[G]
            key = frozenset((a, b)) if a != b else frozenset((a,))
            wt = 0
            if a == b == 'uw':
                wt = 1 if F == G else 2
            elif a != b and key in W:
                wt = W[key]
            out.append((frozenset((F, G)) if True else None, wt, a, b, F, G))
    return out


def match(adjs, nbad, nslot):
    """Kuhn matching: adjs[i] = list of slot ids; return True if all bad matched."""
    mt = [-1] * nslot

    def try_k(i, seen):
        for j in adjs[i]:
            if seen[j]:
                continue
            seen[j] = True
            if mt[j] == -1 or try_k(mt[j], seen):
                mt[j] = i
                return True
        return False
    ok = 0
    for i in range(nbad):
        if try_k(i, [False] * nslot):
            ok += 1
    return ok == nbad, ok


def run(name, n, E, u, v, w, width=2):
    Fs, cls = bounds(n, E, u, v, w)
    Fs_set = set(Fs)
    # all splits of all possible buckets: enumerate pairs of forests (multiset union)
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, set()).add(frozenset((F, G)))
    bad_ct = 0
    coef_mismatch = 0
    hall1 = hall2 = 0
    hall2_fail = []
    for mu, pairs in buckets.items():
        bads = []
        slots = []
        for orb in pairs:
            F, G = tuple(orb) if len(orb) == 2 else (tuple(orb)[0], tuple(orb)[0])
            a, b = cls[F], cls[G]
            if a == '1' and b == '5':
                bads.append((F, G))
                continue
            if a == '5' and b == '1':
                bads.append((G, F))
                continue
            key = frozenset((a, b)) if a != b else frozenset((a,))
            wt = 0
            if a == b == 'uw':
                wt = 1 if F == G else 2
            elif a != b and key in W:
                wt = W[key]
            if wt:
                slots.extend([(orb, F, G)] * wt)
        N = len(bads)
        P = len(slots)
        if N != P:
            coef_mismatch += 1
        bad_ct += N
        if not bads:
            continue
        # adjacency
        for wd, ctr in ((1, 'h1'), (width, 'h2')):
            adjs = []
            for (F, G) in bads:
                ids = []
                for si, (orb, Fp, Gp) in enumerate(slots):
                    hit = False
                    for (X, Y) in ((Fp, Gp), (Gp, Fp)):
                        A = X - F
                        if not A or len(A) > wd:
                            continue
                        if A <= (G - F) and X == (F | A) and Y == (G - A):
                            hit = True
                            break
                    if hit:
                        ids.append(si)
                adjs.append(sorted(set(ids)))
            ok, got = match(adjs, len(bads), len(slots))
            if ok:
                if ctr == 'h1':
                    hall1 += 1
                else:
                    hall2 += 1
            elif ctr == 'h2':
                hall2_fail.append((mu, N, P, got))
    withbad = set()
    for mu, pairs in buckets.items():
        for orb in pairs:
            F, G = tuple(orb) if len(orb) == 2 else (tuple(orb)[0], tuple(orb)[0])
            a, b = cls[F], cls[G]
            if (a == '1' and b == '5') or (a == '5' and b == '1'):
                withbad.add(mu)
    nb = len(withbad)
    print(f'=== {name}: buckets={len(buckets)} with-bad={nb} bad-pairs={bad_ct} '
          f'N!=P buckets={coef_mismatch} | Hall(w=1)={hall1}/{nb} Hall(w={width})={hall2}/{nb}'
          f' fail={len(hall2_fail)}')
    for t in hall2_fail[:5]:
        print('   HALL-FAIL', [E[i] for i in t[0]], 'N,P,got=', t[1], t[2], t[3])


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
