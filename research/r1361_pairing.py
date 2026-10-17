# -*- coding: utf-8 -*-
"""
R1361 -- pairing probe for the X_a cancellation (case 2, e = (a,x)).

Negative pair (f, F'):
    f: forest of N with a !~ x, 4-point separated (s1: g,a,b,x all
       pairwise disconnected in f), star-use sb;
    F': forest of N with g ~ b (unique g-b path P), star-use s;
    sb + s = (1,1).
Candidate move: move an edge e_i of P from F' to f:
    f' = f + e_i (needs: e_i not in f, ends in different f-components),
    F'' = F' - e_i (g !~ b automatically; P unique),
    then demand  f' be 3-point separated but not 4-point separated
    (f' in a1 \\ s1), which with F'' == ngb gives a positive kernel +1.
Also require the multiset of edge-uses to be preserved (coefficient level):
    e_i must not occur in f (else multiplicity changes).

Reports: fraction of negative pairs with at least one feasible e_i; per-e_i
position statistics; failure shapes.

Usage: python research/r1361_pairing.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom


def find_fn(n, edges, mask):
    return comps(n, edges, mask)


def path_gb(n, edges, mask):
    """unique g-b path in the forest given by mask; returns edge index list
    (edge indices in 'edges') or None."""
    # BFS/DFS with parent edge tracking (forest -> unique path)
    g, b = 6, 1
    if False:
        pass
    adj = {}
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            adj.setdefault(u, []).append((v, i))
            adj.setdefault(v, []).append((u, i))
    from collections import deque
    par = {g: None}
    q = deque([g])
    while q:
        u = q.popleft()
        if u == b:
            break
        for (w, i) in adj.get(u, []):
            if w not in par:
                par[w] = (u, i)
                q.append(w)
    if b not in par:
        return None
    out = []
    cur = b
    while par[cur] is not None:
        u, i = par[cur]
        out.append(i)
        cur = u
    return out[::-1]


def main(trials=6, seed=1361):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    tot = {"negpairs": 0, "pairable": 0, "nopair": 0}
    fails = []
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        star = [(g, y1), (g, y2)]
        edges = H + star
        Flist = []
        for mask in forests(n, edges):
            f = find_fn(n, edges, mask)
            if f(a) == f(x):
                continue
            if not (f(g) != f(a) and f(g) != f(x) and f(g) != f(b) and
                    f(a) != f(b) and f(x) != f(b)):
                continue
            exps = monom(len(edges), mask)
            sb = (exps[-2], exps[-1])
            Flist.append((mask, sb))
        Glist = []
        for mask in forests(n, edges):
            f = find_fn(n, edges, mask)
            if f(g) != f(b):
                continue
            exps = monom(len(edges), mask)
            s = (exps[-2], exps[-1])
            Glist.append((mask, s))
        for (fm, sb) in Flist:
            for (gm, s) in Glist:
                if (sb[0] + s[0], sb[1] + s[1]) != (1, 1):
                    continue
                tot["negpairs"] += 1
                P = path_gb(n, edges, gm)
                ok = False
                for i in P:
                    u, v = edges[i]
                    # e_i not in f (multiplicity preservation)
                    if fm >> i & 1:
                        continue
                    fu = find_fn(n, edges, fm)
                    if fu(u) == fu(v):
                        continue
                    fm2 = fm | (1 << i)
                    f2 = find_fn(n, edges, fm2)
                    f3 = (f2(g) != f2(a)) and (f2(g) != f2(x))
                    f4 = f3 and (f2(g) != f2(b)) and \
                        (f2(a) != f2(b)) and (f2(x) != f2(b))
                    if f3 and not f4:
                        ok = True
                        break
                if ok:
                    tot["pairable"] += 1
                else:
                    tot["nopair"] += 1
                    if len(fails) < 4:
                        fails.append((H, x, bin(fm), bin(gm)))
    print("== R1361 pairing probe ==", tot)
    for t in fails:
        print("NOPAIR example:", t)


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1361
    main(tr, sd)
