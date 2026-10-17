# -*- coding: utf-8 -*-
"""
R1365 -- perfect matching certificate for the X_a per-monomial cancellation.

Per monomial nu (star-complementary pairs (f, F') with mult(f)+mult(F')=nu):
  L-nodes: entries with K = -1  (f in s1, g ~ b in F')
  R-nodes: entries with K = +1  (f in a1 minus s1, g !~ b in F')
  Edge L -> R: exists a subset S of the g-b path P (of F') with
      S disjoint from f, f* = f | S forest, F'* = F' & ~S, and
      (f*, F'*) in R.  (nu is preserved automatically: each edge of S
      moves from F' to f, multiplicity sum invariant.)
Kuhn maximum matching per bucket: report unmatched count.  Zero unmatched
<=> per-nu injection exists <=> exact cancellation (count inequality).

Usage: python research/r1365_kuhn_match.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1364_pathtransfer import is_forest, path_edges


def kuhn(adj, nL):
    matchR = {}

    def try_(u, seen):
        for v in adj[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in matchR or try_(matchR[v], seen):
                matchR[v] = u
                return True
        return False
    cnt = 0
    for u in range(nL):
        if try_(u, set()):
            cnt += 1
    return cnt


def run_case(H, x, n=7, g=6, a=0, b=1, y1=2, y2=3):
    e = (a, x)
    star = [(g, y1), (g, y2)]
    edges = H + star
    m = len(edges)
    Fmul = []
    Gmul = []
    for mask_f in forests(n, edges):
        ff = comps(n, edges, mask_f)
        if ff(a) == ff(x):
            continue
        fa3 = (ff(g) != ff(a)) and (ff(g) != ff(x))
        fa4 = fa3 and (ff(g) != ff(b)) and (ff(a) != ff(b)) and \
            (ff(x) != ff(b))
        Fmul.append((mask_f, fa3, fa4))
    for mask_g in forests(n, edges):
        fg = comps(n, edges, mask_g)
        Gmul.append((mask_g, fg(g) == fg(b)))
    entries = []
    for (mask_f, fa3, fa4) in Fmul:
        for (mask_g, gb) in Gmul:
            if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                continue
            if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                continue
            K = (1 if fa3 else 0) * (0 if gb else 1) - \
                (1 if fa4 else 0)
            ef = monom(m, mask_f)
            eg = monom(m, mask_g)
            nu = tuple(u + v for u, v in zip(ef, eg))
            entries.append((nu, mask_f, mask_g, K))
    bynu = {}
    for (nu, mf, mg, K) in entries:
        bynu.setdefault(nu, []).append((mf, mg, K))
    totneg = 0
    totunmatched = 0
    deficit_buckets = 0
    for nu, items in bynu.items():
        pos = {(mf, mg) for (mf, mg, K) in items if K == 1}
        negs = [(mf, mg) for (mf, mg, K) in items if K == -1]
        if not negs:
            continue
        totneg += len(negs)
        adj = []
        for (mf, mg) in negs:
            P = path_edges(n, edges, mg, g, b)
            tgts = set()
            for sub in range(1, 1 << len(P)):
                seg = [P[t] for t in range(len(P)) if sub >> t & 1]
                if any(mf >> i & 1 for i in seg):
                    continue
                fm2 = mf
                for i in seg:
                    fm2 |= (1 << i)
                if not is_forest(n, edges, fm2):
                    continue
                gm2 = mg
                for i in seg:
                    gm2 &= ~(1 << i)
                if (fm2, gm2) in pos:
                    tgts.add((fm2, gm2))
            adj.append(tgts)
        got = kuhn(adj, len(negs))
        if got < len(negs):
            totunmatched += len(negs) - got
            deficit_buckets += 1
    return totneg, totunmatched, deficit_buckets


def main(trials=10, seed=5150):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    NEG = UNM = DB = 0
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        tn, tu, db = run_case(H, x)
        NEG += tn
        UNM += tu
        DB += db
    print(f"== R1365 Kuhn matching: negs {NEG}, unmatched {UNM}, "
          f"deficit buckets {DB} ==")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 5150
    main(tr, sd)
