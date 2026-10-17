# -*- coding: utf-8 -*-
"""
R1369 -- case-1 (Res) as a matching problem (unify with R1368 machinery).

Case 1: e = (u,v) internal, touching no marker.  t = (Res) = T1 - T2 =
[d1d2](A1_uv * Q) - [d1d2](R * S)   (after cancellation of A1_uv*S).
Pair kernel: K(f,F') = A1uv(f) * Q(F') - R(f) * S(F')  in {-1,0,1},
  f ranges over forests of N with u!~v (F = f+e forest),
  A1uv(f) = [g !~ a](f),
  R(f)   = [g ~ a](f)          (since domain gives u !~ v),
  Q(F')  = [g !~ b](F') and not S(F'),
  S(F')  = [g,a,b pairwise separated](F').

Gates:
  G1 collision: bucket sum over nu (H-part multiset) equals engine
     B/2 = [w_e^1 d1d2] D_g(N+e) / 2, random integer weights.
  G2 matching: per nu, Kuhn from negatives (K=-1) to positives (K=+1),
     edges = subset move-out/in (same as R1368; move-out requires
     u!~v preserved automatically, move-in requires f* forest and u!~v).

Usage: python research/r1369_res_match.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly
from r1364_pathtransfer import is_forest
from r1368_joint_bmatch import kuhn


def build_res(n, H, g, a, b, y1, y2, e):
    u, v = e
    star = [(g, y1), (g, y2)]
    edges = H + star
    m = len(edges)
    Fmul = []
    for mask_f in forests(n, edges):
        ff = comps(n, edges, mask_f)
        if ff(u) == ff(v):
            continue
        A1uv = 1 if (ff(g) != ff(a)) else 0
        Rf = 1 if (ff(g) == ff(a)) else 0
        Fmul.append((mask_f, A1uv, Rf))
    Gmul = []
    for mask_g in forests(n, edges):
        fg = comps(n, edges, mask_g)
        S = 1 if (fg(g) != fg(a) and fg(g) != fg(b) and
                  fg(a) != fg(b)) else 0
        A2 = 1 if (fg(g) != fg(b)) else 0
        Q = 1 if (A2 and not S) else 0
        Gmul.append((mask_g, Q, S))
    entries = []
    for (mask_f, A1uv, Rf) in Fmul:
        for (mask_g, Q, S) in Gmul:
            if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                continue
            if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                continue
            K = A1uv * Q - Rf * S
            ef = monom(m, mask_f)
            eg = monom(m, mask_g)
            nuH = tuple(x + y2x for x, y2x in zip(ef[:-2], eg[:-2]))
            entries.append((nuH, mask_f, mask_g, K))
    return entries, edges, m


def main(trials=8, seed=1369):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    okG1 = failG1 = 0
    TOTNEG = UNM = DB = 0
    valset = set()
    for trial in range(trials):
        e = (4, 5)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        entries, edges, m = build_res(n, H, g, a, b, y1, y2, e)
        for (_, _, _, K) in entries:
            valset.add(K)
        # engine: B/2 at random weights
        Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
        Beng = {}
        for exps, c in Dp.items():
            if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 1:
                key = tuple(exps[:len(H)])
                Beng[key] = Beng.get(key, 0) + c
        Beng = {k: v for k, v in Beng.items() if v != 0}
        wts = [rnd.randint(1, 4) for _ in range(m)]
        v_eng = 0
        for key, c in Beng.items():
            p = c
            for w, k in zip(wts[:-2], key):
                if k:
                    p *= w ** k
            v_eng += p
        v_buck = 0
        for (nuH, mask_f, mask_g, K) in entries:
            p = K
            for i, w in enumerate(wts[:-2]):
                if mask_f >> i & 1:
                    p *= w
                if mask_g >> i & 1:
                    p *= w
            v_buck += p
        if v_eng == 2 * v_buck:
            okG1 += 1
        else:
            failG1 += 1
            if failG1 <= 3:
                print("G1-FAIL:", H, v_eng, 2 * v_buck)
        # matching
        bynu = {}
        for (nuH, mask_f, mask_g, K) in entries:
            bynu.setdefault(nuH, []).append((mask_f, mask_g, K))
        for nu, items in bynu.items():
            pos = {(mf, mg) for (mf, mg, K) in items if K == 1}
            negs = [(mf, mg) for (mf, mg, K) in items if K == -1]
            if not negs:
                continue
            TOTNEG += len(negs)
            adj = []
            for (mf, mg) in negs:
                tgts = set()
                for sub in range(1, 1 << m):
                    S = [i for i in range(m) if sub >> i & 1]
                    if all(mf >> i & 1 for i in S):
                        fm2, gm2 = mf, mg
                        for i in S:
                            fm2 &= ~(1 << i)
                            gm2 |= (1 << i)
                        if is_forest(n, edges, gm2):
                            ff3 = comps(n, edges, fm2)
                            if (fm2, gm2) in pos:
                                tgts.add((fm2, gm2))
                    if all(mg >> i & 1 for i in S):
                        fm2, gm2 = mf, mg
                        for i in S:
                            fm2 |= (1 << i)
                            gm2 &= ~(1 << i)
                        if is_forest(n, edges, fm2):
                            ff3 = comps(n, edges, fm2)
                            if (fm2, gm2) in pos:
                                tgts.add((fm2, gm2))
                adj.append(tgts)
            got = kuhn(adj, len(negs))
            if got < len(negs):
                UNM += len(negs) - got
                DB += 1
    print(f"== R1369: G1 ok {okG1} fail {failG1}; K-range {sorted(valset)}; "
          f"negs {TOTNEG}, unmatched {UNM}, deficit buckets {DB} ==")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1369
    main(tr, sd)
