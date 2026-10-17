# -*- coding: utf-8 -*-
"""
R1368 -- joint-kernel weighted (B-) matching certificate for B_11.

Per complementary pair (f, F') (case 2, e = (a,x)):
    V(f,F') = a1*A2 + A1*a2 - s1 - S
with
  f-side : a1 = [g,a,x pairwise separated in f];  s1 = four-point
           separated (incl. b);  a2 = [g !~ b after merging a,x in f].
  F'-side: A1 = [g !~ a];  A2 = [g !~ b];  S = [g,a,b separated].
Value range {-1,0,1,2} (no -2).

Gates:
  G1  engine collision: per-nu bucket sum of V equals the (e-once, star-(1,1))
      coefficient of D_g(N+e) (the engine B_11), at random integer weights.
  G2  weighted matching: per nu bucket, each V=-1 entry needs 1 unit;
      V=+1 supplies 1; V=+2 supplies 2.  Edges = subset moves:
        move-out (subset of f to F'),  move-in (subset of F' to f).
      Kuhn with supply-2 nodes duplicated; report unmet demand.

Usage: python research/r1368_joint_bmatch.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly
from r1364_pathtransfer import is_forest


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


def build_joint(n, H, g, a, b, y1, y2, x):
    e = (a, x)
    star = [(g, y1), (g, y2)]
    edges = H + star
    m = len(edges)
    Fmul = []
    for mask_f in forests(n, edges):
        ff = comps(n, edges, mask_f)
        if ff(a) == ff(x):
            continue
        a1 = 1 if (ff(g) != ff(a) and ff(g) != ff(x)) else 0
        s1 = 1 if (a1 and ff(g) != ff(b) and ff(a) != ff(b) and
                   ff(x) != ff(b)) else 0
        Ca, Cx, Cb, Cg = ff(a), ff(x), ff(b), ff(g)
        gb = (Cg == Cb) or \
            (Cg == Ca and (Cb == Ca or Cb == Cx)) or \
            (Cg == Cx and (Cb == Cx or Cb == Ca))
        a2 = 0 if gb else 1
        Fmul.append((mask_f, a1, s1, a2))
    Gmul = []
    for mask_g in forests(n, edges):
        fg = comps(n, edges, mask_g)
        A1 = 1 if (fg(g) != fg(a)) else 0
        A2 = 1 if (fg(g) != fg(b)) else 0
        S = 1 if (A1 and A2 and fg(a) != fg(b)) else 0
        Gmul.append((mask_g, A1, A2, S))
    entries = []
    for (mask_f, a1, s1, a2) in Fmul:
        for (mask_g, A1, A2, S) in Gmul:
            if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                continue
            if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                continue
            V = a1 * A2 + A1 * a2 - s1 - S
            ef = monom(m, mask_f)
            eg = monom(m, mask_g)
            nuH = tuple(u + v for u, v in zip(ef[:-2], eg[:-2]))
            entries.append((nuH, mask_f, mask_g, V))
    return entries, edges, m


def main(trials=8, seed=1368):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    okG1 = failG1 = 0
    TOTD = UNMET = DB = 0
    valset = set()
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        entries, edges, m = build_joint(n, H, g, a, b, y1, y2, x)
        for (_, _, _, V) in entries:
            valset.add(V)
        # G1: engine collision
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
        for (nuH, mask_f, mask_g, V) in entries:
            p = V
            for i, w in enumerate(wts[:-2]):
                if mask_f >> i & 1:
                    p *= w
                if mask_g >> i & 1:
                    p *= w
            v_buck += p
        if v_eng == v_buck:
            okG1 += 1
        else:
            failG1 += 1
            if failG1 <= 3:
                print("G1-FAIL:", H, x, v_eng, v_buck)
        # G2: weighted matching per nu
        bynu = {}
        for (nuH, mask_f, mask_g, V) in entries:
            bynu.setdefault(nuH, []).append((mask_f, mask_g, V))
        for nu, items in bynu.items():
            demand = [(mf, mg) for (mf, mg, V) in items if V == -1]
            supply = [(mf, mg, V) for (mf, mg, V) in items if V > 0]
            if not demand:
                continue
            TOTD += len(demand)
            # right nodes: each supply entry with capacity V
            rnodes = []
            for (mf, mg, V) in supply:
                for _ in range(V):
                    rnodes.append((mf, mg))
            raddr = list(range(len(rnodes)))
            pos_set = {}
            for i, x2 in enumerate(rnodes):
                pos_set.setdefault(x2, []).append(i)
            adj = []
            for (mf, mg) in demand:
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
                            if ff3(a) != ff3(x) and (fm2, gm2) in pos_set:
                                tgts.update(pos_set[(fm2, gm2)])
                    if all(mg >> i & 1 for i in S):
                        fm2, gm2 = mf, mg
                        for i in S:
                            fm2 |= (1 << i)
                            gm2 &= ~(1 << i)
                        if is_forest(n, edges, fm2):
                            ff3 = comps(n, edges, fm2)
                            if ff3(a) != ff3(x) and (fm2, gm2) in pos_set:
                                tgts.update(pos_set[(fm2, gm2)])
                adj.append(tgts)
            got = kuhn(adj, len(demand))
            if got < len(demand):
                UNMET += len(demand) - got
                DB += 1
    print(f"== R1368: G1 ok {okG1} fail {failG1}; value range {sorted(valset)}; "
          f"demand {TOTD}, unmet {UNMET}, deficit buckets {DB} ==")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1368
    main(tr, sd)
