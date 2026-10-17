# -*- coding: utf-8 -*-
"""
R1366 -- X_b kernel, engine collision, and edge-move matching certificate.

X_b = T1' - T2 = [d1d2](A1*a2) - [d1d2](z1*S)   (case 2, e = (a,x)).
Pair kernel (star-complementary pair (f, F'), f carries the e-side):
    K_b(f, F') = A1(F') * a2(f) - z1(f) * S(F')
with z1(f) == 1 on the domain (a !~ x is the forest condition of f+e),
    a2(f) = [g !~ b after merging a,x](f),
    A1(F') = [g !~ a](F'), S(F') = [g,a,b 3-point separated](F').

Gates:
  G1  engine collision: per-nu H-part coefficient of X_b (computed via the
      sharded class machinery of r1359) equals the kernel-side bucket sum,
      evaluated at random integer weights.
  G2  matching: per nu bucket, Kuhn max matching from negative entries
      (K_b = -1: S(F')=1 and a2(f)=0) to positive entries (K_b = +1:
      A1(F')=1, a2(f)=1, S(F')=0), with edges = edge moves:
        move-out: S subset of f, f* = f - S, F'* = F' + S (F'* forest)
        move-in : S subset of F', f* = f + S, F'* = F' - S (f* forest, a !~ x)
      nu preserved automatically (each moved edge: +1/-1 across sides).

Usage: python research/r1366_xb_match.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1354c_b_verify import classes_star
from r1359_case2 import shard, muld, take_dd
from r1364_pathtransfer import is_forest
from r1365_kuhn_match import kuhn


def build_cases(n, H, g, a, b, y1, y2, x):
    """enumerate entries with kernels K_a, K_b and H-part of nu."""
    e = (a, x)
    star = [(g, y1), (g, y2)]
    edges = H + star
    m = len(edges)
    # engine side X_b
    A1f, A2f, Zf, Sf = classes_star(n, H + [e], star, g, a, b,
                                    eidx=len(H))
    A1n, A2n, Zn, Sn = classes_star(n, H, star, g, a, b)
    A1s = shard(A1n, 0)
    a2s = shard(A2f, 1)
    z1s = shard(Zf, 1)
    Ss = shard(Sn, 0)
    T1p = take_dd(muld(A1s, a2s))
    T2 = take_dd(muld(z1s, Ss))
    XB = {}
    for k, c in T1p.items():
        XB[k] = XB.get(k, 0) + c
    for k, c in T2.items():
        XB[k] = XB.get(k, 0) - c
    XB = {k: v for k, v in XB.items() if v != 0}
    # kernel side
    Fmul = []
    for mask_f in forests(n, edges):
        ff = comps(n, edges, mask_f)
        if ff(a) == ff(x):
            continue
        # a2 = [g !~ b](f + e); merge a,x: g~m b iff g~b in f, or g touches
        # the {a,x} component and b touches it as well (a~b / a~x / x~b
        # links in f).
        Ca, Cx, Cb, Cg = ff(a), ff(x), ff(b), ff(g)
        gb = (Cg == Cb) or \
            (Cg == Ca and (Cb == Ca or Cb == Cx)) or \
            (Cg == Cx and (Cb == Cx or Cb == Ca))
        a2 = 0 if gb else 1
        Fmul.append((mask_f, a2))
    Gmul = []
    for mask_g in forests(n, edges):
        fg = comps(n, edges, mask_g)
        A1 = 1 if (fg(g) != fg(a)) else 0
        S = 1 if (fg(g) != fg(a) and fg(g) != fg(b) and fg(a) != fg(b)) \
            else 0
        Gmul.append((mask_g, A1, S))
    entries = []
    for (mask_f, a2) in Fmul:
        for (mask_g, A1, S) in Gmul:
            if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                continue
            if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                continue
            Kb = A1 * a2 - S
            ef = monom(m, mask_f)
            eg = monom(m, mask_g)
            nuH = tuple(u + v for u, v in zip(ef[:-2], eg[:-2]))
            entries.append((nuH, mask_f, mask_g, Kb))
    return XB, entries, edges, m


def main(trials=8, seed=1366):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    okG1 = failG1 = 0
    TOTNEG = UNM = DB = 0
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        XB, entries, edges, m = build_cases(n, H, g, a, b, y1, y2, x)
        # G1 collision at random weights
        wts = [rnd.randint(1, 4) for _ in range(m)]
        v_eng = 0
        for exps, c in XB.items():
            p = c
            for w, k in zip(wts[:-2], exps):
                if k:
                    p *= w ** k
            v_eng += p
        v_buck = 0
        for (nuH, mask_f, mask_g, Kb) in entries:
            p = Kb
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
        # G2 matching per nu bucket
        bynu = {}
        for (nuH, mask_f, mask_g, Kb) in entries:
            bynu.setdefault(nuH, []).append((mask_f, mask_g, Kb))
        for nu, items in bynu.items():
            pos = {(mf, mg) for (mf, mg, K) in items if K == 1}
            negs = [(mf, mg) for (mf, mg, K) in items if K == -1]
            if not negs:
                continue
            TOTNEG += len(negs)
            adj = []
            for (mf, mg) in negs:
                tgts = set()
                # move-out: S subset of f  (f -> F')
                for sub in range(1, 1 << m):
                    S = [i for i in range(m) if sub >> i & 1]
                    if any(not (mf >> i & 1) for i in S):
                        continue
                    fm2 = mf
                    gm2 = mg
                    for i in S:
                        fm2 &= ~(1 << i)
                        gm2 |= (1 << i)
                    if not is_forest(n, edges, gm2):
                        continue
                    fm3 = fm2
                    ff3 = comps(n, edges, fm3)
                    if ff3(a) == ff3(x):
                        continue
                    if (fm2, gm2) in pos:
                        tgts.add((fm2, gm2))
                if not tgts:
                    # move-in: S subset of F' (F' -> f)
                    for sub in range(1, 1 << m):
                        S = [i for i in range(m) if sub >> i & 1]
                        if any(not (mg >> i & 1) for i in S):
                            continue
                        fm2 = mf
                        gm2 = mg
                        for i in S:
                            fm2 |= (1 << i)
                            gm2 &= ~(1 << i)
                        if not is_forest(n, edges, fm2):
                            continue
                        ff3 = comps(n, edges, fm2)
                        if ff3(a) == ff3(x):
                            continue
                        if (fm2, gm2) in pos:
                            tgts.add((fm2, gm2))
                adj.append(tgts)
            got = kuhn(adj, len(negs))
            if got < len(negs):
                UNM += len(negs) - got
                DB += 1
    print(f"== R1366: G1 collision ok {okG1} fail {failG1}; "
          f"negs {TOTNEG}, unmatched {UNM}, deficit buckets {DB} ==")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1366
    main(tr, sd)
