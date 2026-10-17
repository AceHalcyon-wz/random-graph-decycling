# -*- coding: utf-8 -*-
"""
R1371 -- case-1 (e touches no marker) CORRECTED pair kernel.

Finding (R1370): R1354-D's class identities a1 = A1[u!~v] etc. are FALSE
in general -- there are "crossing" forests f (u!~v, adding e changes the
(g,a,b)-connectivity), and then
    a1 = A1[u!~v] - Dr_a1,  a2 = A2[u!~v] - Dr_a2,  s1 = S[u!~v] - Dr_s1,
    z1 = Z[u!~v]  (exact).
Therefore the case-1 reduction "B = 2(T1-T2) after cancellation of A1uv*S"
is invalid as a polynomial identity (R1369's G1 failure is the symptom).

Correct pair kernel (f, F' = two copies, complementary star usage):
    V(f,F') = alpha1(f)*A2(F') + A1(F')*alpha2(f)
              - 1[u!~v](f)*S(F') - sigma(f)
where, with the merge of comp(u),comp(v) in f (only for u!~v f):
    alpha1(f) = [g !~ a in f+e],  alpha2(f) = [g !~ b in f+e],
    sigma(f)  = [g,a,b pairwise separated in f+e],
and A1/A2/S are the (g,a,b)-classes of F' (full, no restriction).
This equals [d1d2](C1) = B = [w_e^1 d1d2] D_g(N+e) identically.

Gates:
  G1  engine collision at random integer weights (must be exact).
  G2  value range + per-nu matching (kuhn) with subset moves
      (move any nonempty subset of H-edges between copies; both must stay
      forests of N; star usage untouched).

Usage: python research/r1371_case1_kernel.py [trials] [seed]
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


def kuhn2(adj, nL):
    """Kuhn matching; returns (count, list of unmatched left ids)."""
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
    matched = set(matchR.values())
    unmatched = [u for u in range(nL) if u not in matched]
    return cnt, unmatched


def build_case1(n, H, g, a, b, y1, y2, e):
    u, v = e
    star = [(g, y1), (g, y2)]
    edges = H + star
    m = len(edges)
    Fmul = []
    for mask_f in forests(n, edges):
        ff = comps(n, edges, mask_f)
        ux = 1 if ff(u) != ff(v) else 0
        cu, cv = ff(u), ff(v)
        cg, ca, cb = ff(g), ff(a), ff(b)
        A1f = 1 if cg != ca else 0
        A2f = 1 if cg != cb else 0
        Sf = 1 if (cg != ca and cg != cb and ca != cb) else 0
        if ux:
            def rep(c):
                return 'M' if c in (cu, cv) else c
            a1 = 1 if rep(cg) != rep(ca) else 0
            a2 = 1 if rep(cg) != rep(cb) else 0
            sg = 1 if (rep(cg) != rep(ca) and rep(cg) != rep(cb)
                       and rep(ca) != rep(cb)) else 0
        else:
            a1 = a2 = sg = 0
        Fmul.append((mask_f, a1, a2, sg, ux, A1f, A2f, Sf))
    Gmul = []
    for mask_g in forests(n, edges):
        fg = comps(n, edges, mask_g)
        A1 = 1 if fg(g) != fg(a) else 0
        A2 = 1 if fg(g) != fg(b) else 0
        S = 1 if (A1 and A2 and fg(a) != fg(b)) else 0
        Gmul.append((mask_g, A1, A2, S))
    entries = []
    for (mask_f, a1, a2, sg, ux, A1f, A2f, Sf) in Fmul:
        for (mask_g, A1, A2, S) in Gmul:
            if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                continue
            if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                continue
            V = a1 * A2 + A1 * a2 - ux * S - sg
            ef = monom(m, mask_f)
            eg = monom(m, mask_g)
            nuH = tuple(x + y2x for x, y2x in zip(ef[:-2], eg[:-2]))
            entries.append((nuH, mask_f, mask_g, V))
    return entries, edges, m


def ftype_of(n, edges, mask, u, v, g, a, b):
    """merge-pattern type of f (with e=(u,v) merge): returns string."""
    ff = comps(n, edges, mask)
    if ff(u) == ff(v):
        return "ux"
    cu, cv = ff(u), ff(v)
    cg, ca, cb = ff(g), ff(a), ff(b)

    def rep(c):
        return 'M' if c in (cu, cv) else c
    gab = rep(cg) == rep(ca)
    gbb = rep(cg) == rep(cb)
    abb = rep(ca) == rep(cb)
    if gab and gbb:
        return "gab"
    if gab:
        return "ga"
    if gbb:
        return "gb"
    if abb:
        return "ab"
    return "sep"


def gtype_of(n, edges, mask, g, a, b):
    fg = comps(n, edges, mask)
    gab = fg(g) == fg(a)
    gbb = fg(g) == fg(b)
    abb = fg(a) == fg(b)
    if gab and gbb:
        return "gab"
    if gab:
        return "ga"
    if gbb:
        return "gb"
    if abb:
        return "ab"
    return "sep"


def etype(e, g, a, b, y1, y2):
    s = set(e)
    if g in s:
        return "touch_g"
    if a in s and b in s:
        return "C_ab"
    if a in s or b in s:
        return "B_touch_ab"
    if y1 in s or y2 in s:
        return "touch_y"
    return "A_plain"


def main(trials=8, seed=1371, n=7, mode="plain"):
    rnd = random.Random(seed)
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    if n > 7:
        g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    if mode == "plain":
        ns = [w for w in range(n) if w not in (g, a, b, y1, y2)]
    else:
        ns = list(range(n))
    okG1 = failG1 = 0
    IDBAD = 0
    CNTFAIL = 0
    okEX = failEX = 0
    TOTD = UNMATCH = DB = 0
    BYSUM = {k: [0, 0] for k in
             ("touch_g", "C_ab", "B_touch_ab", "touch_y", "A_plain")}
    BADSUM = 0
    MINSUM = 10 ** 9
    valset = set()
    TAB = {}
    TAB2 = {}
    for trial in range(trials):
        u, v = sorted(rnd.sample(ns, 2))
        e = (u, v)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5 + (n - 7) * 2)))
        if mode != "plain":
            # e must be a non-edge of N (= H + star)
            if e in H or (g in e and (y1 in e or y2 in e)):
                continue
        N_edges = set(H) | {(g, y1), (g, y2)}
        if e in N_edges:
            continue
        et = etype(e, g, a, b, y1, y2)
        BYSUM[et][1] += 1
        entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
        for (nuH, mask_f, mask_g, V) in entries:
            ft = ftype_of(n, edges, mask_f, u, v, g, a, b)
            gt = gtype_of(n, edges, mask_g, g, a, b)
            TAB.setdefault((ft, gt), set()).add(V)
            TAB2.setdefault((gt, ft), set()).add(V)
        for (_, _, _, V) in entries:
            valset.add(V)
        Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
        Beng = {}
        for exps, c in Dp.items():
            if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 1:
                key = tuple(exps[:len(H)])
                Beng[key] = Beng.get(key, 0) + c
        Beng = {k: v for k, v in Beng.items() if v != 0}
        # exact coefficient gate: per-nu bucket sum == Beng[nu]
        bynu0 = {}
        for (nuH, mask_f, mask_g, V) in entries:
            bynu0[nuH] = bynu0.get(nuH, 0) + V
        bynu0 = {k: v for k, v in bynu0.items() if v != 0}
        if bynu0 == Beng:
            okEX += 1
            BYSUM[et][0] += 1
        else:
            failEX += 1
            if failEX <= 3:
                keys = sorted(set(bynu0) | set(Beng))
                d = [(k, bynu0.get(k, 0), Beng.get(k, 0)) for k in keys
                     if bynu0.get(k, 0) != Beng.get(k, 0)]
                print("EXACT-FAIL:", et, H, e, d[:4])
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
                print("G1-FAIL:", H, e, v_eng, v_buck)
        # G2': per-bucket sum of V must be >= 0 (equivalent to B>=coeff 0)
        bynu = {}
        for (nuH, mask_f, mask_g, V) in entries:
            bynu.setdefault(nuH, []).append((mask_f, mask_g, V))
        for nu, items in bynu.items():
            s = sum(V for (_, _, V) in items)
            if s < MINSUM:
                MINSUM = s
            if s < 0:
                BADSUM += 1
                if BADSUM <= 3:
                    print("BUCKET-SUM<0:", H, e, nu, s)
            # identity gate: s == A + A' + S3 - (S1 + S2)
            A_ = Ap_ = S1_ = S2_ = S3_ = 0
            for (mf, mg, V) in items:
                ft = ftype_of(n, edges, mf, u, v, g, a, b)
                gt = gtype_of(n, edges, mg, g, a, b)
                if ft == "ab":
                    A_ += 1
                if ft != "ux" and gt == "ab":
                    Ap_ += 1
                if ft in ("ab", "sep") and gt == "gab":
                    S1_ += 1
                if ft == "gab" and gt in ("ab", "sep"):
                    S2_ += 1
                if (ft == "ga" and gt == "gb") or (ft == "gb" and gt == "ga"):
                    S3_ += 1
            if s != A_ + Ap_ + S3_ - (S1_ + S2_):
                IDBAD += 1
                if IDBAD <= 3:
                    print("IDENTITY-FAIL:", H, e, nu, s, A_, Ap_, S1_,
                          S2_, S3_)
            if A_ + Ap_ + S3_ < S1_ + S2_:
                CNTFAIL += 1
                if CNTFAIL <= 3:
                    print("COUNT-INEQ-FAIL:", H, e, nu, A_, Ap_, S1_,
                          S2_, S3_)
        for nu, items in bynu.items():
            demand = [(mf, mg) for (mf, mg, V) in items if V == -1]
            supply = [(mf, mg, V) for (mf, mg, V) in items if V > 0]
            if not demand:
                continue
            TOTD += len(demand)
            rnodes = []
            for (mf, mg, V) in supply:
                for _ in range(V):
                    rnodes.append((mf, mg))
            pos_set = {}
            for i, x2 in enumerate(rnodes):
                pos_set.setdefault(x2, []).append(i)
            # complete two-sided transfers: (f,F') -> (f*, F'') with
            # f* = pf in the same bucket, f* reachable iff
            #   (mf \ pf) & mg == 0  and  (pf \ mf) & ~mg == 0
            # (union/multiset + star-complement preserved), and the
            # partner F'' = (mg \ (pf\mf)) | (mf\pf) must be a forest;
            # since the partner of pf within the bucket is unique, the
            # target is exactly the enumerated pair (pf, gm2).
            pfset = sorted(set(pf for (pf, pg, V) in items if V > 0))
            adj = []
            for (mf, mg) in demand:
                tgts = set()
                for pf in pfset:
                    leave = mf & ~pf
                    enter = pf & ~mf
                    if leave & mg:
                        continue
                    if enter & ~mg:
                        continue
                    gm2 = (mg & ~enter) | leave
                    if is_forest(n, edges, gm2) and (pf, gm2) in pos_set:
                        tgts.update(pos_set[(pf, gm2)])
                adj.append(tgts)
            got, unmatched_ids = kuhn2(adj, len(demand))
            if got < len(demand):
                UNMATCH += len(demand) - got
                DB += 1
                if DB <= 4:
                    print("MATCH-DEFICIT:", H, e, nu,
                          "sum", sum(V for (_, _, V) in items))
                    print("   items:",
                          sorted(set((mf, mg, V)
                                     for (mf, mg, V) in items)))
                    print("   negs:", len(demand),
                          "supply units:", len(rnodes))
                    for i in unmatched_ids[:8]:
                        mf, mg = demand[i]
                        print(f"   UNMATCHED f={mf} F={mg} "
                              f"deg={len(adj[i])}")
    print(f"== R1371: G1 ok {okG1} fail {failG1}; EXACT-gate ok {okEX} "
          f"fail {failEX}; V-range {sorted(valset)}; "
          f"bucket-sum<0: {BADSUM} (min {MINSUM}); IDBAD {IDBAD}; CNTFAIL {CNTFAIL}; "
          f"demand {TOTD}, unmatched {UNMATCH}, deficit buckets {DB} ==")
    print("   per-etype (exact_ok / total):",
          {k: tuple(v) for k, v in BYSUM.items() if v[1]})
    order = ["ux", "gab", "ga", "gb", "ab", "sep"]
    gorder = ["gab", "ga", "gb", "ab", "sep"]
    print("   V-table (f-type x F'-type):")
    for ft in order:
        row = []
        for gt in gorder:
            vs = TAB.get((ft, gt))
            row.append("." if not vs else
                       ("{" + ",".join(str(w) for w in sorted(vs)) + "}"))
        print(f"     {ft:4s} " + " ".join(f"{c:>7s}" for c in row))
    print("     cols:", gorder)
    sym_ok = True
    for (ft, gt), vs in TAB.items():
        if "ux" in (ft, gt):
            continue
        vs2 = TAB2.get((ft, gt), set())
        if vs != vs2:
            sym_ok = False
            print("   SYM-MISMATCH:", ft, gt, vs, vs2)
            break
    print("   V-table symmetric on 5x5 standard types:", sym_ok)
    # JSON 落盘（经 decycling.paths.out）
    try:
        import json
        import os
        from decycling import paths
        rec = dict(mode=mode, n=n, trials=trials, seed=seed,
                   exact_ok=okEX, exact_fail=failEX,
                   g1_ok=okG1, g1_fail=failG1,
                   v_range=sorted(valset), bucket_neg=BADSUM,
                   min_bucketsum=MINSUM, identity_fail=IDBAD,
                   count_ineq_fail=CNTFAIL,
                   demand=TOTD,
                   unmatched=UNMATCH, deficit_buckets=DB,
                   per_etype={k: list(v) for k, v in BYSUM.items() if v[1]})
        fn = f"r1371_kernel_{mode}_n{n}_s{seed}.json"
        p = paths.out("finiten", fn)
        with open(p, "w", encoding="utf-8") as f:
            json.dump(rec, f, ensure_ascii=False, indent=1)
        print("   dumped:", p)
    except Exception as exc:  # noqa: BLE001
        print("   (json dump skipped:", exc, ")")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1371
    nn = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    md = sys.argv[4] if len(sys.argv) > 4 else "plain"
    main(tr, sd, nn, md)
