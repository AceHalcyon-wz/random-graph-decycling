# -*- coding: utf-8 -*-
"""
R1373 -- EXHAUSTIVE gate for the unified B_11 kernel (n = 6).

Fixed markers g=5, a=0, b=1, y1=2, y2=3; single ordinary vertex x=4.
H ranges over ALL subsets of the 10 pairs among {0,1,2,3,4};
e ranges over ALL non-edges of N = H + star.

For every (H, e):
  - G1  exact coefficient gate: per-nu bucket sums == engine [w_e d1d2]D_g
  - bucket-sum >= 0 (i.e. B >=coeff 0 on this instance)
  - transfer matching closes (engine of the certificate)

Usage: python research/r1373_exhaustive.py
"""
import sys
import itertools

PATTERNS = []

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly
from r1364_pathtransfer import is_forest
from r1371_case1_kernel import (build_case1, kuhn2, etype,
                                ftype_of, gtype_of)


def main(maxH=5):
    n = 6
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))  # 10 pairs, no g
    star = [(g, y1), (g, y2)]
    tot = dict(cfg=0, exok=0, exfail=0, badsum=0, dem=0, unm=0,
               dbt=0, idbad=0, cntfail=0)
    global PATTERNS
    bytype = {}
    bad_ex = []
    for maskH in range(1 << len(npairs)):
        Hsz = bin(maskH).count("1")
        if Hsz > maxH:
            continue
        if maskH % 128 == 0:
            print(f"[r1373] H-mask {maskH}/1023, cfg so far {tot['cfg']}",
                  flush=True)
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        N_edges = set(H) | set(star)
        candidates = [p for p in itertools.combinations(range(n), 2)
                      if p not in N_edges]
        for e in candidates:
            tot["cfg"] += 1
            et = etype(e, g, a, b, y1, y2)
            bytype.setdefault(et, [0, 0])
            bytype[et][1] += 1
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            u, v = e
            # engine
            Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
            Beng = {}
            for exps, c in Dp.items():
                if (exps[len(H)] == 1 and exps[mH] == 1
                        and exps[mH + 1] == 1):
                    key = tuple(exps[:len(H)])
                    Beng[key] = Beng.get(key, 0) + c
            Beng = {k: v for k, v in Beng.items() if v != 0}
            bynu0 = {}
            for (nuH, mask_f, mask_g, V) in entries:
                bynu0[nuH] = bynu0.get(nuH, 0) + V
            bynu0 = {k: v for k, v in bynu0.items() if v != 0}
            if bynu0 == Beng:
                tot["exok"] += 1
                bytype[et][0] += 1
            else:
                tot["exfail"] += 1
                if len(bad_ex) < 5:
                    bad_ex.append((H, e, et))
            # bucket sums + six-count identity
            bynu = {}
            for (nuH, mask_f, mask_g, V) in entries:
                bynu.setdefault(nuH, []).append((mask_f, mask_g, V))
            for nu, items in bynu.items():
                s = sum(V for (_, _, V) in items)
                if s < 0:
                    tot["badsum"] += 1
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
                    if ((ft == "ga" and gt == "gb")
                            or (ft == "gb" and gt == "ga")):
                        S3_ += 1
                if s != A_ + Ap_ + S3_ - (S1_ + S2_):
                    tot["idbad"] += 1
                if A_ + Ap_ + S3_ < S1_ + S2_:
                    tot["cntfail"] += 1
                PATTERNS.append((A_, Ap_, S1_, S2_, S3_))
            # matching
            for nu, items in bynu.items():
                demand = [(mf, mg) for (mf, mg, V) in items if V == -1]
                supply = [(mf, mg, V) for (mf, mg, V) in items if V > 0]
                if not demand:
                    continue
                tot["dem"] += len(demand)
                rnodes = []
                for (mf, mg, V) in supply:
                    for _ in range(V):
                        rnodes.append((mf, mg))
                pos_set = {}
                for i, xx in enumerate(rnodes):
                    pos_set.setdefault(xx, []).append(i)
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
                got, _ = kuhn2(adj, len(demand))
                if got < len(demand):
                    tot["unm"] += len(demand) - got
                    tot["dbt"] += 1
    print("== R1373 exhaustive n=6 ==")
    print("totals:", tot)
    print("per-type (exact_ok/total):", {k: tuple(v) for k, v in
                                         sorted(bytype.items())})
    from collections import Counter
    pat = Counter(PATTERNS)
    print("six-count patterns (A,A',S1,S2,S3) top:", pat.most_common(12))
    # sub-inequality probes over patterns
    probes = {
        "S1<=A+S3": all(a + s3 >= s1 for (a, ap, s1, s2, s3) in PATTERNS),
        "S2<=A'+S3": all(ap + s3 >= s2 for (a, ap, s1, s2, s3) in PATTERNS),
        "S1+S2<=A+A'+S3": all(a + ap + s3 >= s1 + s2
                              for (a, ap, s1, s2, s3) in PATTERNS),
        "S1<=A+A'": all(a + ap >= s1 for (a, ap, s1, s2, s3) in PATTERNS),
        "S2<=A+A'": all(a + ap >= s2 for (a, ap, s1, s2, s3) in PATTERNS),
        "S1+S2<=S3+max(A,A')": all(max(a, ap) + s3 >= s1 + s2
                                   for (a, ap, s1, s2, s3) in PATTERNS),
    }
    print("sub-ineq probes:", probes)
    if bad_ex:
        print("EXACT failures:", bad_ex)


if __name__ == "__main__":
    import sys as _s
    mh = int(_s.argv[1]) if len(_s.argv) > 1 else 5
    main(mh)
