"""R2430-A part 2: exact labeled census of minimal pf-witnesses + first moment.

Closed forms (ell = number of vertices, simple graphs, no parallel edges):
  theta(a,b,c): a<=b<=c, a+b+c=ell+1, a,b,c>=1, at most one part =1.
      count = ell! / (2 * prod_v mult_v!)
  figure8(a,b): 3<=a<=b, a+b=ell+1.
      count = ell!/4 if a<b else ell!/8
  dumbbell(a,b,t): 3<=a<=b, t>=1, a+b+t=ell+1.
      count = ell!/4 if a<b else ell!/8
  K4: ell=4, count 1 (excess 3).
All other minimal witnesses: none (part 1 gate).

First moment on G(n,p), p=c/n, INDUCED witnesses:
  E[W_ell] = binom(n,ell) * [ L2(ell) p^(ell+1) (1-p)^(C(ell,2)-ell-1)
                              + L3(ell) p^(ell+2) (1-p)^(C(ell,2)-ell-2) ]
with L2 = theta+figure8+dumbbell counts, L3 = 1 iff ell=4 else 0.

Rigorous consequence (Markov): if sum_{ell<=L} E[W_ell] -> 0 then whp s_min > L.
"""
import itertools
import json
import math
import os
import sys
from collections import Counter
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from witness_class import (minimal_witness, classify, excess, is_pf,
                           is_pf_core, connected)

OUT = os.path.join(os.path.dirname(__file__), "..", "..",
                   "decycling_results", "finiten", "r2430_witness_census.json")


import functools


@functools.lru_cache(maxsize=None)
def _census_cached(ell):
    return _census_impl(ell)


def census_formula(ell):
    return _census_cached(ell)


def _census_impl(ell):
    th = f8 = db = 0
    parts = []
    for a in range(1, ell + 1):
        for b in range(a, ell + 1):
            c = ell + 1 - a - b
            if c < b or c < 1:
                continue
            if a == 1 and b == 1:
                continue                      # parallel edge
            mult = Counter([a, b, c])
            den = 2 * math.prod(math.factorial(v) for v in mult.values())
            n = math.factorial(ell) // den
            th += n
            parts.append(("theta", (a, b, c), n))
    for a in range(3, ell + 1):
        b = ell + 1 - a
        if b < a or b < 3:
            continue
        n = math.factorial(ell) // (4 if a < b else 8)
        f8 += n
        parts.append(("figure8", (a, b), n))
    for a in range(3, ell + 1):
        for b in range(a, ell + 1):
            t = ell + 1 - a - b
            if t < 1:
                continue
            n = math.factorial(ell) // (4 if a < b else 8)
            db += n
            parts.append(("dumbbell", (a, b, t), n))
    k4 = 1 if ell == 4 else 0
    return dict(theta=th, figure8=f8, dumbbell=db, K4=k4,
                L2=th + f8 + db, L3=k4, parts=parts)


def brute(ell):
    """exhaustive over edge sets of size ell+1 (excess 2) and ell+2 (excess 3)."""
    pairs = list(itertools.combinations(range(ell), 2))
    cnt = Counter()
    for e in (ell + 1, ell + 2):
        if e > len(pairs):
            continue
        for es in itertools.combinations(pairs, e):
            if not connected(ell, es):
                continue
            if not minimal_witness(ell, es):
                continue
            cnt[classify(ell, es)] += 1
    return cnt


def structural_engine(ell):
    """Independent engine: build every labeled theta/figure8/dumbbell/K4 directly,
    dedupe by edge set, and verify each is a minimal witness."""
    seen = set()
    cnt = Counter()
    V = list(range(ell))
    # theta: ordered branch pair + 3 directed internal sequences
    for u, w in itertools.permutations(V, 2):
        rest = [v for v in V if v not in (u, w)]
        for a in range(1, ell):
            for b in range(1, ell):
                c = ell + 1 - a - b
                if c < 1 or a + b + c != ell + 1:
                    continue
                if a - 1 + b - 1 + c - 1 != len(rest):
                    continue
                for A in itertools.combinations(rest, a - 1):
                    r2 = [v for v in rest if v not in A]
                    for B in itertools.combinations(r2, b - 1):
                        C = tuple(v for v in r2 if v not in B)
                        for pa in itertools.permutations(A):
                            for pb in itertools.permutations(B):
                                for pc in itertools.permutations(C):
                                    es = set()
                                    for path in ((u,) + pa + (w,),
                                                 (u,) + pb + (w,),
                                                 (u,) + pc + (w,)):
                                        for x, y in zip(path, path[1:]):
                                            es.add((min(x, y), max(x, y)))
                                    if len(es) != ell + 1:
                                        continue
                                    key = frozenset(es)
                                    if key in seen:
                                        continue
                                    seen.add(key)
                                    cnt["theta"] += 1
    # figure8 / dumbbell via cycle pairs
    for a in range(3, ell + 1):
        for b in range(3, ell + 1):
            t = ell + 1 - a - b
            if t < 0:
                continue
            if t == 0:      # figure8: shared vertex
                for ctr in V:
                    rest = [v for v in V if v != ctr]
                    if len(rest) != a - 1 + b - 1:
                        continue
                    for A in itertools.combinations(rest, a - 1):
                        B = tuple(v for v in rest if v not in A)
                        for ca in itertools.permutations(A):
                            for cb in itertools.permutations(B):
                                es = set()
                                p1 = (ctr,) + ca + (ctr,)
                                p2 = (ctr,) + cb + (ctr,)
                                for path in (p1, p2):
                                    for x, y in zip(path, path[1:]):
                                        es.add((min(x, y), max(x, y)))
                                if len(es) != a + b:
                                    continue
                                key = frozenset(es)
                                if key in seen:
                                    continue
                                seen.add(key)
                                cnt["figure8"] += 1
            else:           # dumbbell: path of t edges between the two cycles
                need = (a - 1) + (b - 1) + (t - 1)
                if need != ell - 2:
                    continue
                for u, w in itertools.permutations(V, 2):
                    rest = [v for v in V if v not in (u, w)]
                    for A in itertools.combinations(rest, a - 1):
                        r2 = [v for v in rest if v not in A]
                        for B in itertools.combinations(r2, b - 1):
                            P = tuple(v for v in r2 if v not in B)
                            if len(P) != t - 1:
                                continue
                            for ca in itertools.permutations(A):
                                for cb in itertools.permutations(B):
                                    for pp in itertools.permutations(P):
                                        es = set()
                                        p1 = (u,) + ca + (u,)
                                        p2 = (w,) + cb + (w,)
                                        mid = (u,) + pp + (w,)
                                        for path in (p1, p2, mid):
                                            for x, y in zip(path, path[1:]):
                                                es.add((min(x, y), max(x, y)))
                                        if len(es) != ell + 1:
                                            continue
                                        key = frozenset(es)
                                        if key in seen:
                                            continue
                                        seen.add(key)
                                        cnt["dumbbell"] += 1
    if ell == 4:
        es = frozenset(itertools.combinations(range(4), 2))
        if es not in seen:
            seen.add(es)
            cnt["K4"] += 1
    # verify every constructed graph really is a minimal witness
    bad = 0
    for key in seen:
        es = sorted(key)
        if not minimal_witness(ell, es):
            bad += 1
    return cnt, bad, len(seen)


def first_moment(n, c, ell, cm):
    """log E[W_ell] via mpmath dps=60 on the EXACT integer census formula.
    Returns (logE, E_as_float). Census counts are exact integers; only the
    evaluation of p=c/n powers is high-precision floating (threshold location)."""
    import mpmath as mp
    mp.mp.dps = 60
    n, c, ell = mp.mpf(n), mp.mpf(c), int(ell)
    p = c / n
    q = 1 - p
    L2, L3 = cm["L2"], cm["L3"]
    e2 = math.comb(ell, 2) - ell - 1
    e3 = math.comb(ell, 2) - ell - 2
    lb = mp.log(mp.binomial(n, ell))
    t2 = lb + mp.log(L2) + (ell + 1) * mp.log(p) + e2 * mp.log(q) if L2 and e2 >= 0 else None
    t3 = lb + mp.log(L3) + (ell + 2) * mp.log(p) + e3 * mp.log(q) if L3 and e3 >= 0 else None
    if t2 is None and t3 is None:
        return mp.mpf("-inf"), 0.0
    if t3 is None:
        lg = t2
    elif t2 is None:
        lg = t3
    else:
        lg = max(t2, t3) + mp.log1p(mp.exp(-abs(t2 - t3)))
    return lg, float(mp.exp(lg)) if lg < 700 else float("inf")


def main():
    res = {}
    # --- census cross-check: formula vs brute force (ell<=7) vs structural (ell<=6)
    census = {}
    for ell in range(4, 9):
        census[ell] = census_formula(ell)
    checks = []
    for ell in range(4, 8):
        bf = brute(ell)
        fm = census[ell]
        ok = (bf.get("theta", 0) == fm["theta"]
              and bf.get("figure8", 0) == fm["figure8"]
              and bf.get("dumbbell", 0) == fm["dumbbell"]
              and bf.get("K4", 0) == fm["K4"])
        checks.append(dict(ell=ell, engine="brute_force", brute=dict(bf),
                           formula={k: fm[k] for k in
                                    ("theta", "figure8", "dumbbell", "K4")},
                           match=ok))
        print("brute", ell, dict(bf), "formula",
              {k: fm[k] for k in ("theta", "figure8", "dumbbell", "K4")},
              "MATCH" if ok else "MISMATCH", flush=True)
    for ell in range(4, 7):
        se, bad, tot = structural_engine(ell)
        fm = census[ell]
        ok = (se.get("theta", 0) == fm["theta"]
              and se.get("figure8", 0) == fm["figure8"]
              and se.get("dumbbell", 0) == fm["dumbbell"]
              and se.get("K4", 0) == fm["K4"] and bad == 0)
        checks.append(dict(ell=ell, engine="structural_assembly",
                           counts=dict(se), non_witness_constructed=bad,
                           distinct=tot, match=ok))
        print("structural", ell, dict(se), "bad", bad,
              "MATCH" if ok else "MISMATCH", flush=True)
    res["census_checks"] = checks
    res["census"] = {str(e): {k: v for k, v in census[e].items() if k != "parts"}
                     for e in census}
    res["shape_parts"] = {str(e): census[e]["parts"] for e in (4, 5, 6, 7)}

    # --- exact first moment and threshold, c=3,4,6,10 ; n=10^3..10^8
    tabs = {}
    CEN = {e: census_formula(e) for e in range(4, 80)}
    for c in (3, 4, 6, 10):
        rows = []
        for n in (10**3, 10**4, 10**5, 10**6, 10**7, 10**8):
            # find smallest ell with E[W_ell] >= 1 (exact census, dps=60 eval)
            cum = 0.0
            s0 = None
            per = []
            for ell in range(4, 60):
                cm = CEN[ell]
                if cm["L2"] == 0 and cm["L3"] == 0:
                    continue
                lg, t = first_moment(n, c, ell, cm)
                per.append((ell, t))
                if s0 is None and lg >= 0:
                    s0 = ell
                cum += t
                if s0 is not None and ell > s0 + 3:
                    break
            rows.append(dict(n=n, s0=s0, s0_over_logn=s0 / math.log(n),
                             pred=math.log(n) / math.log(c)
                             - 2 * math.log(math.log(n) / math.log(c))
                             / math.log(c),
                             per_ell=per[:14]))
        tabs[str(c)] = rows
    res["first_moment_threshold"] = tabs

    # --- rigorous Markov lower bound on s_min: largest L with sum_{ell<=L} E<1
    mark = {}
    for c in (3, 4, 6, 10):
        rr = []
        for n in (10**4, 10**6, 10**8):
            cum = 0.0
            L = 3
            for ell in range(4, 80):
                cm = CEN[ell]
                lg, t = first_moment(n, c, ell, cm)
                if cum + t >= 1:
                    break
                cum += t
                L = ell
            rr.append(dict(n=n, L_markov=L, logc_n=math.log(n) / math.log(c),
                           ratio=L / (math.log(n) / math.log(c))))
        mark[str(c)] = rr
    res["markov_lower_bound_smin"] = mark

    # --- discriminative controls on the census formula
    ctl = {}
    fm7 = census_formula(7)
    ctl["accept_theta_ell7"] = (fm7["theta"] == 7560)
    ctl["reject_no_parallel_exclusion"] = (
        census_formula(4)["theta"] == 12)      # wrong: allows (1,1,3)
    ctl["reject_swap_symmetry_missing"] = (fm7["theta"] == 15120)
    ctl["reject_figure8_a2_allowed"] = any(
        p[1][0] < 3 for p in fm7["parts"] if p[0] == "figure8")
    ctl["accept_K4_only_ell4"] = all(
        census_formula(e)["K4"] == (1 if e == 4 else 0) for e in range(4, 9))
    ctl["reject_excess3_family_beyond_K4"] = (census_formula(5)["L3"] != 0)
    res["controls"] = ctl
    allok = all(c["match"] for c in checks) and ctl["accept_theta_ell7"] \
        and not ctl["reject_no_parallel_exclusion"] \
        and not ctl["reject_swap_symmetry_missing"] \
        and not ctl["reject_figure8_a2_allowed"] \
        and ctl["accept_K4_only_ell4"] \
        and not ctl["reject_excess3_family_beyond_K4"]
    res["gate"] = "PASS" if allok else "FAIL"
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({k: res[k] for k in
                      ("census", "controls", "markov_lower_bound_smin", "gate")},
                     ensure_ascii=False, indent=1, default=str))
    for c in ("3", "4", "6", "10"):
        print("c=", c, [(r["n"], r["s0"], round(r["s0_over_logn"], 4),
                         round(r["pred"], 2)) for r in tabs[c]], flush=True)
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())