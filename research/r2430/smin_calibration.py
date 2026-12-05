"""R2430-A part 3: calibration separation + rigorous Markov lower bound on s_min.

(a) identity  min{|B| : e(B) > |B|}  ==  min{|W| : W minimal pf-witness}
    (both equal s_min); but the FAMILIES differ, hence the first moments differ.
    R2189-A(ii) used the larger family {B : e(B)>|B|}; its threshold s_0 is a
    LOWER bound for s_min, not s_min itself.
(b) exact rational first moments of both families, n=24..48, c=3.
(c) rigorous bound: E[W_ell] <= c^(ell+1) ell^2 / n  (from L2(ell) <= ell! ell^2,
    binom(n,ell) ell! = (n)_ell <= n^ell, (1-p)^... <= 1), hence
    sum_{ell<=L} E[W_ell] <= c L^3 n^{-eps} for L=(1-eps) log_c n  -> 0.
    Verified numerically at n=10^4..10^12 with the exact census.
"""
import itertools
import json
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from witness_class import minimal_witness, connected, is_pf
from witness_census import census_formula, first_moment

OUT = os.path.join(os.path.dirname(__file__), "..", "..",
                   "decycling_results", "finiten", "r2430_smin_calibration.json")


def smin_excess(n, edges):
    """min |B| with e(B) > |B| over ALL vertex subsets (R2189-A definition)."""
    es = list(set((min(a, b), max(a, b)) for a, b in edges))
    best = None
    for k in range(3, n + 1):
        for B in itertools.combinations(range(n), k):
            s = set(B)
            e = sum(1 for a, b in es if a in s and b in s)
            if e > k:
                return k
    return best


def smin_witness(n, edges):
    """min |W| over induced minimal pf-witnesses (R2410-A definition)."""
    es = list(set((min(a, b), max(a, b)) for a, b in edges))
    for k in range(4, n + 1):
        for B in itertools.combinations(range(n), k):
            s = set(B)
            sub = [(a, b) for a, b in es if a in s and b in s]
            idx = {u: i for i, u in enumerate(B)}
            sub2 = [(idx[a], idx[b]) for a, b in sub]
            if minimal_witness(k, sub2):
                return k
    return None


def census_bound_check(ell):
    """L2(ell) <= ell! * ell^2  (used in the rigorous Markov bound)."""
    cm = census_formula(ell)
    return cm["L2"] <= math.factorial(ell) * ell * ell


def main():
    res = {}
    # (a) identity on all labeled graphs n<=6 and random ER n=7..10
    ident = []
    import random
    rng = random.Random(20261117)
    ntest = 0
    bad = 0
    for n in range(4, 7):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            a, b = smin_excess(n, edges), smin_witness(n, edges)
            ntest += 1
            if a != b:
                bad += 1
                if bad <= 5:
                    ident.append(dict(n=n, edges=edges, excess_def=a,
                                      witness_def=b))
    for n in (7, 8, 9, 10):
        for _ in range(120):
            edges = [(a, b) for a, b in itertools.combinations(range(n), 2)
                     if rng.random() < 3.0 / n]
            a, b = smin_excess(n, edges), smin_witness(n, edges)
            ntest += 1
            if a != b:
                bad += 1
                if bad <= 5:
                    ident.append(dict(n=n, edges=edges, excess_def=a,
                                      witness_def=b))
    res["identity_min_excess_eq_min_witness"] = dict(
        tested=ntest, mismatches=bad, witnesses=ident)

    # (b) exact rational first moments of the two families
    def fam_excess_moment(n, c, ell):
        p = Fraction(c, n)
        q = 1 - p
        M = math.comb(ell, 2)
        s = Fraction(0)
        for e in range(ell + 1, M + 1):
            s += math.comb(M, e) * p ** e * q ** (M - e)
        return math.comb(n, ell) * s

    def fam_witness_moment(n, c, ell):
        cm = census_formula(ell)
        p = Fraction(c, n)
        q = 1 - p
        M = math.comb(ell, 2)
        s = Fraction(0)
        if cm["L2"] and M - ell - 1 >= 0:
            s += cm["L2"] * p ** (ell + 1) * q ** (M - ell - 1)
        if cm["L3"] and M - ell - 2 >= 0:
            s += cm["L3"] * p ** (ell + 2) * q ** (M - ell - 2)
        return math.comb(n, ell) * s

    rows = []
    for n in (24, 32, 40, 48):
        for ell in range(4, 9):
            we = fam_witness_moment(n, 3, ell)
            ex = fam_excess_moment(n, 3, ell)
            rows.append(dict(n=n, ell=ell,
                             E_witness=float(we), E_excess_family=float(ex),
                             ratio=float(ex / we) if we else None,
                             exact_witness=str(we), exact_excess=str(ex)))
    res["first_moment_two_families_c3"] = rows

    # (c) rigorous Markov bound
    bound_ok = all(census_bound_check(e) for e in range(4, 80))
    res["census_bound_L2_le_fact_ell_ell2"] = bound_ok
    mk = []
    for c in (3, 4, 6, 10):
        for n in (10**4, 10**6, 10**8, 10**10, 10**12):
            for eps in (0.1, 0.2, 0.3):
                L = int((1 - eps) * math.log(n) / math.log(c))
                if L < 4:
                    continue
                # exact sum of E[W_ell] for ell<=L via dps=60
                tot = 0.0
                mx = 0.0
                for ell in range(4, L + 1):
                    lg, t = first_moment(n, c, ell, census_formula(ell))
                    tot += t
                    mx = max(mx, t)
                analytic = c * L ** 3 * n ** (-eps)
                mk.append(dict(c=c, n=n, eps=eps, L=L,
                               sum_E=float(tot), analytic_upper=analytic,
                               bound_holds=float(tot) <= analytic,
                               sum_tends_to_0=float(tot) < 1))
    res["markov_bound"] = mk
    res["markov_all_hold"] = all(r["bound_holds"] for r in mk)

    # discriminative controls
    ctl = {}
    ctl["accept_identity"] = (bad == 0)
    # wrong: the two families have the same first moment
    ctl["reject_equal_first_moments"] = all(
        abs(r["ratio"] - 1) < 1e-9 for r in rows if r["ratio"])
    # wrong: L2 bound without the ell^2 factor
    ctl["reject_L2_le_fact"] = all(
        census_formula(e)["L2"] <= math.factorial(e) for e in range(4, 12))
    # wrong: K4 contributes at ell=5
    ctl["reject_K4_at_ell5"] = census_formula(5)["L3"] != 0
    # accept: excess-family moment exceeds witness moment at ell=6 (disconnected
    # two-cycle sets exist)
    r6 = [r for r in rows if r["ell"] == 6 and r["n"] == 48][0]
    ctl["accept_excess_family_larger"] = r6["ratio"] > 1
    res["controls"] = ctl
    ok = (bad == 0 and bound_ok and res["markov_all_hold"]
          and ctl["accept_identity"] and not ctl["reject_equal_first_moments"]
          and not ctl["reject_L2_le_fact"] and not ctl["reject_K4_at_ell5"]
          and ctl["accept_excess_family_larger"])
    res["gate"] = "PASS" if ok else "FAIL"
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({k: res[k] for k in
                      ("identity_min_excess_eq_min_witness", "controls",
                       "markov_all_hold", "census_bound_L2_le_fact_ell_ell2",
                       "gate")}, ensure_ascii=False, indent=1, default=str))
    for r in rows:
        if r["n"] == 48:
            print("n=48 ell=%d E_wit=%.6g E_exc=%.6g ratio=%.4f"
                  % (r["ell"], r["E_witness"], r["E_excess_family"], r["ratio"]))
    for r in mk:
        if r["c"] == 3 and r["eps"] == 0.2:
            print("c=3 eps=.2 n=%g L=%d sumE=%.3g bound=%.3g"
                  % (r["n"], r["L"], r["sum_E"], r["analytic_upper"]))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())