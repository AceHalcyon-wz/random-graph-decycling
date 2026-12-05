"""R2290c: exact rational Wagner-certificate search by binomial squares.

Given an integer multivariate polynomial P (the Rayleigh difference N), look
for a certificate of the form

    P = sum_i lambda_i (w^{p_i} - w^{q_i})^2  +  sum_alpha c_alpha w^alpha,
    lambda_i in Q_{>=0},  c_alpha in Z_{>=0},

i.e. subtract binomial squares until the remainder has NO negative coefficient.
Equivalently solve an LP in the lambda_i and then rationalise the solution and
verify the identity exactly with Fraction arithmetic.  Feasibility gives an
explicit monomial-times-square (Wagner) certificate with rational data, hence
value-level negative correlation at all positive edge weights.

Also: cross-engine check of N against the independent ghost-free Rayleigh
difference engine, and Newton-vertex status of negative monomials.

Output: research/cert/r2290_cert_lp.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

from r2290_square_cert import (class_gfs, certificate, named, simple_graphs,
                               stats)
from r2290_wagner_newton import forest_masks, rayleigh, is_newton_vertex

HERE = os.path.dirname(os.path.abspath(__file__))


def split_candidates(P, m):
    """candidate (p,q) with p,q in {0,1}^m, p<q, p+q a negative exponent of P,
    and 2p,2q present in P with positive enough budget."""
    supp = set(P.keys())
    neg = [a for a, c in P.items() if c < 0]
    even = {}
    for a in supp:
        if all(x % 2 == 0 for x in a):
            even[a] = tuple(x // 2 for x in a)
    cands = []
    for alpha in neg:
        for p, ep in even.items():
            q = tuple(alpha[i] - ep[i] for i in range(m))
            if any(x < 0 or x > 1 for x in q):
                continue
            if q == ep:
                continue
            key2q = tuple(2 * x for x in q)
            if key2q not in even:
                continue
            pair = tuple(sorted((ep, q)))
            cands.append((pair, alpha, p, key2q))
    # de-duplicate
    uniq = {}
    for pair, alpha, bp, bq in cands:
        uniq.setdefault(pair, set()).add(alpha)
    return list(uniq.items())


def solve_lp(P, m, timelimit=60):
    """maximize the total absorbed negative mass subject to nonnegative remainder."""
    cands = split_candidates(P, m)
    if not cands:
        return {"feasible": False, "reason": "no candidate binomial squares",
                "ncands": 0}
    n = len(cands)
    A = []
    b = []
    supp = sorted(set(P.keys()) |
                  {tuple(2 * x for x in pair[0]) for pair, _ in cands} |
                  {tuple(2 * x for x in pair[1]) for pair, _ in cands})
    idx = {a: i for i, a in enumerate(supp)}
    # for each exponent alpha: c_alpha - sum_{2p=alpha or 2q=alpha} lam + 2 sum_{p+q=alpha} lam >= 0
    for alpha in supp:
        row = np.zeros(n)
        for j, ((p, q), alphas) in enumerate(cands):
            if tuple(2 * x for x in p) == alpha or tuple(2 * x for x in q) == alpha:
                row[j] += 1
            if tuple(p[i] + q[i] for i in range(m)) == alpha:
                row[j] -= 2
        A.append(row)
        b.append(P.get(alpha, 0))
    A = np.array(A, dtype=float)
    b = np.array(b, dtype=float)
    # minimize sum lambda ; feasibility with >=0 constraints
    res = linprog(np.ones(n), A_ub=A, b_ub=b, bounds=(0, None), method="highs")
    if not res.success:
        return {"feasible": False, "reason": res.message, "ncands": n}
    lam_f = res.x
    # exact rationalisation: round to a grid, then verify certificate exactly
    for D in (1, 2, 4, 8, 16, 32, 64, 128, 256, 1024):
        lam = [Fraction(int(round(x * D)), D) for x in lam_f]
        rem = {a: Fraction(c) for a, c in P.items()}
        for j, ((p, q), alphas) in enumerate(cands):
            if lam[j] == 0:
                continue
            kp = tuple(2 * x for x in p)
            kq = tuple(2 * x for x in q)
            km = tuple(p[i] + q[i] for i in range(m))
            rem[kp] = rem.get(kp, 0) - lam[j]
            rem[kq] = rem.get(kq, 0) - lam[j]
            rem[km] = rem.get(km, 0) + 2 * lam[j]
        if all(v >= 0 for v in rem.values()):
            used = [(list(p), list(q), str(l)) for (p, q), _, l in
                    zip([c[0] for c in cands], [None] * n, lam) if l > 0]
            return {"feasible": True, "ncands": n, "nsquares": sum(1 for x in lam if x > 0),
                    "den": D, "lambda": [str(x) for x in lam],
                    "squares": used,
                    "remainder_terms": sum(1 for v in rem.values() if v > 0),
                    "remainder_min": str(min(rem.values()))}
    return {"feasible": False, "reason": "rationalisation failed", "ncands": n}


def cross_check(edges, nv, e, f, m):
    """independent engine: full-graph Rayleigh difference, restricted to H variables."""
    masks = forest_masks(edges, nv)
    R = rayleigh(edges, nv, masks, e, f, m)
    keep = [i for i in range(m) if i not in (e, f)]
    out = {}
    for k, c in R.items():
        if k[e] or k[f]:
            return None, "unexpected e/f coordinate"
        kk = tuple(k[i] for i in keep)
        out[kk] = out.get(kk, 0) + c
    return {k: v for k, v in out.items() if v}, None


def process(name, edges, nv, do_lp=True, max_pairs=None, max_m=13):
    m = len(edges)
    if m > max_m:
        return None
    rec = {"name": name, "n": nv, "m": m, "pairs": 0, "cross_ok": 0,
           "cross_fail": 0, "newton_vertex_neg": 0, "lp_feasible": 0,
           "lp_infeasible": 0, "examples": []}
    pairs = [p for p in combinations(range(m), 2)
             if len(set(edges[p[0]]) | set(edges[p[1]])) == 4]
    if max_pairs:
        pairs = pairs[:max_pairs]
    for e, f in pairs:
        u, v = edges[e]
        a, b = edges[f]
        H = [edges[i] for i in range(m) if i not in (e, f)]
        gf = class_gfs(H, nv, (u, v, a, b))
        N = certificate(gf, m - 2)["N"]
        N2, err = cross_check(edges, nv, e, f, m)
        ok = (N == N2)
        rec["cross_ok" if ok else "cross_fail"] += 1
        rec["pairs"] += 1
        supp = list(N.keys())
        neg = [k for k, c in N.items() if c < 0]
        nvcount = 0
        for alpha in neg[:40]:
            yes, _ = is_newton_vertex(alpha, supp, m - 2)
            nvcount += int(yes)
        rec["newton_vertex_neg"] += nvcount
        if do_lp:
            r = solve_lp(N, m - 2)
            rec["lp_feasible" if r["feasible"] else "lp_infeasible"] += 1
            if len(rec["examples"]) < 3:
                rec["examples"].append({"e": e, "f": f, "cross_ok": ok,
                                       "N": stats(N), "lp": {k: v for k, v in r.items()
                                                             if k not in ("lambda", "squares")},
                                       "nsquares": r.get("nsquares", 0)})
    return rec


def main():
    todo = []
    for name, E in named().items():
        nv = max(max(e) for e in E) + 1
        todo.append((name, E, nv))
    for n in (4, 5):
        for i, E in enumerate(simple_graphs(n)):
            if len(E) > 9:
                continue
            todo.append((f"G{n}_{i}", [tuple(x) for x in E], n))
    print("graphs", len(todo), flush=True)
    out = []
    for i, (name, E, nv) in enumerate(todo):
        r = process(name, E, nv, do_lp=True, max_pairs=6, max_m=13)
        if r:
            out.append(r)
        if i % 100 == 0:
            print("done", i, flush=True)
    summary = {"graphs": len(out),
               "pairs": sum(r["pairs"] for r in out),
               "cross_engine_ok": sum(r["cross_ok"] for r in out),
               "cross_engine_fail": sum(r["cross_fail"] for r in out),
               "newton_vertex_negative_monomials": sum(r["newton_vertex_neg"] for r in out),
               "lp_feasible": sum(r["lp_feasible"] for r in out),
               "lp_infeasible": sum(r["lp_infeasible"] for r in out),
               "fail_examples": [r for r in out if r["lp_infeasible"] or r["cross_fail"]][:6]}
    p = os.path.join(HERE, "r2290_cert_lp.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False)[:4000], flush=True)


if __name__ == "__main__":
    main()
