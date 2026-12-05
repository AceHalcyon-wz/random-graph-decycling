# -*- coding: utf-8 -*-
"""R2192-A / stage 3 (second independent engine): symbolic (sympy),
high-precision (mpmath), vectorised (numpy) and large-n-exact (disjoint
union factorisation) verification of the lambda-tilted telescope.

 (S1) sympy polynomial identity, no division:
      F_K(lam) * prod_{k<K} [(n-k) F_k(lam)]
        == binom(n,K) * prod_{k<K} num_k(lam),
      num_k(lam) = sum_{A in PF_k} lam^{e(A)} a_lam(A) computed
      independently from the tree-slot addability criterion.
 (S2) moment / integral representation (mpmath, 50 dps):
      with e_min = lowest degree of F_K and H(lam)=F_K(lam)/lam^{e_min},
        log F_K(1) = log H(0) + int_0^1 (E_lam[e]-e_min)/lam dlam,
        E_lam[e] = lam F_K'(lam)/F_K(lam).
      Collide against the exact integer N_K = F_K(1).
 (S3) large-n exact gate via disjoint-union factorisation (numpy/int
      polynomial convolution): n up to 30, K up to 26, all lam rational.
 (S4) profile analysis of the JSON gate: curvature of log F_K,
      productisation defect vs s_min, sharpness of s_min >= girth+1.

Output: decycling_results/finiten/r2192_lambda_moment.json
"""
import io
import itertools
import json
import math
import os
import sys
from collections import defaultdict
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.join(ROOT, "research", "finiten")
sys.path.insert(0, HERE)
from r2192_telescope import precompute, girth_bfs  # noqa: E402

GATE = os.path.join(ROOT, "decycling_results", "finiten", "r2192_telescope.json")
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2192_lambda_moment.json")


# --------------------------------------------------- integer polynomial helpers
def pmul(a, b):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def padd(a, b):
    r = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return r


def ptrim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def peval(a, lam):
    """exact Fraction evaluation"""
    return sum((Fraction(c) * lam ** j for j, c in enumerate(a)), Fraction(0))


def block_polys(n, edges):
    """F_k(lam) and num_k(lam) as integer polynomial coefficient lists."""
    P = precompute(n, edges)
    N, full, adj, e, ispf = P["N"], P["full"], P["adj"], P["e"], P["ispf"]
    popc = [S.bit_count() for S in range(N)]
    pf = [[] for _ in range(n + 1)]
    for S in range(N):
        if ispf[S]:
            pf[popc[S]].append(S)
    K = max(k for k in range(n + 1) if pf[k])
    Emax = max((e[A] for k in pf for A in k), default=0)
    F = []
    for k in range(n + 1):
        c = [0] * (Emax + 2)
        for A in pf[k]:
            c[e[A]] += 1
        F.append(ptrim(c))
    # num_k : independent path, uses addability and d_A(v)
    NUM = []
    for k in range(n + 1):
        c = [0] * (Emax + 2)
        for A in pf[k]:
            for v in range(n):
                if (A >> v) & 1:
                    continue
                if ispf[A | (1 << v)]:
                    c[e[A] + (adj[v] & A).bit_count()] += 1
        NUM.append(ptrim(c))
    return dict(n=n, K=K, F=F, NUM=NUM, Emax=Emax, edges=edges)


# ---------------------------------------------------------------------- S1
def symbolic_identity(n, edges):
    lam = sp.Symbol("lam")
    B = block_polys(n, edges)
    K = B["K"]
    to_poly = lambda c: sp.Poly(sum(sp.Integer(x) * lam ** j
                                    for j, x in enumerate(c)), lam)
    F = [to_poly(c) for c in B["F"]]
    NUM = [to_poly(c) for c in B["NUM"]]
    lhs = F[K]
    rhs = sp.Integer(1)
    for k in range(K):
        lhs = lhs * (sp.Integer(n - k) * F[k])
        rhs = rhs * NUM[k]
    rhs = rhs * sp.Integer(math.comb(n, K))
    diff = sp.expand(lhs.as_expr() - rhs.as_expr())
    # also check the layer recursion itself
    rec_bad = [k for k in range(K)
               if sp.expand(NUM[k].as_expr() - (k + 1) * F[k + 1].as_expr()) != 0]
    return dict(n=n, edges=edges, K=K,
                polynomial_identity_zero=(sp.Poly(diff, lam).is_zero),
                degree=sp.Poly(diff, lam).degree() if diff != 0 else None,
                layer_recursion_bad=rec_bad,
                F_K_coeffs=[int(x) for x in B["F"][K]],
                NK=int(sum(B["F"][K])))


# ---------------------------------------------------------------------- S2
def moment_integral(n, edges, dps=50):
    B = block_polys(n, edges)
    K = B["K"]
    c = [int(x) for x in B["F"][K]]
    e_min = next(j for j, x in enumerate(c) if x)
    mp.mp.dps = dps
    def Fval(x):
        return sum(mp.mpf(int(a)) * x ** j for j, a in enumerate(c))
    def integrand(x):
        if x == 0:
            # (E_lam[e]-e_min)/lam -> coefficient ratio of first two terms
            if e_min + 1 < len(c) and c[e_min] != 0:
                return mp.mpf(c[e_min + 1]) / mp.mpf(c[e_min])
            return mp.mpf(0)
        Fv = Fval(x)
        Fp = sum(mp.mpf(int(a) * j) * x ** (j - 1) for j, a in enumerate(c) if j)
        Ee = x * Fp / Fv
        return (Ee - e_min) / x
    I = mp.quad(integrand, [0, mp.mpf("0.001"), mp.mpf("0.05"),
                            mp.mpf("0.25"), mp.mpf("0.6"), 1])
    recon = mp.log(c[e_min]) + I
    exact = mp.log(Fval(mp.mpf(1)))
    return dict(n=n, K=K, e_min=e_min, c_min=c[e_min],
                log_NK=float(exact), log_H0_plus_integral=float(recon),
                abs_error=float(abs(recon - exact)),
                integral=float(I), NK=sum(c), edges=edges)


# ---------------------------------------------------------------------- S3
def moment_poly(coeffs, dps=40):
    """log F(1) = log c_min + int_0^1 (E_lam[e]-e_min)/lam, exact collision."""
    mp.mp.dps = dps
    c = [int(x) for x in coeffs]
    e_min = next(j for j, x in enumerate(c) if x)
    def Fval(x):
        return sum(mp.mpf(a) * x ** j for j, a in enumerate(c) if a)
    def integrand(x):
        if x == 0:
            return (mp.mpf(c[e_min + 1]) / mp.mpf(c[e_min])
                    if e_min + 1 < len(c) else mp.mpf(0))
        Fv = Fval(x)
        Fp = sum(mp.mpf(a * j) * x ** (j - 1) for j, a in enumerate(c) if j and a)
        return (x * Fp / Fv - e_min) / x
    I = mp.quad(integrand, [0, mp.mpf("0.001"), mp.mpf("0.05"),
                            mp.mpf("0.25"), mp.mpf("0.6"), 1])
    recon = mp.log(c[e_min]) + I
    exact = mp.log(Fval(mp.mpf(1)))
    return dict(e_min=e_min, c_min=c[e_min], nonzero_terms=sum(1 for x in c if x),
                log_F1=float(exact), reconstructed=float(recon),
                abs_error=float(abs(recon - exact)), integral=float(I))


def disjoint_union_gate(blocks, lam, k_targets):
    """exact F_k, num_k for G = disjoint union; inner-point telescope at k."""
    n = sum(b["n"] for b in blocks)
    K = sum(b["K"] for b in blocks)
    # convolution over blocks of the (size, polynomial) generating function
    DP = {0: [1]}
    for b in blocks:
        ND = defaultdict(lambda: [0])
        for k, poly in DP.items():
            for kb in range(b["K"] + 1):
                ND[k + kb] = padd(ND[k + kb], pmul(poly, b["F"][kb]))
        DP = {k: ptrim(v) for k, v in ND.items()}
    F = [DP.get(k, [0]) for k in range(n + 1)]
    # independent num_k : sum over the block containing the added vertex
    NUM = [None] * (n + 1)
    for k in range(n):
        acc = [0]
        for bi, b in enumerate(blocks):
            # prefix / suffix convolutions of the OTHER blocks
            pre = {0: [1]}
            suf = {0: [1]}
            for bb in blocks[:bi]:
                ND = defaultdict(lambda: [0])
                for kk, poly in pre.items():
                    for kb in range(bb["K"] + 1):
                        ND[kk + kb] = padd(ND[kk + kb], pmul(poly, bb["F"][kb]))
                pre = dict(ND)
            for bb in blocks[bi + 1:]:
                ND = defaultdict(lambda: [0])
                for kk, poly in suf.items():
                    for kb in range(bb["K"] + 1):
                        ND[kk + kb] = padd(ND[kk + kb], pmul(poly, bb["F"][kb]))
                suf = dict(ND)
            for kb in range(b["K"] + 1):
                # (n_b - kb) factor is inside NUM_b already; NUM_b counts
                # ordered pairs (A_b, v) with v outside A_b
                term = b["NUM"][kb]
                for ko, po in pre.items():
                    for kr, pr in suf.items():
                        if ko + kb + kr == k:
                            acc = padd(acc, pmul(pmul(po, term), pr))
        NUM[k] = ptrim(acc)
    # check C4 : NUM_k == (k+1) F_{k+1}, and C5 via pi_k product
    c4_bad = [k for k in range(K) if NUM[k] != [x * (k + 1) for x in F[k + 1]]
              and ptrim(NUM[k]) != ptrim([x * (k + 1) for x in F[k + 1]])]
    prod = Fraction(1)
    for k in range(K):
        fk, nk = peval(F[k], lam), peval(NUM[k], lam)
        if fk == 0:
            continue
        prod *= nk / (Fraction(n - k) * fk)
    lhs = peval(F[K], lam)
    rhs = Fraction(math.comb(n, K)) * prod
    coeffs = [int(x) for x in F[K]]
    # inner-point identity at every requested layer k < K (non-top shell)
    inner = []
    for kt in k_targets:
        if kt < 0 or kt > K or F[kt] == [0]:
            continue
        pr = Fraction(1)
        ok = True
        for j in range(kt):
            fj, nj = peval(F[j], lam), peval(NUM[j], lam)
            if fj == 0:
                ok = False
                break
            pr *= nj / (Fraction(n - j) * fj)
        lk = peval(F[kt], lam)
        rk = Fraction(math.comb(n, kt)) * pr
        inner.append(dict(k=kt, identity=(ok and lk == rk),
                          log_Fk=float(math.log(float(lk))) if lk > 0 else None,
                          nonzero_terms=sum(1 for x in F[kt] if x),
                          degree=len(F[kt]) - 1,
                          lowest=next((i for i, x in enumerate(F[kt]) if x), None),
                          moment=moment_poly(F[kt]) if sum(1 for x in F[kt] if x) > 1 else None))
    return dict(n=n, K=K, lam=str(lam), c4_bad=c4_bad,
                c5_identity=(lhs == rhs),
                log_FK=float(math.log(float(lhs))) if lhs > 0 else None,
                F_K_degree=len(F[K]) - 1,
                F_K_lowest=next((j for j, x in enumerate(F[K]) if x), None),
                F_K_nonzero_terms=sum(1 for x in coeffs if x),
                inner_points=inner,
                F_K_coeffs_head=coeffs[:14])


# ---------------------------------------------------------------------- S4
def profile_analysis():
    if not os.path.exists(GATE):
        return dict(available=False)
    with io.open(GATE, encoding="utf-8") as fh:
        J = json.load(fh)
    prof = J.get("profiles", [])
    sm = J.get("smin_pairs", [])
    pd = J.get("prod_defect", [])
    # lambda profile: mean of log F_K / n and E_lam[e] / n by lambda
    bylam = defaultdict(list)
    for r in prof:
        bylam[r["lam"]].append(r)
    curve = []
    for lam, rows in sorted(bylam.items()):
        curve.append(dict(lam=lam, count=len(rows),
                          mean_logF_over_n=float(np.mean([r["logF"] / r["n"] for r in rows])),
                          mean_Ee_over_n=float(np.mean([r["Ee"] / r["n"] for r in rows])),
                          mean_emin_over_n=float(np.mean([r["emin"] / r["n"] for r in rows]))))
    # productisation defect by s_min
    bysm = defaultdict(list)
    for r in pd:
        bysm[r["smin"]].append(r["predicted"] - r["true"])
    defect = [dict(smin=int(s), count=len(v), mean=float(np.mean(v)),
                   max=float(np.max(v)), min=float(np.min(v)))
              for s, v in sorted(bysm.items())]
    # sharpness of s_min >= girth + 1
    sharp = sum(1 for r in sm if r["girth"] and r["smin"] == r["girth"] + 1)
    valid = sum(1 for r in sm if r["girth"])
    return dict(available=True, curve=curve, defect_by_smin=defect,
                smin_pairs=len(sm), girth_valid=valid,
                s_min_eq_girth_plus_1=sharp,
                prod_defect_records=len(pd),
                summary=J.get("summary", {}))


def main():
    out = {}
    # S1 : symbolic identities on named graphs
    graphs = []
    for L in (5, 6, 7):
        graphs.append((L, [(i, (i + 1) % L) for i in range(L)]))
    graphs.append((4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]))  # K4
    graphs.append((5, [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4), (4, 2)]))
    graphs.append((6, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5),
                       (2, 3), (2, 4), (2, 5)]))                       # K_{3,3}
    out["S1_symbolic"] = [symbolic_identity(n, E) for n, E in graphs]
    print("S1 done", flush=True)

    # S2 : moment integral collision
    out["S2_moment"] = [moment_integral(n, E) for n, E in graphs]
    print("S2 done", flush=True)

    # S3 : large-n disjoint unions
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    C5 = [(i, (i + 1) % 5) for i in range(5)]
    base = [block_polys(4, K4), block_polys(5, C5), block_polys(4, K4)]
    lams = [Fraction(1, 3), Fraction(1, 2), Fraction(1), Fraction(2)]
    S3 = []
    for r in (2, 3, 4, 6, 8):
        blocks = [base[i % len(base)] for i in range(r)]
        Ktot = sum(b["K"] for b in blocks)
        k_targets = sorted(set([max(1, Ktot - 1), max(1, Ktot - 2),
                                max(1, Ktot // 2), Ktot]))
        for lam in lams:
            S3.append(disjoint_union_gate(blocks, lam, k_targets))
        print("S3 r=", r, "done", flush=True)
    out["S3_disjoint_union"] = S3
    # S5 : cut-vertex additivity gate (disjoint unions AND one-point gluings)
    S5 = []
    for r in (2, 3, 4):
        E, nxt = [], 0
        for _ in range(r):
            E += [(nxt + a, nxt + b) for a, b in K4]
            nxt += 3                      # share one vertex between blocks
        n = nxt + 1
        B = block_polys(n, E)
        NK = sum(B["F"][B["K"]])
        S5.append(dict(kind="one_point_glue", blocks=r, n=n, K=B["K"],
                       N_K=NK, log_NK_over_n=math.log(NK) / n,
                       K4_power=4 ** r))
    out["S5_cutvertex"] = S5

    # S4
    out["S4_profiles"] = profile_analysis()
    with io.open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps(dict(
        S1_all_zero=all(x["polynomial_identity_zero"] for x in out["S1_symbolic"]),
        S1_rec_bad=sum(len(x["layer_recursion_bad"]) for x in out["S1_symbolic"]),
        S2_max_error=max(x["abs_error"] for x in out["S2_moment"]),
        S3_c4_bad=sum(len(x["c4_bad"]) for x in S3),
        S3_c5_all=all(x["c5_identity"] for x in S3),
        S4=out["S4_profiles"].get("curve")), ensure_ascii=False, indent=1))
    print("WROTE", OUT)


if __name__ == "__main__":
    main()
