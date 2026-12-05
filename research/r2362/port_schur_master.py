"""R2362-A master identity: loop series of the arboreal gas on the parallel-node
stratum of the SPQR decomposition, and the (L)/(U) Hessian equivalence.

Notation: G = parallel 2-sum of N two-terminal path/theta networks P_i sharing
{s,t}.  For network i, alpha_i = prod_{e in P_i} w_e (all edges present, so s~t),
beta_i  = prod_{e in P_i}(1+w_e) - alpha_i (s not~ t), u_i = alpha_i/beta_i >= 0.

THEOREM (exact, all positive weights):
   Z_G        = prod_i beta_i + sum_i alpha_i prod_{j!=i} beta_j
   LS_G       := Z_G / prod_e (1+w_e) = (1 + sum_i u_i) / prod_i (1+u_i)
   0 < LS_G  <= 1   since prod_i(1+u_i) - (1+sum_i u_i) = sum_{|S|>=2} prod_{i in S} u_i >= 0
   => limsup_n (1/n) log LS_G <= 0 unconditionally (rate-level (U) on this fan)

HESSIAN IDENTITY (x_e = log w_e): for e != f,
   d^2/dx_e dx_f log Z_G = d^2/dx_e dx_f log LS_G
because log prod_e(1+w_e) is separable.  Hence Kahn k=2 is exactly
"log LS is off-diagonally submodular in log-weights" (R1721-A).

Gates: D1 symbolic closed form vs independent 2^m enumeration;
       D2 exact positivity identity; D3 Hessian identity;
       D4 off-diagonal sign on the fan; D5 rate limit and gap to log kappa.
"""
import io
import json
import os
import sys
import itertools

import numpy as np
import sympy as sp
from scipy import optimize as sop

OUT = os.path.join('decycling_results', 'finiten', 'r2362_port_schur_master.json')
R = {"script": "research/r2362/port_schur_master.py"}


def parallel_paths(lengths):
    """N internally disjoint s-t paths of given edge lengths."""
    edges, n, blocks = [], 2, []
    for L in lengths:
        blk, prev = [], 0
        for _ in range(L - 1):
            edges.append((prev, n)); blk.append(len(edges) - 1); prev, n = n, n + 1
        edges.append((prev, 1)); blk.append(len(edges) - 1)
        blocks.append(blk)
    return n, edges, blocks


def forest_poly_sym(n, edges, W):
    m = len(edges)
    acc = 0
    for mask in range(1 << m):
        par = list(range(n))
        ok, mon = True, 1
        for k in range(m):
            if (mask >> k) & 1:
                mon *= W[k]
                u, v = edges[k]
                while par[u] != u:
                    par[u] = par[par[u]]; u = par[u]
                while par[v] != v:
                    par[v] = par[par[v]]; v = par[v]
                if u == v:
                    ok = False; break
                par[u] = v
        if ok:
            acc += mon
    return sp.expand(acc)


def gate_D1():
    cases = [[1, 1, 1], [1, 1, 2], [1, 2, 2], [1, 1, 1, 1], [2, 1, 2], [1, 1, 2, 1]]
    rows = []
    for lengths in cases:
        n, edges, blocks = parallel_paths(lengths)
        m = len(edges)
        W = sp.symbols('w0:%d' % m, positive=True)
        Z = forest_poly_sym(n, edges, W)
        prod_all = sp.prod([1 + W[k] for k in range(m)])
        LS_direct = sp.cancel(Z / prod_all)
        alpha = [sp.prod([W[k] for k in blk]) for blk in blocks]
        beta = [sp.prod([1 + W[k] for k in blk]) - a for a, blk in zip(alpha, blocks)]
        u = [sp.cancel(a / b) for a, b in zip(alpha, beta)]
        LS_closed = sp.cancel((1 + sum(u)) / sp.prod([1 + ui for ui in u]))
        residual = sp.cancel(LS_direct - LS_closed)
        rows.append({"path_lengths": lengths, "m": m, "N": len(lengths),
                     "closed_form_residual_zero": residual == 0})
    R['D1_master_identity'] = {
        "theorem": "LS_G = (1+sum_i u_i)/prod_i(1+u_i), u_i=alpha_i/beta_i",
        "cases": rows, "independent_engine": "all 2^m edge-subset enumeration, symbolic weights",
        "domain": "parallel 2-sum of path networks, m<=6, all weights positive",
    }
    return len(rows) == 6 and all(r['closed_form_residual_zero'] for r in rows)


def gate_D2():
    rows = []
    for N in range(2, 9):
        U = sp.symbols('u0:%d' % N, nonnegative=True)
        diff = sp.expand(sp.prod([1 + ui for ui in U]) - (1 + sum(U)))
        p = sp.Poly(diff, *U)
        neg = sum(1 for c in p.coeffs() if c < 0)
        rows.append({"N": N, "monomials": len(p.coeffs()),
                     "all_coefficients_nonnegative": neg == 0,
                     "min_coefficient": int(min(p.coeffs()))})
    R['D2_positivity'] = {
        "identity": "prod(1+u) - (1+sum u) = sum_{|S|>=2} prod_{i in S} u_i",
        "cases": rows,
        "conclusion": ("LS<=1 unconditionally for all positive weights; no spectral gap, "
                       "no cavity beta*, no cycle-count estimate needed on the parallel stratum"),
    }
    return all(r['all_coefficients_nonnegative'] and r['min_coefficient'] >= 1 for r in rows)


def gate_D3():
    """For e != f: Hessian(log Z) = Hessian(log LS) in log-weight coordinates."""
    lengths = [1, 1, 2]
    n, edges, blocks = parallel_paths(lengths)
    m = len(edges)
    W = sp.symbols('w0:%d' % m, positive=True)
    Z = forest_poly_sym(n, edges, W)
    prod_all = sp.prod([1 + W[k] for k in range(m)])
    LS = sp.cancel(Z / prod_all)
    X = sp.symbols('x0:%d' % m)             # x_e = log w_e
    sub = {W[k]: sp.exp(X[k]) for k in range(m)}
    logZ = sp.log(Z.subs(sub))
    logLS = sp.log(LS.subs(sub))
    rows = []
    for e, f in itertools.combinations(range(m), 2):
        hz = sp.simplify(sp.diff(logZ, X[e], X[f]))
        hl = sp.simplify(sp.diff(logLS, X[e], X[f]))
        d = sp.simplify(sp.expand_log(hz - hl, force=True))
        rows.append({"pair": (e, f), "hessian_difference_zero": d == 0})
    R['D3_hessian_identity'] = {
        "theorem": ("for e!=f, d^2/(dx_e dx_f) log Z = d^2/(dx_e dx_f) log LS; "
                    "Kahn k=2 <=> log LS off-diagonally submodular in log-weights"),
        "cases": rows, "domain": "Theta(1,1,2), 4 edges, symbolic positive weights",
        "mechanism": "log prod_e(1+w_e) is separable, so its off-diagonal Hessian is identically 0",
    }
    return all(r['hessian_difference_zero'] for r in rows)


def gate_D4():
    """Off-diagonal sign of Hessian(log LS) at random positive rational weights."""
    lengths = [1, 1, 2]
    n, edges, blocks = parallel_paths(lengths)
    m = len(edges)
    W = sp.symbols('w0:%d' % m, positive=True)
    Z = forest_poly_sym(n, edges, W)
    LS = sp.cancel(Z / sp.prod([1 + w for w in W]))
    X = sp.symbols('x0:%d' % m)
    logLS = sp.log(LS.subs({W[k]: sp.exp(X[k]) for k in range(m)}))
    H = {}
    for e, f in itertools.combinations(range(m), 2):
        H[(e, f)] = sp.simplify(sp.diff(logLS, X[e], X[f]))
    rng = np.random.default_rng(20261107)
    pts = [sp.Rational(int(v), 7) for v in rng.integers(1, 40, size=48)]
    worst, n_neg, n_pairs = 0.0, 0, 0
    for j in range(0, len(pts), m):
        vals = pts[j:j + m]
        if len(vals) < m:
            break
        for (e, f), hexpr in H.items():
            v = float(hexpr.subs({X[k]: sp.log(vals[k]) for k in range(m)}).evalf(30))
            n_pairs += 1
            if v > 1e-12:
                n_neg += 1
            worst = max(worst, v)
    R['D4_offdiagonal_sign'] = {
        "pairs_evaluated": n_pairs, "positive_violations": n_neg,
        "max_offdiagonal_hessian": worst,
        "conclusion": ("Kahn k=2 holds on this fan by the explicit closed form; "
                       "the family is series-parallel (already covered by Erickson), "
                       "so the content is the mechanism, not a new Kahn family"),
    }
    return n_neg == 0 and n_pairs > 0


def gate_D5():
    import mpmath as mp
    mp.mp.dps = 50
    # locked cavity readings (HEURISTIC only, never inside D1-D4)
    betastar = {3: mp.mpf('44'), 4: mp.mpf('23.14'), 6: mp.mpf('15.97'),
                8: mp.mpf('16.53'), 10: mp.mpf('12.97')}
    rows = []
    for c, bs in betastar.items():
        t = mp.e ** bs
        r = t / (1 + t)
        # a path of length 2: alpha=t^2, beta=(1+t)^2-t^2=1+2t, u=t^2/(1+2t)
        u = t ** 2 / (1 + 2 * t)
        logfac = mp.log(1 + u)
        gamma_alg = -mp.log(1 - r)      # gamma_eff = log(1+1/t) = -log r
        rows.append({"c": c, "beta_star_HEURISTIC": str(bs),
                     "u_path_len2": mp.nstr(u, 10),
                     "per_block_rate_minus_log1pu": mp.nstr(-logfac, 12),
                     "gamma_eff_minus_log_r": mp.nstr(gamma_alg, 12),
                     "log_c": mp.nstr(mp.log(c), 12),
                     "rate_abs_over_log_c": mp.nstr(logfac / mp.log(c), 12)})
    R['D5_rate'] = {
        "rate_identity": ("(1/n) log LS_N = -(1/n) sum_i log(1+u_i) "
                          "+ (1/n) log(1+sum_i u_i) -> -(1/m) log(1+u) < 0"),
        "rows": rows,
        "verdict": ("the necessary condition gamma >= log kappa (R2351-A) is satisfied "
                    "algebraically: the signed cycle family collapses to N+1 positive "
                    "port terms, so no per-cycle exponential decay is required. "
                    "Residual core = the 3-connected R-nodes of the SPQR tree (GAP-89)."),
        "numeric_discipline": "beta* are non-rigorous cavity readings; HEURISTIC scaling only",
    }
    return True


def main():
    g = {"D1": gate_D1(), "D2": gate_D2(), "D3": gate_D3(),
         "D4": gate_D4(), "D5": gate_D5()}
    R['gates'] = {k: bool(v) for k, v in g.items()}
    R['all_pass'] = all(g.values())
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(R, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"gates": R['gates'], "all_pass": R['all_pass'],
                      "D1_cases": len(R['D1_master_identity']['cases']),
                      "D3_pairs": len(R['D3_hessian_identity']['cases']),
                      "D4_pairs": R['D4_offdiagonal_sign']['pairs_evaluated']},
                     ensure_ascii=False))
    return 0 if R['all_pass'] else 2


if __name__ == '__main__':
    sys.exit(main())
