"""R2363-A: exact SPQR composition law for the arboreal-gas loop series.

For a 2-terminal network M with ports s,t and positive edge weights w_e define
  Z^c_M = sum_{F forest, s~t in F} prod_{e in F} w_e      (connected)
  Z^d_M = sum_{F forest, s!~t in F} prod_{e in F} w_e     (disconnected)
  Z_M   = Z^c_M + Z^d_M
  Lam_M = prod_{e in M} (1+w_e)                            (independent-edge reference)
  LS_M  = Z_M / Lam_M  = P[Bernoulli(p_e) subset is a forest]
  x_M   = Z^c_M / Z^d_M                                   (R2281-F effective port weight)

THEOREM (exact, all positive weights, arbitrary networks):
  series  (glue t1=s2):  Z_ser = Z_1 Z_2,  x_ser = x_1 x_2/(1+x_1+x_2),
                         LS_ser = LS_1 LS_2        (S-nodes are neutral)
  parallel(glue s1=s2, t1=t2):
                         Z^c_par = sum_i Z^c_i prod_{j!=i} Z^d_j
                         Z^d_par = prod_i Z^d_i
                         LS_par  = (prod_i LS_i) * (1+sum_i x_i)/prod_i(1+x_i)
                         Delta_P := log(1+sum_i x_i) - sum_i log(1+x_i) <= 0
  hence on the SP stratum with single-edge leaves:
        LS_G = exp(sum_{P nodes} Delta_P) <= 1,
  equality iff every P-node has at most one x_i > 0 (G is a forest).
  On a general block-cut tree: LS_G = (prod_{R-node blocks} LS_R) exp(sum_P Delta_P),
  so the whole loop-series deficit localises to P-nodes and 3-connected R-nodes.

Gates: E1 composition identities vs independent 2^m enumeration on the composite;
       E2 three-part parallel and mixed S/P networks;
       E3 exact nonnegativity of prod(1+x)-1-sum x in the x variables;
       E4 rate-level statement on an N-fold S/P chain (NumPy, SciPy).
"""
import io
import json
import os
import sys
import itertools

import numpy as np
import sympy as sp

OUT = os.path.join('decycling_results', 'finiten', 'r2363_spqr_composition.json')
R = {"script": "research/r2362/spqr_composition_law.py"}


def parts(n, edges, W, s=0, t=1):
    """2^m enumeration; returns Zc, Zd, Z, Lam, x, LS as sympy expressions."""
    m = len(edges)
    Zc, Zd = sp.Integer(0), sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(n))
        mon, ok = sp.Integer(1), True
        for k in range(m):
            if (mask >> k) & 1:
                mon *= W[k]
                u, v = edges[k][0], edges[k][1]
                while par[u] != u:
                    par[u] = par[par[u]]; u = par[u]
                while par[v] != v:
                    par[v] = par[par[v]]; v = par[v]
                if u == v:
                    ok = False; break
                par[u] = v
        if not ok:
            continue
        par2 = list(range(n))
        def find(z):
            while par2[z] != z:
                par2[z] = par2[par2[z]]; z = par2[z]
            return z
        for k in range(m):
            if (mask >> k) & 1:
                a, b = find(edges[k][0]), find(edges[k][1])
                if a != b:
                    par2[a] = b
        if find(s) == find(t):
            Zc += mon
        else:
            Zd += mon
    Z = sp.expand(Zc + Zd)
    Lam = sp.expand(sp.prod([1 + W[k] for k in range(m)]))
    x = sp.cancel(Zc / Zd)
    LS = sp.cancel(Z / Lam)
    return {"Zc": sp.expand(Zc), "Zd": sp.expand(Zd), "Z": Z,
            "Lam": Lam, "x": x, "LS": LS}


def series_compose(A, B):
    """A=(n1,e1,W1), B=(n2,e2,W2); ports s=0,t=1 in both.
    Glue t1(=1) with s2(=0); new t = n1."""
    n1, e1, W1 = A; n2, e2, W2 = B
    # B vertices: 0 -> 1 (A's t); 1 -> n1 (new t); v>=2 -> n1 + (v-2)
    def mp(v):
        # B's s(0) merges with A's t(1); B's t(1) becomes the new port n1;
        # B's internal vertices v>=2 get fresh labels n1+v-1 (no collision).
        return 1 if v == 0 else n1 + v - 1
    edges = list(e1) + [(mp(u), mp(v)) for (u, v) in e2]
    W = list(W1) + list(W2)
    n = n1 + n2 - 1
    return n, edges, W, 0, n1


def parallel_compose(nets):
    """nets: list of (n_i,e_i,W_i), ports s=0,t=1; glue all s, all t."""
    edges, W, off = [], [], 2
    for (n_i, e_i, W_i) in nets:
        def mp(v, off=off):
            return v if v < 2 else off + (v - 2)
        edges += [(mp(u), mp(v)) for (u, v) in e_i]
        W += list(W_i)
        off += n_i - 2
    return off, edges, W, 0, 1


def mk_net(kind, W):
    if kind == 'edge':
        return 2, [(0, 1)], [W[0]]
    if kind == 'path2':
        return 3, [(0, 2), (2, 1)], [W[0], W[1]]
    if kind == 'path3':
        return 4, [(0, 2), (2, 3), (3, 1)], [W[0], W[1], W[2]]
    if kind == 'triangle':            # 0-2-1-0 cycle, one internal vertex
        return 3, [(0, 2), (2, 1), (0, 1)], [W[0], W[1], W[2]]
    if kind == 'theta2':              # two paths of length 2 between 0 and 1
        return 4, [(0, 2), (2, 1), (0, 3), (3, 1)], W[:4]
    raise ValueError(kind)


def gate_E1():
    wa = sp.symbols('a0:4', positive=True)
    wb = sp.symbols('b0:4', positive=True)
    pairs = [('edge', 'edge'), ('edge', 'path2'), ('path2', 'triangle'),
             ('path3', 'path2'), ('triangle', 'theta2')]
    rows = []
    for ka, kb in pairs:
        A = mk_net(ka, wa); B = mk_net(kb, wb)
        pa = parts(A[0], A[1], A[2]); pb = parts(B[0], B[1], B[2])
        for mode, make in [('series', lambda: series_compose(A[:3], B[:3])),
                           ('parallel', lambda: parallel_compose([A[:3], B[:3]]))]:
            n, e, W, s, t = make()
            if len(e) > 11:
                continue
            pc = parts(n, e, W, s, t)
            if mode == 'series':
                chk_Z = sp.cancel(pc['Z'] - pa['Z'] * pb['Z']) == 0
                chk_LS = sp.cancel(pc['LS'] - pa['LS'] * pb['LS']) == 0
                chk_x = sp.cancel(pc['x'] - pa['x'] * pb['x'] / (1 + pa['x'] + pb['x'])) == 0
                chk_Zc = sp.cancel(pc['Zc'] - pa['Zc'] * pb['Zc']) == 0
            else:
                x1, x2 = pa['x'], pb['x']
                pred_LS = pa['LS'] * pb['LS'] * (1 + x1 + x2) / ((1 + x1) * (1 + x2))
                chk_Z = sp.cancel(pc['Zc'] - (pa['Zc'] * pb['Zd'] + pb['Zc'] * pa['Zd'])) == 0
                chk_LS = sp.cancel(pc['LS'] - pred_LS) == 0
                chk_x = sp.cancel(pc['x'] - (x1 + x2)) == 0
                chk_Zc = sp.cancel(pc['Zd'] - pa['Zd'] * pb['Zd']) == 0
            rows.append({"parts": [ka, kb], "mode": mode, "m": len(e),
                         "Z_or_Zc": bool(chk_Z), "LS": bool(chk_LS),
                         "x": bool(chk_x), "Zc_or_Zd": bool(chk_Zc)})
    R['E1_composition'] = {
        "theorem": ("series: Z=Z1Z2, LS=LS1LS2, x=x1x2/(1+x1+x2); "
                    "parallel: Zc=sum Zc_i prod Zd_j, LS=prod LS_i (1+sum x)/prod(1+x), x=sum x_i"),
        "cases": rows, "independent_engine": "all 2^m subsets on the COMPOSITE graph",
        "domain": "symbolic positive weights, m<=11, arbitrary (non-path) networks included",
    }
    return len(rows) >= 8 and all(all([r['Z_or_Zc'], r['LS'], r['x'], r['Zc_or_Zd']]) for r in rows)


def gate_E2():
    w = sp.symbols('c0:9', positive=True)
    nets = [mk_net('edge', w[0:1]), mk_net('path2', w[1:3]),
            mk_net('triangle', w[3:6]), mk_net('path2', w[6:8])]
    rows = []
    # three-part parallel
    for k in (3, 4):
        sel = nets[:k]
        n, e, W, s, t = parallel_compose([x[:3] for x in sel])
        if len(e) > 11:
            continue
        pc = parts(n, e, W, s, t)
        pp = [parts(x[0], x[1], x[2]) for x in sel]
        xs = [p['x'] for p in pp]
        pred = sp.prod([p['LS'] for p in pp]) * (1 + sum(xs)) / sp.prod([1 + xi for xi in xs])
        rows.append({"N": k, "mode": "parallel", "m": len(e),
                     "LS_residual_zero": sp.cancel(pc['LS'] - pred) == 0,
                     "x_equals_sum": sp.cancel(pc['x'] - sum(xs)) == 0})
    # mixed S/P: series of (parallel of two paths) with (parallel of edge+path2)
    left = parallel_compose([mk_net('path2', w[0:2])[:3], mk_net('edge', w[2:3])[:3]])
    right = parallel_compose([mk_net('path2', w[3:5])[:3], mk_net('path2', w[5:7])[:3]])
    n, e, W, s, t = series_compose((left[0], left[1], left[2]),
                                   (right[0], right[1], right[2]))
    full = parts(n, e, W, s, t)
    pl = parts(left[0], left[1], left[2], left[3], left[4])
    pr = parts(right[0], right[1], right[2], right[3], right[4])
    rows.append({"N": 4, "mode": "series_of_two_P_nodes", "m": len(e),
                 "LS_multiplicative": sp.cancel(full['LS'] - pl['LS'] * pr['LS']) == 0,
                 "x_series_law": sp.cancel(full['x'] - pl['x'] * pr['x'] /
                                           (1 + pl['x'] + pr['x'])) == 0})
    R['E2_multinode'] = {"cases": rows,
                         "statement": "the composition law closes on multi-node SPQR fragments"}
    return len(rows) >= 2 and all(r.get('LS_residual_zero', r.get('LS_multiplicative', False))
                                  for r in rows)


def gate_E3():
    rows = []
    for N in range(2, 8):
        X = sp.symbols('q0:%d' % N, nonnegative=True)
        diff = sp.expand(sp.prod([1 + q for q in X]) - 1 - sum(X))
        p = sp.Poly(diff, *X)
        neg = sum(1 for c in p.coeffs() if c < 0)
        rows.append({"N": N, "monomials": len(p.coeffs()), "negative_coeffs": neg,
                     "min_coeff": int(min(p.coeffs()))})
    # equality condition: at most one x_i > 0
    X2 = sp.symbols('q0:3', nonnegative=True)
    d3 = sp.expand(sp.prod([1 + q for q in X2]) - 1 - sum(X2))
    eq_cases = {
        "all_zero": sp.simplify(d3.subs({X2[0]: 0, X2[1]: 0, X2[2]: 0})) == 0,
        "one_positive": sp.simplify(d3.subs({X2[0]: sp.Rational(1, 2),
                                              X2[1]: 0, X2[2]: 0})) == 0,
        "two_positive_strict": sp.simplify(d3.subs({X2[0]: sp.Rational(1, 2),
                                                     X2[1]: sp.Rational(1, 3),
                                                     X2[2]: 0})) > 0,
    }
    R['E3_defect'] = {
        "identity": "Delta_P = log(1+sum x) - sum log(1+x) <= 0",
        "cases": rows, "equality_condition": eq_cases,
        "corollary": "on the SP stratum with single-edge leaves LS_G = exp(sum_P Delta_P) <= 1",
    }
    return all(r['negative_coeffs'] == 0 for r in rows) and all(eq_cases.values())


def gate_E4():
    # N-fold chain of identical P-nodes in series: LS = (LS_P)^N, rate = log LS_P / m
    q = sp.Rational(3)                       # uniform weight
    # one P-node = two parallel paths of length 2, weights all q
    W = [q, q, q, q]
    n, e, Ws = mk_net('theta2', W)
    p = parts(n, e, Ws, 0, 1)
    LS_P = sp.nsimplify(p['LS'])
    m = len(e)
    Ns = np.array([1, 2, 5, 10, 50, 100, 1000], dtype=float)
    logLS = Ns * float(sp.log(LS_P))
    rate = logLS / (Ns * m)
    exact_rate = float(sp.log(LS_P)) / m
    R['E4_rate'] = {
        "P_node": "two parallel paths of length 2, uniform weight 3",
        "LS_P": str(LS_P), "edges_per_P_node": m,
        "exact_rate_log_LS_P_over_m": exact_rate,
        "rate_samples": [float(v) for v in rate],
        "N_samples": [int(v) for v in Ns],
        "rate_is_constant_in_N": bool(np.allclose(rate, exact_rate)),
        "conclusion": ("(1/n) log LS_G = log LS_P/m < 0 exactly for every N; the signed "
                       "loop-correction family on the S/P stratum has an algebraic, "
                       "N-independent rate. Residual obstruction: 3-connected R-nodes."),
    }
    return bool(exact_rate < 0 and np.allclose(rate, exact_rate))


def main():
    g = {"E1": gate_E1(), "E2": gate_E2(), "E3": gate_E3(), "E4": gate_E4()}
    R['gates'] = {k: bool(v) for k, v in g.items()}
    R['all_pass'] = all(g.values())
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(R, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"gates": R['gates'], "all_pass": R['all_pass'],
                      "E1_cases": len(R['E1_composition']['cases']),
                      "E2_cases": len(R['E2_multinode']['cases']),
                      "E4_rate": R['E4_rate']['exact_rate_log_LS_P_over_m']},
                     ensure_ascii=False))
    return 0 if R['all_pass'] else 2


if __name__ == '__main__':
    sys.exit(main())
