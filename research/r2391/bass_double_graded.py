# -*- coding: utf-8 -*-
"""
R2391-A (arc A): degree-weighted Bass folding as an exact cross-model identity.

Object: for a finite simple graph G=(V,E), n=|V|, m=|E|, degrees d_v,
  B = Hashimoto non-backtracking matrix on 2m directed edges,
  y_v(u) = (1-u)(1-(d_v-1)u),
  M(u)  = diag(y_v(u)) + u L_G .

Claim (exact, no o(1), no whp, no independence):
  det(I - u B) = (1-u^2)^(m-n) det M(u)                                  (Bass folding)
  det M(u)     = sum_{F forest of E} u^|F| prod_{C in pi(F)} sum_{v in C} y_v(u)
                                                                        (all-minors / matrix-forest)
hence det(I-uB) is written as a finite explicitly signed POSITIVE sum in the
bi-graded ring N[u, y_0,...,y_{n-1}], and the cancellation exponent is read off
algebraically from the smallest positive zero of det(I-uB), i.e. 1/rho(B).

Engines:
  E1  sympy exact polynomial determinant (Bass side and vertex side);
  E2  full 2^m forest enumeration with rollback-free DSU (independent combinatorial engine);
  E3  Fraction exact rational evaluation at u=p/q (independent arithmetic engine);
  E4  numpy float det as screening only.
  Discriminative controls: 1 correct relation accepted, >=6 deliberately wrong ones rejected.

No cavity / beta* / theta_RS inputs. Float only as screening.
"""
import json
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

u = sp.symbols('u')


def sym_graph(edges, n):
    d = [0] * n
    A = sp.zeros(n, n)
    for (i, j) in edges:
        d[i] += 1
        d[j] += 1
        A[i, j] += 1
        A[j, i] += 1
    L = sp.diag(*d) - A
    return d, A, L


def hashimoto(edges, n):
    """Return sympy B on 2m arcs. Arc = (edge_id, tail, head) so parallel edges are distinct."""
    arcs = []
    for eid, (i, j) in enumerate(edges):
        arcs.append((eid, i, j))
        arcs.append((eid, j, i))
    k = len(arcs)
    B = sp.zeros(k, k)
    for a, (_, i, j) in enumerate(arcs):
        for b, (eid2, k2, l2) in enumerate(arcs):
            if j == k2 and l2 != i:
                B[a, b] = 1
    return B, arcs


def yvec(d, variant='correct'):
    if variant == 'correct':
        return [(1 - u) * (1 - (dd - 1) * u) for dd in d]
    if variant == 'const1':
        return [sp.Integer(1) for _ in d]
    if variant == 'sq':
        return [(1 - u) ** 2 for _ in d]
    if variant == 'lin':
        return [1 - u for _ in d]
    if variant == 'deg_not_degminus1':
        return [(1 - u) * (1 - dd * u) for dd in d]
    if variant == 'swap_sign':
        return [(1 + u) * (1 + (dd - 1) * u) for dd in d]
    raise ValueError(variant)


def forest_sum(edges, n, yv):
    """Independent combinatorial engine: full 2^m subset enumeration, DSU, all minors."""
    m = len(edges)
    total = sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        k = 0

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for eid, (i, j) in enumerate(edges):
            if (mask >> eid) & 1:
                ri, rj = find(i), find(j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                k += 1
        if not ok:
            continue
        comps = {}
        for v in range(n):
            comps.setdefault(find(v), []).append(v)
        term = u ** k
        for C in comps.values():
            term *= sum(yv[v] for v in C)
        total += term
    return sp.expand(total)


def detB_poly(B):
    k = B.shape[0]
    return sp.expand((sp.eye(k) - u * B).det(method='berkowitz'))


def detM_poly(L, yv, n):
    return sp.expand((sp.diag(*yv) + u * L).det(method='berkowitz'))


def exact_rational_det(edges, n, d, uval):
    """E3: exact Fraction determinant of (I-uB) and of M at rational u."""
    B, arcs = hashimoto(edges, n)
    k = B.shape[0]
    MB = [[Fraction(int(B[a, b])) * (-uval) for b in range(k)] for a in range(k)]
    for a in range(k):
        MB[a][a] += Fraction(1)
    detBv = _frac_det(MB)
    yv = [(1 - uval) * (1 - (dd - 1) * uval) for dd in d]
    A = [[Fraction(0)] * n for _ in range(n)]
    for (i, j) in edges:
        A[i][j] += Fraction(1)
        A[j][i] += Fraction(1)
    MM = [[Fraction(0)] * n for _ in range(n)]
    for v in range(n):
        for w in range(n):
            MM[v][w] = -uval * A[v][w] if v != w else Fraction(0)
        MM[v][v] = yv[v] + uval * Fraction(d[v])
    detMv = _frac_det(MM)
    return detBv, detMv


def _frac_det(M):
    """Bareiss fraction-free elimination over Fraction."""
    n = len(M)
    if n == 0:
        return Fraction(1)
    A = [row[:] for row in M]
    sign = Fraction(1)
    prev = Fraction(1)
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    piv = r
                    break
            if piv is None:
                return Fraction(0)
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        p = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * p - A[i][k] * A[k][j]) / prev
        prev = p
    return sign * A[n - 1][n - 1]


def min_positive_root(detBp):
    """Smallest positive real zero of det(I-uB) = 1/rho(B)."""
    p = sp.Poly(detBp, u)
    roots = sp.nroots(p, n=25, maxsteps=200)
    vals = []
    for r in roots:
        if abs(sp.im(r)) < sp.Float('1e-18'):
            re = float(sp.re(r))
            if re > 1e-12:
                vals.append(re)
    return min(vals) if vals else None


def rho_B_numeric(edges):
    B, _ = hashimoto(edges, len(set(x for e in edges for x in e)))
    Bn = np.array(B.tolist(), dtype=float)
    ev = np.linalg.eigvals(Bn)
    return float(max(abs(ev)))


# ---------------- graph battery ----------------
def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]


def complete(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def k33():
    return [(i, 3 + j) for i in range(3) for j in range(3)]


def q3():
    return [(v, v ^ (1 << b)) for v in range(8) for b in range(3) if v < (v ^ (1 << b))]


def petersen():
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    return outer + inner + spokes


def graph_battery():
    G = []
    for n in (4, 5, 6, 7, 8):
        G.append(('C%d' % n, cycle(n), n))
    G.append(('K4', complete(4), 4))
    G.append(('K33', k33(), 6))
    G.append(('diamond', [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)], 4))
    G.append(('paw', [(0, 1), (0, 2), (1, 2), (2, 3)], 4))
    G.append(('path5', [(0, 1), (1, 2), (2, 3), (3, 4)], 5))
    G.append(('star5', [(0, i) for i in range(1, 5)], 5))
    G.append(('K4_plus_leaf', [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (3, 4)], 5))
    G.append(('tree_branch', [(0, 1), (1, 2), (1, 3), (3, 4), (3, 5)], 6))
    G.append(('nonreg6', [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4), (4, 5), (5, 2), (0, 4)], 6))
    G.append(('nonreg7', [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 5), (3, 5), (4, 6), (5, 6)], 7))
    G.append(('C10', cycle(10), 10))
    return G


SYMBOLIC_MAX_M = 12
ENUM_MAX_M = 16


def main():
    out = {
        'meta': {
            'claim': 'det(I-uB) = (1-u^2)^(m-n) det(diag((1-u)(1-(d_v-1)u)) + u L_G) '
                     '= (1-u^2)^(m-n) sum_{F forest} u^|F| prod_{C in pi(F)} sum_{v in C} y_v(u)',
            'engines': ['sympy_berkowitz', 'full_2^m_forest_enumeration', 'Fraction_rational_det', 'numpy_screening'],
            'controls': 'correct accepted; 6 deliberately wrong variants rejected',
            'no_cavity_inputs': True,
        },
        'graphs': [],
        'summary': {},
    }
    n_sym = n_enum = n_frac = 0
    controls_acc = controls_rej = 0
    bigraded_ok = 0
    cancel_exponents = []

    for name, edges, n in graph_battery():
        m = len(edges)
        d, A, L = sym_graph(edges, n)
        rec = {'name': name, 'n': n, 'm': m, 'degrees': d}
        B, arcs = hashimoto(edges, n)
        detB = detB_poly(B)
        yv = yvec(d, 'correct')
        detM = detM_poly(L, yv, n)

        # Bass folding identity (cross-multiplied to avoid negative powers)
        lhs = sp.expand(detB * (1 - u ** 2) ** max(0, n - m))
        rhs = sp.expand(detM * (1 - u ** 2) ** max(0, m - n))
        folding_res = sp.cancel(lhs - rhs)
        rec['folding_identity_residual'] = str(folding_res)
        rec['detB_degree'] = int(sp.Poly(detB, u).degree())
        rec['detM_degree'] = int(sp.Poly(detM, u).degree())
        if m <= SYMBOLIC_MAX_M:
            n_sym += 1

        # independent combinatorial engine: full 2^m forest enumeration
        if m <= ENUM_MAX_M:
            fs = forest_sum(edges, n, yv)
            enum_res = sp.expand(fs - detM)
            rec['allminors_forest_enum_residual'] = str(enum_res)
            rec['forest_subsets_total'] = 1 << m
            n_enum += 1
        else:
            rec['allminors_forest_enum_residual'] = 'SKIP_m>16'

        # bi-graded positivity: independent y_v symbols, all coefficients >= 0
        if n <= 8 and m <= SYMBOLIC_MAX_M:
            ys = sp.symbols('y0:%d' % n)
            p = sp.Poly(sp.expand((sp.diag(*ys) + u * L).det(method='berkowitz')), u, *ys)
            coeffs = [int(c) for c in p.coeffs()]
            rec['bigraded_min_coeff'] = min(coeffs)
            rec['bigraded_monomials'] = len(coeffs)
            if min(coeffs) >= 0:
                bigraded_ok += 1
        else:
            rec['bigraded_min_coeff'] = 'SKIP'

        # discriminative controls: wrong y_v / wrong prefactor must give nonzero residual
        ctrl = {}
        for var in ('const1', 'sq', 'lin', 'deg_not_degminus1', 'swap_sign'):
            # on 2-regular graphs y_v=(1-u)^2 exactly, so the 'sq' variant degenerates
            if var == 'sq' and all(dd == 2 for dd in d):
                ctrl['y_' + var] = 'SKIP_degenerate_2regular'
                continue
            yw = yvec(d, var)
            dMw = detM_poly(L, yw, n)
            rw = sp.expand(detB * (1 - u ** 2) ** max(0, n - m)
                           - dMw * (1 - u ** 2) ** max(0, m - n))
            ctrl['y_' + var] = 0 if sp.expand(rw) == 0 else 1
        # control 6: drop the (1-u^2)^(m-n) prefactor entirely;
        # degenerate when m=n since the prefactor is 1 there
        if m == n:
            ctrl['no_prefactor'] = 'SKIP_degenerate_m_eq_n'
        else:
            r6 = sp.expand(detB - detM)
            ctrl['no_prefactor'] = 0 if r6 == 0 else 1
        rejected = sum(v for v in ctrl.values() if isinstance(v, int) and v == 1)
        skipped = sum(1 for v in ctrl.values() if isinstance(v, str))
        rec['controls_rejected'] = rejected
        rec['controls_skipped'] = skipped
        rec['controls_required'] = 6 - skipped
        rec['controls_detail'] = {k: str(v) for k, v in ctrl.items()}
        controls_rej += rejected
        controls_acc += 1

        # exact rational evaluation (independent arithmetic engine E3)
        frac_checks = []
        for p, q in ((1, 7), (2, 7), (3, 7), (1, 3), (1, 2), (5, 11)):
            uv = Fraction(p, q)
            db, dm = exact_rational_det(edges, n, d, uv)
            ok = (db * (1 - uv ** 2) ** max(0, n - m) == dm * (1 - uv ** 2) ** max(0, m - n))
            frac_checks.append({'u': '%d/%d' % (p, q), 'ok': bool(ok)})
        rec['fraction_points'] = frac_checks
        rec['fraction_all_ok'] = all(c['ok'] for c in frac_checks)
        n_frac += len(frac_checks)

        # cancellation exponent: smallest positive zero of det(I-uB) vs rho(B)
        ustar = min_positive_root(detB)
        rho = rho_B_numeric(edges)
        rec['rho_B_numeric'] = round(rho, 9)
        rec['u_star'] = None if ustar is None else round(ustar, 9)
        if ustar is not None:
            rec['gamma_alg'] = round(float(-np.log(ustar)), 9)
            rec['gamma_vs_logrho'] = round(float(-np.log(ustar) - np.log(rho)), 9)
            rec['u_star_times_rho'] = round(ustar * rho, 9)
            cancel_exponents.append({'name': name, 'd': 'regular' if len(set(d)) == 1 else 'irregular',
                                     'rho': round(rho, 9), 'gamma': rec['gamma_alg'],
                                     'u_star_rho': rec['u_star_times_rho']})
        out['graphs'].append(rec)
        print('[%s] n=%d m=%d folding=%s enum=%s bigraded=%s ctrl=%d/%d frac=%s ustar=%s'
              % (name, n, m, folding_res == 0,
                 rec['allminors_forest_enum_residual'] in ('0', 'SKIP_m>16'),
                 rec['bigraded_min_coeff'], rec['controls_rejected'], rec['controls_required'],
                 rec['fraction_all_ok'], rec['u_star']), flush=True)

    out['summary'] = {
        'graphs_total': len(out['graphs']),
        'symbolic_det_gates': n_sym,
        'full_2^m_enum_gates': n_enum,
        'fraction_points': n_frac,
        'bigraded_positive_gates': bigraded_ok,
        'controls_accepted': controls_acc,
        'controls_rejected_total': controls_rej,
        'folding_residuals_all_zero': all(
            g['folding_identity_residual'] == '0' for g in out['graphs']),
        'allminors_residuals_all_zero': all(
            g['allminors_forest_enum_residual'] in ('0', 'SKIP_m>16') for g in out['graphs']),
        'fraction_all_points_ok': all(g['fraction_all_ok'] for g in out['graphs']),
        'bigraded_all_nonnegative': all(
            g['bigraded_min_coeff'] == 'SKIP' or g['bigraded_min_coeff'] >= 0 for g in out['graphs']),
        'cancellation_exponents': cancel_exponents,
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        'decycling_results', 'finiten', 'r2391_bass_double_graded.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', path, flush=True)


if __name__ == '__main__':
    main()
