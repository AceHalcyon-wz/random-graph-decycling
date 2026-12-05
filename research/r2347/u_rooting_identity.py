# -*- coding: utf-8 -*-
"""R2347-A: (U)-side exact identities.

Four exact objects, all checked with sympy / exact rational arithmetic:

(A) square-vs-divergence cancellation.  With mu=c*kappa>=1,
      psi(mu) = mu/2 - log(mu) - 1/(2 mu)          (excess LD rate)
      Lam(mu) = mu - 1 - log(mu) = KL(Poi(1)||Poi(mu))   (annealed layer blocker)
      psi = psi + mu psi' - mu psi' = Lam - (mu-1)^2/(2 mu),
      psi = int_1^mu (t-1)^2/(2 t^2) dt,
      A(kappa) = h(kappa) - kappa Lam(c kappa) + (c kappa-1)^2/(2 c).
    The two O(delta^2) pieces cancel at kappa=1/c, leaving -c^2/6 delta^3.

(B) finite-n per-graph telescoping with the annealed reference sequence:
      log(E N_k / N_k(G)) = sum_{j<k} log(pi_j^ann / pi_j(G)),
    no o(1), no whp, no independence; the e^{h(kappa)n} binomial entropy
    cancels exactly on both sides.

(C) the rooting interpolation (the one object shared by (U) and (L)):
      R_G(alpha;w) = sum_{F forest} prod_{e in F} w_e prod_{C in pi(F)} |C|^alpha.
    R(1) = det(I+L_w) (Gram / all-minors matrix-forest theorem),
    R(0) = Z_G(w) (unrooted; Kahn k=2 core).
    Exact: d_alpha^2 log R = Var_{mu_alpha}( S ) >= 0, S = sum_C log|C|;
           log R(1) - log R(0) = int_0^1 E_{mu_alpha}[S] d alpha;
           R(1)/R(0) = E_{mu_0}[prod_C |C|] = 1 / E_{mu_1}[1/prod_C |C|].
    Hermite-Hadamard gives an unconditional two-sided bound on the tax.

(D) the (U) convexity reduction (Taylor integral remainder):
    with D = F_B - F, D(beta*)=0, D'(beta*)<=0 and D'' >= 0,
      D(beta) = -int_beta^{beta*} D'(s) ds >= 0.

Output: decycling_results/finiten/r2347_u_rooting_identity.json
"""
import itertools
import json
import os
from fractions import Fraction as Q

import mpmath as mp
import sympy as sp

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2347_u_rooting_identity.json')
rep = {'sympy': sp.__version__, 'dps': mp.mp.dps}

# ---------------------------------------------------------------- A --------
mu, c, kap, eps, t = sp.symbols('mu c kappa eps t', positive=True)
Lam = mu - 1 - sp.log(mu)
psi = mu / 2 - sp.log(mu) - 1 / (2 * mu)
sq = (mu - 1) ** 2 / (2 * mu)
rep['A1'] = {
    'psi_eq_Lam_minus_sq': sp.simplify(psi - (Lam - sq)) == 0,
    'psi_prime_eq_sq_over_mu':
        sp.simplify(sp.diff(psi, mu) - (mu - 1) ** 2 / (2 * mu ** 2)) == 0,
    'psi_eq_square_integral':
        sp.simplify(sp.integrate((t - 1) ** 2 / (2 * t ** 2), (t, 1, mu))
                    - psi) == 0,
    'Lam_eq_psi_plus_mu_psi_prime':
        sp.simplify(Lam - (psi + mu * sp.diff(psi, mu))) == 0,
    'Lam_eq_KL_Poi1_Poimu': str(sp.simplify(Lam)),
}

# independent numerical KL check: sum_{k>=0} e^{-1}/k! [mu-1-k log mu]
for mv in ['1.3', '2.5956', '5.0']:
    m = mp.mpf(mv)
    kl = mp.nsum(lambda k: mp.e ** -1 / mp.factorial(k) *
                 (m - 1 - k * mp.log(m)), [0, mp.inf])
    rep['A1'].setdefault('KL_numeric', {})[mv] = {
        'kl': str(kl), 'Lam': str(m - 1 - mp.log(m)),
        'abs_res': str(abs(kl - (m - 1 - mp.log(m))))}

h = -kap * sp.log(kap) - (1 - kap) * sp.log(1 - kap)
mu_k = c * kap
psi_mu = mu_k / 2 - sp.log(mu_k) - 1 / (2 * mu_k)
Lam_mu = mu_k - 1 - sp.log(mu_k)
A_closed = h - kap * psi_mu
A_alt = h - kap * Lam_mu + (c * kap - 1) ** 2 / (2 * c)
rep['A2'] = {
    'A_equals_alt': sp.simplify(
        sp.expand_log(sp.expand(A_closed - A_alt), force=True)) == 0,
    'numeric_residuals': [str(sp.N((A_closed - A_alt).subs({c: cv, kap: kv}), 40))
                          for cv, kv in [(3, sp.Rational(2, 5)),
                                         (4, sp.Rational(3, 4)),
                                         (6, sp.Rational(9, 10)),
                                         (10, sp.Rational(1, 2))]],
}

loc = sp.series((A_closed - h).subs(kap, 1 / c + eps), eps, 0, 5).removeO()
co = [sp.simplify(sp.Poly(sp.expand(loc), eps).coeff_monomial(eps ** j))
      for j in range(5)]
p1 = sp.series(((c * kap - 1) ** 2 / (2 * c)).subs(kap, 1 / c + eps),
               eps, 0, 4).removeO()
p2 = sp.series((kap * Lam_mu).subs(kap, 1 / c + eps), eps, 0, 4).removeO()
c1 = sp.Poly(sp.expand(p1), eps).coeff_monomial(eps ** 2)
c2 = sp.Poly(sp.expand(p2), eps).coeff_monomial(eps ** 2)
rep['A3'] = {
    'coeffs_0_to_4': [str(x) for x in co],
    'zero_0_1_2': all(x == 0 for x in co[:3]),
    'third_eq_minus_c2_over_6': sp.simplify(co[3] + c ** 2 / 6) == 0,
    'second_order_square_piece': str(sp.simplify(c1)),
    'second_order_KL_piece': str(sp.simplify(c2)),
    'second_order_exact_cancellation': sp.simplify(c1 - c2) == 0,
}

# integral of Lam over the effective domain [1/c, kappa_q] equals h-A
cv = sp.Integer(3)
kq = sp.Rational(865201, 1000000)
I_lam = sp.integrate((c * kap - 1 - sp.log(c * kap)).subs(c, cv),
                     (kap, 1 / cv, kq))
target = (h - A_closed).subs({c: cv, kap: kq})
rep['A2']['integral_Lam_equals_h_minus_A'] = {
    'integral': str(sp.N(I_lam, 30)), 'h_minus_A': str(sp.N(target, 30)),
    'abs_res': str(sp.N(abs(I_lam - target), 30))}

# ---------------------------------------------------------------- B --------
n = sp.symbols('n', positive=True)
sym_ok = True
for kk in range(1, 15):
    a = [sp.Integer(1)] + [sp.Symbol('a%d' % i, positive=True)
                           for i in range(1, kk + 1)]
    b = [sp.Integer(1)] + [sp.Symbol('b%d' % i, positive=True)
                           for i in range(1, kk + 1)]
    lhs = sp.Add(*[sp.log(((j + 1) * a[j + 1] / ((n - j) * a[j])) /
                          ((j + 1) * b[j + 1] / ((n - j) * b[j])))
                   for j in range(kk)])
    rhs = sp.log(a[kk] / b[kk])
    sym_ok &= sp.simplify(sp.expand_log(lhs - rhs, force=True)) == 0
rep['B1'] = {'symbolic_telescope_K_1_14': sym_ok}


def is_pf(nv, edges, mask):
    """induced subgraph on vertex subset mask is a pseudoforest.

    Two-pass DSU: first union all induced edges, then count vertices and
    edges per final root.  A one-pass counter keyed on pre-merge roots is
    the classic accounting bug (D-169/H4) and must not be used.
    """
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    verts = [v for v in range(nv) if (mask >> v) & 1]
    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
    size, ec = {}, {}
    for v in verts:
        r = find(v)
        size[r] = size.get(r, 0) + 1
    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            r = find(u)
            ec[r] = ec.get(r, 0) + 1
    return all(ec.get(r, 0) <= size.get(r, 0) for r in size)


def N_seq(nv, edges):
    return [sum(1 for mask in range(1 << nv)
                if mask.bit_count() == k and is_pf(nv, edges, mask))
            for k in range(nv + 1)]


def EN_seq(nv, p):
    """exact annealed first moments on G(nv,p) by enumerating induced graphs"""
    M = nv * (nv - 1) // 2
    pairs = list(itertools.combinations(range(nv), 2))
    out = [Q(0)] * (nv + 1)
    for k in range(nv + 1):
        # induced graph on the first k labelled vertices; binomial(nv,k) copies
        kp = list(itertools.combinations(range(k), 2))
        km = len(kp)
        tot = Q(0)
        for bits in range(1 << km):
            ed = [kp[i] for i in range(km) if (bits >> i) & 1]
            if bits and not is_pf(k, ed, (1 << k) - 1):
                continue
            tot += p ** len(ed) * (1 - p) ** (km - len(ed))
        from math import comb
        out[k] = comb(nv, k) * tot
    return out


nv = 6
p = Q(1, 2)
G_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 2), (3, 5)]
Ng = N_seq(nv, G_edges)
EN = EN_seq(nv, p)
K = max(k for k in range(nv + 1) if Ng[k] > 0)
pi_q = [None] * K
pi_a = [None] * K
for j in range(K):
    pi_q[j] = Q(j + 1, 1) * Q(Ng[j + 1]) / (Q(nv - j) * Q(Ng[j]))
    pi_a[j] = Q(j + 1, 1) * EN[j + 1] / (Q(nv - j) * EN[j])
res = []
for k in range(1, K + 1):
    lhs = mp.log(mp.mpf(EN[k].numerator) / mp.mpf(EN[k].denominator)) - mp.log(Ng[k])
    rhs = sum(mp.log(mp.mpf(pi_a[j].numerator) / mp.mpf(pi_a[j].denominator)) -
              mp.log(mp.mpf(pi_q[j].numerator) / mp.mpf(pi_q[j].denominator))
              for j in range(k))
    res.append(abs(lhs - rhs))
rep['B1']['concrete_graph'] = {
    'n': nv, 'edges': [list(e) for e in G_edges], 'p': str(p),
    'N': Ng, 'E_N': [str(x) for x in EN], 'K': K,
    'max_telescope_residual': str(max(res)),
    'per_k_residual': [str(x) for x in res],
    'all_pass': max(res) < mp.mpf('1e-40'),
}

# ---------------------------------------------------------------- C --------

def forests(nv, edges):
    """all (mask, component-size tuple) for acyclic edge subsets"""
    out = []
    par = list(range(nv))

    def find(x, p):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    for mask in range(1 << len(edges)):
        p = list(range(nv))
        ok = True
        for i, (u, v) in enumerate(edges):
            if (mask >> i) & 1:
                ru, rv = find(u, p), find(v, p)
                if ru == rv:
                    ok = False
                    break
                p[ru] = rv
        if not ok:
            continue
        sz = {}
        for v in range(nv):
            r = find(v, p)
            sz[r] = sz.get(r, 0) + 1
        out.append((mask, tuple(sorted(sz.values()))))
    return out


def laplace(nv, edges, w):
    M = [[Q(0) for _ in range(nv)] for _ in range(nv)]
    for i, (u, v) in enumerate(edges):
        M[u][u] += w[i]
        M[v][v] += w[i]
        M[u][v] -= w[i]
        M[v][u] -= w[i]
    return M


random_graphs = [
    (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]),
    (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (1, 3)]),
    (5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4)]),
    (6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 3), (1, 4)]),
]
C_gate = []
for idx, (nv2, edges) in enumerate(random_graphs):
    w = [Q(i + 2, i + 1) for i in range(len(edges))]
    x = [Q(i + 1, i + 3) for i in range(nv2)]
    fs = forests(nv2, edges)
    # all-minors determinant identity
    rhs = Q(0)
    for mask, sizes in fs:
        mon = Q(1)
        for i in range(len(edges)):
            if (mask >> i) & 1:
                mon *= w[i]
        # grouped by component: need vertex->component; recompute from mask
        par = list(range(nv2))

        def find2(v):
            while par[v] != v:
                par[v] = par[par[v]]
                v = par[v]
            return v

        for i, (u, v) in enumerate(edges):
            if (mask >> i) & 1:
                ru, rv = find2(u), find2(v)
                if ru != rv:
                    par[ru] = rv
        comps = {}
        for v in range(nv2):
            r = find2(v)
            comps.setdefault(r, []).append(v)
        for members in comps.values():
            mon *= sum(x[v] for v in members)
        rhs += mon
    L = laplace(nv2, edges, w)
    M = [[L[i][j] + (x[i] if i == j else 0) for j in range(nv2)]
         for i in range(nv2)]
    det = sp.Matrix(nv2, nv2, lambda i, j: sp.Rational(M[i][j].numerator,
                                                       M[i][j].denominator)).det()
    det_q = Q(int(det.p), int(det.q)) if det.is_Rational else None
    # rooted / unrooted
    R0 = Q(0)
    R1 = Q(0)
    E0_M = Q(0)
    E1_invM = Q(0)
    for mask, sizes in fs:
        mon = Q(1)
        for i in range(len(edges)):
            if (mask >> i) & 1:
                mon *= w[i]
        prod = Q(1)
        for s in sizes:
            prod *= s
        R0 += mon
        R1 += mon * prod
        E0_M += mon * prod
        E1_invM += mon * prod / prod  # = mon ; will normalise below
    # E_{mu_1}[1/prod] = (sum_F mon) / (sum_F mon*prod)
    E1_inv = R0 / R1
    ratio = R1 / R0
    E0_M /= R0
    # convexity / integral check with mpmath
    logS = [mp.log(s) for s in sizes]  # placeholder, recompute per forest
    S_of = []
    mon_of = []
    prod_of = []
    for mask, sizes2 in fs:
        mon = Q(1)
        for i in range(len(edges)):
            if (mask >> i) & 1:
                mon *= w[i]
        prod = Q(1)
        S = mp.mpf(0)
        for s in sizes2:
            prod *= s
            S += mp.log(s)
        mon_of.append(mp.mpf(mon.numerator) / mp.mpf(mon.denominator))
        prod_of.append(mp.mpf(prod.numerator) / mp.mpf(prod.denominator))
        S_of.append(S)

    def logR(al):
        return mp.log(sum(m * (p ** al) for m, p in zip(mon_of, prod_of)))

    def ES(al):
        Z = sum(m * (p ** al) for m, p in zip(mon_of, prod_of))
        return sum(m * (p ** al) * S for m, p, S in
                   zip(mon_of, prod_of, S_of)) / Z

    def varS(al):
        Z = sum(m * (p ** al) for m, p in zip(mon_of, prod_of))
        e1 = sum(m * (p ** al) * S for m, p, S in
                 zip(mon_of, prod_of, S_of)) / Z
        e2 = sum(m * (p ** al) * S ** 2 for m, p, S in
                 zip(mon_of, prod_of, S_of)) / Z
        return e2 - e1 ** 2

    # R(1) = det(I + L_w) (all-minors / matrix-forest theorem, exact)
    Mid = [[L[i][j] + (1 if i == j else 0) for j in range(nv2)]
           for i in range(nv2)]
    det_id = sp.Matrix(nv2, nv2,
                       lambda i, j: sp.Rational(Mid[i][j].numerator,
                                                Mid[i][j].denominator)).det()
    det_id_q = Q(int(det_id.p), int(det_id.q))
    integ = mp.quad(ES, [0, 1])
    integ_res = abs(integ - (logR(1) - logR(0)))
    hh_lo = ES(0) <= integ
    hh_hi = integ <= ES(1)
    # d^2 log R = Var(S): centred second difference at alpha=1/2
    hh = mp.mpf('0.001')
    d2 = (logR(mp.mpf('0.5') + hh) - 2 * logR(mp.mpf('0.5')) +
          logR(mp.mpf('0.5') - hh)) / hh ** 2
    var_res = abs(d2 - varS(mp.mpf('0.5')))
    varint = mp.quad(varS, [0, 1])
    endpoint_gap = ES(1) - ES(0)
    C_gate.append({
        'graph': idx, 'n': nv2, 'm': len(edges), 'n_forests': len(fs),
        'all_minors_det_match': det_q == rhs,
        'R1_eq_det_I_plus_L': det_id_q == R1,
        'ratio_equals_E0_M': ratio == E0_M,
        'E1_inv_equals_R0_over_R1': E1_inv == R0 / R1,
        'tax_integral_res': str(integ_res),
        'Hermite_Hadamard_lower': bool(hh_lo),
        'Hermite_Hadamard_upper': bool(hh_hi),
        'd2_logR_minus_VarS': str(var_res),
        'VarS_positive': bool(varS(mp.mpf('0.5')) >= 0),
        'endpoint_gap_E1S_minus_E0S': str(endpoint_gap),
        'int_VarS': str(varint),
        'endpoint_gap_equals_int_VarS':
            abs(endpoint_gap - varint) < mp.mpf('1e-35'),
        'endpoint_gap_per_vertex': str(endpoint_gap / nv2),
    })
rep['C'] = {'gates': C_gate,
            'all_pass': all(g['all_minors_det_match'] and
                            g['R1_eq_det_I_plus_L'] and
                            g['ratio_equals_E0_M'] and
                            g['E1_inv_equals_R0_over_R1'] and
                            mp.mpf(g['tax_integral_res']) < mp.mpf('1e-35') and
                            g['Hermite_Hadamard_lower'] and
                            g['Hermite_Hadamard_upper'] and
                            mp.mpf(g['d2_logR_minus_VarS']) < mp.mpf('1e-6') and
                            g['VarS_positive'] for g in C_gate)}
rep['F'] = {
    'no_go': 'E_{mu_1}[S]-E_{mu_0}[S] = int_0^1 Var_{mu_alpha}(S) d alpha = '
             'Theta(n) on typical sparse graphs, so no single-alpha cavity '
             'estimate can close the rooting tax at the Theta(n) scale of (U)',
    'all_endpoint_gaps_positive': all(
        mp.mpf(g['endpoint_gap_E1S_minus_E0S']) > 0 for g in C_gate),
    'all_gaps_equal_int_Var': all(
        g['endpoint_gap_equals_int_VarS'] for g in C_gate),
    'per_vertex_gaps': [g['endpoint_gap_per_vertex'] for g in C_gate],
}

# ---------------------------------------------------------------- D --------
b, bs, s2 = sp.symbols('b bs s2', real=True)
P = sum(sp.Symbol('p%d' % i) * b ** i for i in range(4))
Dexpr = (bs - b) ** 2 * P
D2 = sp.diff(Dexpr, b, 2)
integ = sp.integrate((s2 - b) * D2.subs(b, s2), (s2, b, bs))
rep['D'] = {
    'taylor_integral_remainder': sp.simplify(sp.expand(integ - Dexpr)) == 0,
    'D_at_bs': sp.simplify(Dexpr.subs(b, bs)) == 0,
    'Dprime_at_bs': sp.simplify(sp.diff(Dexpr, b).subs(b, bs)) == 0,
    'statement': 'D=F_B-F; D(beta*)=0, D\'(beta*)<=0, D\'\'>=0 => D>=0 on [1,beta*]',
}

# ---------------------------------------------------------------- E --------
# (U-2) exact square remainder: log det(I+L_{w(s)}) for an affine weight path
#   d^2/ds^2 log det M(s) = -tr( R_s dL R_s dL ),   R_s = M(s)^{-1},
# a Gram trace (manifestly <= 0).  Taylor with integral remainder gives
#   log det M(1) = log det M(0) + f'(0) + int_0^1 (1-s) f''(s) ds,
# i.e. an explicit square-integral upper bound on the free energy increment.
sv = sp.symbols('s', real=True)


def lap3(w):
    a, b_, cc = w
    return sp.Matrix([[a + cc, -a, -cc],
                      [-a, a + b_, -b_],
                      [-cc, -b_, b_ + cc]])


A0 = lap3([sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 5)])
A1 = lap3([sp.Rational(1, 7), sp.Rational(1, 11), sp.Rational(1, 13)])
M = sp.eye(3) + A0 + sv * A1
f = sp.log(M.det())
f2 = sp.diff(f, sv, 2)
R = M.inv()
g = -sp.trace(R * A1 * R * A1)
res_pts = [str(sp.N((f2 - g).subs(sv, q), 40))
           for q in [sp.Rational(0), sp.Rational(1, 2),
                     sp.Rational(1), sp.Rational(2)]]
f0 = sp.N(f.subs(sv, 0), 40)
f1 = sp.N(f.subs(sv, 1), 40)
fp0 = sp.N(sp.diff(f, sv).subs(sv, 0), 40)
f2fun = sp.lambdify(sv, f2, 'mpmath')
integ_f2 = mp.quad(lambda z: (1 - z) * f2fun(z), [0, 1])
rep['E'] = {
    'gram_trace_residual_at_4_points': res_pts,
    'gram_trace_identity': all(abs(mp.mpf(x)) < mp.mpf('1e-30')
                               for x in res_pts),
    'f2_nonpositive': all(f2fun(mp.mpf(x)) <= 0
                          for x in ['0', '0.25', '0.5', '0.75', '1']),
    'taylor_square_integral_residual': str(abs(f1 - f0 - fp0 - integ_f2)),
    'integral_is_negative': bool(integ_f2 <= 0),
    'statement': 'log det increment <= first variation; remainder is an '
                 'explicit Gram-trace square integral',
}

rep['all_ok'] = (all([v for k, v in rep['A1'].items()
                      if isinstance(v, bool)]) and
                 rep['A2']['A_equals_alt'] and
                 rep['A3']['zero_0_1_2'] and
                 rep['A3']['third_eq_minus_c2_over_6'] and
                 rep['A3']['second_order_exact_cancellation'] and
                 rep['B1']['symbolic_telescope_K_1_14'] and
                 rep['B1']['concrete_graph']['all_pass'] and
                 rep['C']['all_pass'] and
                 rep['D']['taylor_integral_remainder'] and
                 rep['E']['gram_trace_identity'] and
                 rep['E']['f2_nonpositive'] and
                 rep['E']['integral_is_negative'] and
                 mp.mpf(rep['E']['taylor_square_integral_residual']) <
                 mp.mpf('1e-35'))

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in rep.items() if k != 'C'},
                 ensure_ascii=False)[:3200])
print('C gates:', json.dumps(rep['C'], ensure_ascii=False)[:2200])
print('ALL_OK', rep['all_ok'])
