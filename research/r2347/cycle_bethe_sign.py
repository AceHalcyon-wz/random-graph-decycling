# -*- coding: utf-8 -*-
"""R2348-A: exact Bethe-vs-true sign for the 1-orientation site-bond model
on the single cycle C_n (the F24 interpolation carrier).

Model.  Each vertex v is either deleted (x_v=0) or retained (x_v=1);
each edge e_v=(v,v+1) is unoccupied (0), occupied by its left endpoint (A,
v -> v+1), or occupied by its right endpoint (B, v+1 -> v).  Constraints:
  x_v=0  => tau_{v-1}=tau_v=0;
  x_v=1, tau_{v-1}=B  => v has already used its out-edge, so tau_v in {B,0};
  x_v=1, tau_{v-1} in {A,0} => tau_v in {A,B,0};
  x_v=x_{v+1}=1 => tau_v != 0;  x_{v+1}=0 => tau_v=0.
Weight lambda^{sum x_v}.  This is exactly the 1-orientation encoding of
induced pseudoforests: M(A)=prod_{tree comp C}|C| * 2^{u(A)}.

Transfer matrix T (states (tau_{v-1},x_v) = (0,0),(0,1),(A,1),(B,1)),
with the vertex weight attached to the arriving state:

    T = [[1, lam, 0,   0  ],
         [1, 0,   lam, lam],
         [1, 0,   lam, lam],
         [1, 0,   0,   lam]]

Ztilde(C_n) = tr(T^n).  On the infinite chain Bethe/BP is exact, so
F_B = log lambda_1(T), F = (1/n) log tr(T^n), and

    D_n := F_B - F = -(1/n) log( 1 + sum_{j>=2} (lambda_j/lambda_1)^n ),

i.e. the sign of (U) is decided by the signed sum of SUBDOMINANT
eigenvalue ratios.  This is the minimal exactly solvable instance of
"higher-order signed cancellation" in the loop series.

Independent engine: enumerate all 2^n vertex subsets A of C_n, compute
M(A) from component sizes and cyclicity, and form sum_A lambda^{|A|} M(A).
Compare coefficient-by-coefficient with tr(T^n).

Output: decycling_results/finiten/r2348_cycle_bethe_sign.json
"""
import io
import json
import os
from collections import defaultdict

import mpmath as mp
import sympy as sp

mp.mp.dps = 60
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2348_cycle_bethe_sign.json')
lam = sp.symbols('lam', positive=True)
T = sp.Matrix([[1, lam, 0, 0],
               [1, 0, lam, lam],
               [1, 0, lam, lam],
               [1, 0, 0, lam]])
rep = {'model': '1-orientation site-bond CSP on C_n',
       'sympy': sp.__version__, 'dps': mp.mp.dps}


def M_of_subset(n, mask):
    """M(A) for C_n: product of path-component sizes, times 2 for the cycle"""
    if mask == (1 << n) - 1:
        return 2  # single unicyclic component spanning the whole cycle
    # path components of the induced subgraph on the cyclic vertex set
    verts = [v for v in range(n) if (mask >> v) & 1]
    if not verts:
        return 1
    prod = 1
    seen = set()
    for v in verts:
        if v in seen:
            continue
        # walk right while consecutive vertices are retained
        s, u = 0, v
        while (mask >> (u % n)) & 1 and (u % n) not in seen:
            seen.add(u % n)
            s += 1
            u += 1
        # walk left from v-1 as well (needed when the run wraps around)
        u = v - 1
        while (mask >> (u % n)) & 1 and (u % n) not in seen:
            seen.add(u % n)
            s += 1
            u -= 1
        prod *= s
    return prod


def ztilde_brute(n):
    poly = defaultdict(int)
    for mask in range(1 << n):
        k = mask.bit_count()
        poly[k] += M_of_subset(n, mask)
    return sp.Poly(sum(poly[k] * lam ** k for k in sorted(poly)), lam)


gate = []
for n in range(3, 11):
    tr = sp.Poly(sp.trace(T ** n), lam)
    br = ztilde_brute(n)
    gate.append({'n': n,
                 'tr_Tn': str(tr.as_expr()),
                 'brute': str(br.as_expr()),
                 'match': sp.expand(tr.as_expr() - br.as_expr()) == 0})
rep['independent_engine'] = {'gates': gate,
                             'all_match': all(g['match'] for g in gate)}

# spectral sign of D_n at several lambda values
spec = []
for lv in [1, 2, 5, 20]:
    Tn = sp.Matrix(4, 4, lambda i, j: T[i, j].subs(lam, lv))
    # mpmath eig is the authoritative spectral engine
    Mmp = mp.matrix([[mp.mpf(str(Tn[i, j])) for j in range(4)]
                     for i in range(4)])
    ev, _ = mp.eig(Mmp)
    evs = sorted([complex(z) for z in ev], key=lambda z: -abs(z))
    l1 = evs[0]
    r2 = evs[1] / l1
    rho, theta = abs(r2), mp.arg(mp.mpc(r2.real, r2.imag) / abs(r2))
    rows = []
    for n in range(3, 21):
        s = sum((z / l1) ** n for z in evs[1:])
        phase = 2 * rho ** n * mp.cos(n * theta)
        D = -mp.log(1 + s) / n
        rows.append({'n': n, 'sum_subdominant_re': str(mp.re(s)),
                     'phase_prediction': str(phase),
                     'phase_residual': str(abs(mp.re(s) - phase)),
                     'D': str(mp.re(D)),
                     'U_holds': bool(mp.re(s) <= 0)})
    spec.append({'lambda': lv,
                 'eigenvalues': [str(z) for z in evs],
                 'Perron': str(l1),
                 'rho': str(rho), 'theta': str(theta),
                 'max_phase_residual': str(max(mp.mpf(r['phase_residual'])
                                               for r in rows)),
                 'rows': rows,
                 'even_odd_alternates': all(
                     rows[i]['U_holds'] != rows[i + 1]['U_holds']
                     for i in range(len(rows) - 1)),
                 'D_decays': bool(abs(mp.mpf(rows[-1]['D'])) <
                                  abs(mp.mpf(rows[0]['D'])))})
rep['spectral'] = spec

# fully exact rational certificate that (U) FAILS pointwise on a cycle.
# If p(z)=det(z I - T) has no real root above a rational bound b, then the
# Perron root lambda_1 <= b; if also b^n < tr(T^n), then
#   F = (1/n) log tr(T^n) > log lambda_1 = F_B.
z = sp.symbols('z', real=True)
certs = []
for lv, nn in [(5, 3), (20, 3)]:
    Tn = T.subs(lam, lv)
    p = sp.Poly(sp.expand((z * sp.eye(4) - Tn).det()), z)
    trn = int(sp.trace(Tn ** nn))
    Mmp = mp.matrix([[mp.mpf(str(Tn[i, j])) for j in range(4)]
                     for i in range(4)])
    ev, _ = mp.eig(Mmp)
    l1 = max(mp.re(e) for e in ev)
    bnum = int(mp.ceil(l1 * 100)) + 1
    b = sp.Rational(bnum, 100)
    pb = sp.nsimplify(p.eval(b))
    nroots_above = p.count_roots(b, sp.oo)
    certs.append({
        'lambda': lv, 'n': nn, 'tr_Tn': trn,
        'charpoly': str(p.as_expr()),
        'Perron_numeric': str(l1),
        'rational_bound': str(b),
        'p_at_bound_positive': bool(pb > 0),
        'no_real_root_above_bound': nroots_above == 0,
        'bound_power': str(sp.nsimplify(b ** nn)),
        'bound_power_lt_tr': bool(b ** nn < trn),
        'certificate_valid': bool(pb > 0 and nroots_above == 0 and
                                  b ** nn < trn),
    })
rep['exact_counterexamples'] = {
    'gates': certs,
    'claim': 'F_B - F < 0, i.e. the pointwise Bethe upper bound is false '
             'for the 1-orientation local-factor model on these cycles',
    'all_valid': all(c['certificate_valid'] for c in certs),
}
print('exact counterexamples:', [(c['lambda'], c['n'], c['tr_Tn'],
                                  c['rational_bound'],
                                  c['certificate_valid']) for c in certs])

# dominant subdominant ratio controls the sign
rep['criterion'] = {
    'identity': 'F_B - F = -(1/n) log(1 + sum_{j>=2} (lambda_j/lambda_1)^n)',
    'U_iff': 'sum_{j>=2} (lambda_j/lambda_1)^n <= 0',
    'mechanism': 'signed cancellation of subdominant eigenvalue phases; '
                 'even/odd cycle lengths contribute opposite signs',
    'no_go': 'the pointwise Bethe upper bound is NOT a theorem for all '
             'graphs in the 1-orientation local-factor model; (U) must be '
             'an ER-whp / rate-level statement, or must carry the rooting tax',
}

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('independent_engine all_match:', rep['independent_engine']['all_match'])
for s in spec:
    print('lambda', s['lambda'], 'eigs', [z[:24] for z in s['eigenvalues']])
    print('  n=3..10 U_holds:', [r['U_holds'] for r in s['rows'][:8]])
    print('  D(n=3)', s['rows'][0]['D'], 'D(n=20)', s['rows'][-1]['D'],
          'alternates', s['even_odd_alternates'], 'decays', s['D_decays'])
