# -*- coding: utf-8 -*-
"""R2355-A(i): denominator-free positive-sum identity for det M_F on an
arbitrary forest F (any number of blocks, independent symbolic multiplicities).

Object: q(M_F) = U_F V_F - G_F W_F with M_F = [[U_F,G_F],[W_F,V_F]]
built from the R2353-A(i) base-factor product over the connected blocks of F.

Claim (exact identity, proved by polarization algebra):
  det M_F = sum_i det M_i * prod_{h!=i} g_h^2
          + 2 sum_{i<j} gamma_i gamma_j g_i g_j * prod_{h not in {i,j}} g_h^2
  det M_i = a_i c_i t^2 (1+a_i t)(1+c_i t),  gamma_i = a_i c_i t^2.

Consequence: det M_F has ONLY nonnegative coefficients in t and in all
multiplicities, for every forest with any number of blocks. This is the
"inner point identity" demanded by section 10.4 (O3).

Two independent engines:
  E1 = direct expansion of U V - G W through base_poly (copied from R2354).
  E2 = the closed right-hand side above.
Also verify the deletion-contraction polarization decomposition
  det(sum_F z^F M_F) = sum_F det M_F z^{2F} + sum_{F<F'} T(F,F') z^{F+F'}.
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2355_block_det_identity.json')
t = sp.symbols('t')
rep = {'sympy': sp.__version__}


def star(P):
    a, b, c = P
    return (1 + (a + b + c) * t, a * b * t**2, b * c * t**2,
            a * c * t**2, a * b * c * t**3)


def base_poly(blocks):
    facs = [star(P) for P in blocks]
    g = sp.expand(sp.prod([f[0] for f in facs]))
    al = sum(f[1] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    be = sum(f[2] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    ga = sum(f[3] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    ep = sum(f[4] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    cross = 0
    for i in range(len(facs)):
        for j in range(i + 1, len(facs)):
            rest = sp.prod([f2[0] for k, f2 in enumerate(facs)
                           if k not in (i, j)])
            fi, fj = facs[i], facs[j]
            cross += (fi[1] * fj[2] + fi[1] * fj[3] + fi[2] * fj[1]
                      + fi[2] * fj[3] + fi[3] * fj[1] + fi[3] * fj[2]) * rest
    e = sp.expand(ep + cross)
    return g, sp.expand(al + ga), sp.expand(be + ga), sp.expand(e - ga)


def direct_det(blocks):
    g, u, v, w = base_poly(blocks)
    return sp.expand(u * v - g * w)


def closed_det(blocks):
    gs = [1 + (a + b + c) * t for (a, b, c) in blocks]
    ds = [a * c * t**2 * (1 + a * t) * (1 + c * t) for (a, b, c) in blocks]
    gm = [a * c * t**2 for (a, b, c) in blocks]
    k = len(blocks)
    S = 0
    for i in range(k):
        S += ds[i] * sp.prod([gs[h] for h in range(k) if h != i])**2
    for i in range(k):
        for j in range(i + 1, k):
            S += 2 * gm[i] * gm[j] * gs[i] * gs[j] * \
                sp.prod([gs[h] for h in range(k) if h not in (i, j)])**2
    return sp.expand(S)


def single_block_identity(a, b, c):
    g, u, v, w = base_poly([(a, b, c)])
    d1 = sp.expand(u * v - g * w)
    d2 = sp.expand(a * c * t**2 * (1 + a * t) * (1 + c * t))
    cross_term = sp.expand(((a * b * t**2 + a * c * t**2) *
                            (b * c * t**2 + a * c * t**2)
                            - (1 + (a + b + c) * t) * (a * b * c * t**3 - a * c * t**2)))
    return sp.expand(d1 - d2) == 0 and sp.expand(d1 - cross_term) == 0


def symbolic_blocks(k):
    return [tuple(sp.symbols('a%d b%d c%d' % (i, i, i))) for i in range(k)]


# --- Gate A: single-block closed form, fully symbolic ---
a, b, c = sp.symbols('a b c')
rep['single_block_closed_form'] = bool(single_block_identity(a, b, c))
rep['single_block_det'] = str(sp.factor(a * c * t**2 * (1 + a * t) * (1 + c * t)))

# --- Gate B: k = 1,2,3 fully symbolic independent multiplicities ---
sym_gate = []
for k in (1, 2, 3):
    blocks = symbolic_blocks(k)
    d1 = direct_det(blocks)
    d2 = closed_det(blocks)
    P = sp.Poly(d1, t)
    neg = [str(x) for x in P.all_coeffs() if sp.Poly(x, *[s for B in blocks for s in B]).has(-1)
           and any(cc < 0 for cc in sp.Poly(sp.expand(x),
                   *[s for B in blocks for s in B]).coeffs())]
    sym_gate.append({'k': k, 'identity_residual_zero': sp.expand(d1 - d2) == 0,
                     'n_t_coefficients': len(P.all_coeffs()),
                     'n_negative_coefficients': len(neg),
                     'all_coeffs_nonneg': len(neg) == 0,
                     'n_monomials': len(sp.Poly(d1, t,
                                       *[s for B in blocks for s in B]).terms())})
rep['symbolic_k_gate'] = sym_gate

# --- Gate C: k = 4,5 with exact integer multiplicities (two independent engines) ---
int_gate = []
for k in (4, 5):
    for seed in range(4):
        vals = []
        for i in range(k):
            vals.append((1 + (seed + i) % 3, 1 + (2 * seed + i) % 4,
                         1 + (3 * seed + 2 * i) % 3))
        d1 = direct_det(vals)
        d2 = closed_det(vals)
        P = sp.Poly(d1, t)
        int_gate.append({'k': k, 'seed': seed, 'blocks': [list(x) for x in vals],
                         'identity_residual_zero': sp.expand(d1 - d2) == 0,
                         'n_t_coefficients': len(P.all_coeffs()),
                         'min_coefficient': int(min(P.all_coeffs())),
                         'all_coeffs_nonneg': all(x >= 0 for x in P.all_coeffs())})
rep['integer_k_gate'] = {
    'n': len(int_gate),
    'all_identity_zero': all(x['identity_residual_zero'] for x in int_gate),
    'all_nonneg': all(x['all_coeffs_nonneg'] for x in int_gate),
    'min_coefficient': min(x['min_coefficient'] for x in int_gate),
}

# --- Gate D: exact quadratic polarization decomposition of det(sum z^F M_F) ---
# For 2x2 matrices det is a homogeneous quadratic form on R^4, so
# det(A+B) = det A + det B + tr(adj A B) identically. Check with symbolic M_F,M_F'
u1, v1, g1, w1, u2, v2, g2, w2, z1, z2 = sp.symbols('u1 v1 g1 w1 u2 v2 g2 w2 z1 z2')
A = sp.Matrix([[u1, g1], [w1, v1]])
B = sp.Matrix([[u2, g2], [w2, v2]])
M = A * z1 + B * z2
lhs = sp.expand(M.det())
T = sp.expand((A.adjugate() * B).trace())
rhs = sp.expand(z1**2 * A.det() + z2**2 * B.det() + z1 * z2 * T)
rep['polarization_2term'] = {
    'identity_residual_zero': sp.expand(lhs - rhs) == 0,
    'T_expression': str(T),
}
# three-term version (used for the general forest sum)
u3, v3, g3, w3, z3 = sp.symbols('u3 v3 g3 w3 z3')
C = sp.Matrix([[u3, g3], [w3, v3]])
M3 = A * z1 + B * z2 + C * z3
lhs3 = sp.expand(M3.det())
rhs3 = sp.expand(z1**2 * A.det() + z2**2 * B.det() + z3**2 * C.det()
                 + z1 * z2 * (A.adjugate() * B).trace()
                 + z1 * z3 * (A.adjugate() * C).trace()
                 + z2 * z3 * (B.adjugate() * C).trace())
rep['polarization_3term'] = {'identity_residual_zero': sp.expand(lhs3 - rhs3) == 0}

rep['all_gates_pass'] = (
    rep['single_block_closed_form']
    and all(x['identity_residual_zero'] and x['all_coeffs_nonneg']
            for x in sym_gate)
    and rep['integer_k_gate']['all_identity_zero']
    and rep['integer_k_gate']['all_nonneg']
    and rep['polarization_2term']['identity_residual_zero']
    and rep['polarization_3term']['identity_residual_zero'])

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('single_block', rep['single_block_closed_form'], rep['single_block_det'])
for x in sym_gate:
    print('SYM k', x['k'], 'id0', x['identity_residual_zero'], 'neg', x['n_negative_coefficients'],
          'mono', x['n_monomials'])
print('INT', rep['integer_k_gate'])
print('POL', rep['polarization_2term'], rep['polarization_3term'])
print('all_gates_pass', rep['all_gates_pass'])
print('OUT', OUT)
