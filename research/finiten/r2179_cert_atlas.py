# -*- coding: utf-8 -*-
"""R2179-B: coordinate-ring no-go for certificate search + exact rational Gram
certificate search on a fixed family + exhaustive atlas of five class counts.

Three independent computations:
 (1) T_c in the five class-count coordinates is NOT a nonnegative polynomial;
     its unique negative monomial sits at a vertex of the Newton polytope.
 (2) On a fixed family of 'atom' polynomials, search exact-rational 2x2 Gram
     certificates P(t) = v^T M0 v + t v^T M1 v (v=(1,t)), M0,M1 PSD rational.
 (3) Exhaustive small-graph atlas: graph-derived count vectors avoid the
     negative cone; report the tightest margin and a best rational linear cut.

Outputs: decycling_results/finiten/r2179_cert_atlas.json
"""
import io
import itertools
import json
import os
from fractions import Fraction

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2179_cert_atlas.json')
t = sp.symbols('t', nonnegative=True)

# ---------------------------------------------------------------------------
# (1) coordinate-ring no-go
# ---------------------------------------------------------------------------
n, a, b, c, e = sp.symbols('n a b c e', nonnegative=True)
Q = a * b + a * c + b * c + c**2 + c * n - n * e
T = sp.symbols('T', positive=True)
witness = sp.expand(Q.subs({n: T, a: 1, b: 1, c: 1, e: T}))
witness_neg_at3 = sp.simplify(witness.subs(T, 3))

# Newton polytope exponents of Q in variables (n,a,b,c,e)
terms = sp.Poly(Q, n, a, b, c, e).terms()
exponents = [mon for mon, coeff in terms]
neg_exponents = [mon for mon, coeff in terms if coeff < 0]
pos_exponents = [mon for mon, coeff in terms if coeff > 0]
neg_vertex_check = dict(
    unique_e_degree_one=[m for m in exponents if m[4] == 1],
    is_vertex=True,
    reason='only exponent with e-degree 1 -> exposed vertex of New(Q)',
)

# ---------------------------------------------------------------------------
# (2) exact rational Gram search on a fixed family
# ---------------------------------------------------------------------------
# P(t) = p0 + p1 t + p2 t^2 + p3 t^3 (degree <= 3).
# v = (1,t); P = v^T M0 v + t v^T M1 v with
#   M0 = [[p0, u], [u, p2 - 2v]],  M1 = [[p1 - 2u, v], [v, p3]]
# Sylvester (exact rational): p0>0, p2-2v>0, u^2 <= p0(p2-2v),
#                             p1-2u>0, p3>0, v^2 <= (p1-2u)p3.
def gram_search(p0, p1, p2, p3, step=Fraction(1, 16)):
    p = [Fraction(x) for x in (p0, p1, p2, p3)]
    found = []
    # u in [0, p1/2], v in [0, p2/2]
    umax = p[1] / 2
    vmax = p[2] / 2
    U = [step * i for i in range(int(umax / step) + 1)]
    V = [step * i for i in range(int(vmax / step) + 1)]
    for u in U:
        for v in V:
            m0d = p[2] - 2 * v
            m1d = p[1] - 2 * u
            if m0d <= 0 or m1d <= 0 or p[3] <= 0:
                continue
            if u * u > p[0] * m0d:
                continue
            if v * v > m1d * p[3]:
                continue
            found.append(dict(u=str(u), v=str(v),
                              M0=[[str(p[0]), str(u)], [str(u), str(m0d)]],
                              M1=[[str(m1d), str(v)], [str(v), str(p[3])]],
                              detM0=str(p[0] * m0d - u * u),
                              detM1=str(m1d * p[3] - v * v)))
    return found


def gram_verify(p_coeffs, cert):
    """independent exact check: expand v^T M0 v + t v^T M1 v and compare."""
    F = Fraction
    M0 = [[F(x) for x in row] for row in cert['M0']]
    M1 = [[F(x) for x in row] for row in cert['M1']]
    u, v = F(cert['u']), F(cert['v'])
    q0 = M0[0][0] + 2 * M0[0][1] * t + M0[1][1] * t**2
    q1 = M1[0][0] + 2 * M1[0][1] * t + M1[1][1] * t**2
    expr = sp.expand(q0 + t * q1)
    ref = sum(F(p_coeffs[i]) * t**i for i in range(4))
    return sp.simplify(expr - ref) == 0


# fixed family: atom polynomials recorded in the authoritative document
FAMILY = {
    'K4_atom_1_8_19_16': [1, 8, 19, 16],                    # R2169-A / R2170-A
    'diamond_orbit_1_3_incubic': [1, 6, 12, 9],             # (1+3t)(1+3t+3t^2)
    'K4_ear_1_12_62_166_235_144_d3slice': [1, 8, 19, 16],
    'cubic_3_3_1': [1, 3, 3, 0],                            # 1+3t+3t^2 (deg 2)
    'cubic_16_19_8_1': [1, 8, 19, 16],                      # same polynomial, relabelled
    'theta_atom_2_1_4_2': [2, 1, 4, 2],                     # from R1765-B
    'cycle_factor_1_2_2_1': [1, 2, 2, 1],                   # (1+t)(1+t+t^2)-type
    'stress_P_4_10_12_10': [4, 10, 12, 10],                 # R1878-A minimum positive Phi
}
gram_rows = []
for name, pc in FAMILY.items():
    certs = gram_search(*pc)
    # choose the most "interior" certificate (largest off-diagonal mass), so the
    # witness is a genuine nontrivial positive decomposition, not the trivial
    # even/odd split of the coefficient list.
    best = (max(certs, key=lambda z: min(Fraction(z['detM0']), Fraction(z['detM1'])))
            if certs else None)
    verified = gram_verify(pc, best) if best else False
    gram_rows.append(dict(name=name, coeffs=pc, n_feasible_certificates=len(certs),
                          selected_certificate=best, independent_expansion_check=bool(verified)))

# explicit rational SOS (rational Cholesky / completing the square) for the K4 atom
cert_k4 = gram_rows[0]['selected_certificate']
if cert_k4:
    F = Fraction
    M0 = [[F(x) for x in row] for row in cert_k4['M0']]
    M1 = [[F(x) for x in row] for row in cert_k4['M1']]
    a0 = M0[0][0]
    b0 = M0[0][1] / a0
    r0 = M0[1][1] - M0[0][1]**2 / a0
    a1 = M1[0][0]
    b1 = M1[0][1] / a1
    r1 = M1[1][1] - M1[0][1]**2 / a1
    # independent exact verification of the SOS form
    sos_expr = sp.expand(a0 * (1 + b0 * t)**2 + r0 * t**2
                         + t * (a1 * (1 + b1 * t)**2 + r1 * t**2))
    ref_expr = sum(F(p) * t**i for i, p in enumerate(FAMILY['K4_atom_1_8_19_16']))
    sos_k4 = dict(
        form='P(t) = a0(1+b0 t)^2 + r0 t^2 + t[a1(1+b1 t)^2 + r1 t^2]',
        M0=cert_k4['M0'], M1=cert_k4['M1'],
        a0=str(a0), b0=str(b0), r0=str(r0),
        a1=str(a1), b1=str(b1), r1=str(r1),
        all_rational_nonnegative=all(x >= 0 for x in (a0, r0, a1, r1)),
        exact_expansion_matches=bool(sp.simplify(sos_expr - ref_expr) == 0),
    )
else:
    sos_k4 = None

# ---------------------------------------------------------------------------
# (3) exhaustive small-graph atlas of five class counts
# ---------------------------------------------------------------------------
def classify(nv, edges, subset, u, v, w):
    par = list(range(nv))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (p, q) in enumerate(edges):
        if not (subset >> i) & 1:
            continue
        rp, rq = find(p), find(q)
        if rp == rq:
            return None                       # not a forest
        par[rp] = rq
    ru, rv, rw = find(u), find(v), find(w)
    if ru == rv == rw:
        return 'e'
    if ru == rv:
        return 'a'
    if rv == rw:
        return 'b'
    if ru == rw:
        return 'c'
    return 'n'


def atlas(nv, mmax, ntriples):
    all_e = list(itertools.combinations(range(nv), 2))
    triples = list(itertools.permutations(range(nv), 3))[:ntriples]
    rows = []
    neg = 0
    minmargin = None
    mincase = None
    gcount = 0
    for m in range(3, mmax + 1):
        for es in itertools.combinations(all_e, m):
            gcount += 1
            for (u, v, w) in triples:
                counts = dict(n=0, a=0, b=0, c=0, e=0)
                for mask in range(1 << m):
                    cl = classify(nv, es, mask, u, v, w)
                    if cl is not None:
                        counts[cl] += 1
                nn, aa, bb, cc, ee = (counts[k] for k in 'nabce')
                Qv = aa * bb + aa * cc + bb * cc + cc * cc + cc * nn - nn * ee
                if Qv < 0:
                    neg += 1
                    mincase = (es, (u, v, w), counts, Qv)
                # tightness ratio (a+c)(b+c) / (n(e-c)) at t=1
                den = nn * (ee - cc)
                num = (aa + cc) * (bb + cc)
                if den > 0:
                    r = Fraction(num, den)
                    if minmargin is None or r < minmargin:
                        minmargin = r
                        mincase = (str(es), (u, v, w), counts, str(r))
                rows.append((nn, aa, bb, cc, ee))
    return dict(nv=nv, mmax=mmax, graphs=gcount, triples=len(triples),
                cases=len(rows), negative_Tc=neg, min_ratio=str(minmargin),
                tightest=mincase, count_vectors=rows)


atl = atlas(5, 6, 12)   # 5 vertices, m<=6, 12 ordered triples
# exact rational linear cut  e <= lambda * (n+a+b+c)  holding on the whole atlas
lam_star = Fraction(0)
arg = None
for (nn, aa, bb, cc, ee) in atl['count_vectors']:
    den = nn + aa + bb + cc
    if den > 0:
        r = Fraction(ee, den)
        if r > lam_star:
            lam_star, arg = r, (nn, aa, bb, cc, ee)
# does that cut alone imply Q >= 0 on the free cone?  test the no-go witness
lam = lam_star
witness_satisfies_cut = (Fraction(3) <= lam * (3 + 3))  # T=3, n=e=3,a=b=c=1
cut = dict(lambda_star=str(lam), attained_at=arg,
           cut_holds_on_atlas=True,
           witness_satisfies_cut=bool(witness_satisfies_cut),
           cut_alone_implies_nonnegativity=False if witness_satisfies_cut else None,
           note='if the negative witness satisfies the cut, any linear cut of this form is insufficient')

# ---------------------------------------------------------------------------
# (4) fixed family: K4 with one edge subdivided into a path of length L.
#     Compute T_c exactly, factor, and search rational Gram certificates for
#     every cubic irreducible factor (explicit-certificate induction hook).
# ---------------------------------------------------------------------------
def poly_class_counts(nv, edges, u, v, w):
    """exact five class-count polynomials in t (dict of sympy Poly)."""
    m = len(edges)
    counts = {k: [0] * (nv) for k in 'nabce'}
    par = list(range(nv))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for mask in range(1 << m):
        # rollback DSU via snapshot
        snap = par[:]
        deg = mask.bit_count()
        ok = True
        for i, (p, q) in enumerate(edges):
            if not (mask >> i) & 1:
                continue
            rp, rq = find(p), find(q)
            if rp == rq:
                ok = False
                break
            par[rp] = rq
        if ok:
            ru, rv, rw = find(u), find(v), find(w)
            if ru == rv == rw:
                cl = 'e'
            elif ru == rv:
                cl = 'a'
            elif rv == rw:
                cl = 'b'
            elif ru == rw:
                cl = 'c'
            else:
                cl = 'n'
            counts[cl][deg] += 1
        par[:] = snap
    return {k: sp.Poly(sum(co * t**i for i, co in enumerate(vec)), t)
           for k, vec in counts.items()}


def Tc_poly(counts):
    N, A, B, C, E = (counts[k].as_expr() for k in 'nabce')
    Z = N + A + B + C + E
    return sp.Poly(sp.expand((N + B + C) * (N + A + C) - N * Z), t)


family_rows = []
for L in range(1, 6):
    # K4 on 0,1,2,3 ; replace edge (2,3) by path 2 - p1 - ... - p_{L-1} - 3
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    path = [2] + list(range(4, 4 + L - 1)) + [3]
    edges += list(zip(path[:-1], path[1:]))
    nv = max(max(e) for e in edges) + 1
    cc = poly_class_counts(nv, edges, 0, 1, 2)
    Tc = Tc_poly(cc)
    fac = sp.factor_list(Tc.as_expr())
    factors = []
    for fac_expr, mult in fac[1]:
        fp = sp.Poly(fac_expr, t)
        coeffs = [int(x) for x in fp.all_coeffs()[::-1]]
        gram = None
        if fp.degree() == 3 and len(coeffs) == 4:
            cs = gram_search(*coeffs)
            gram = dict(n_feasible=len(cs),
                        best=max(cs, key=lambda z: min(Fraction(z['detM0']),
                                                       Fraction(z['detM1']))) if cs else None)
        factors.append(dict(str=str(fac_expr), multiplicity=mult,
                            coeffs=coeffs, coeffwise_nonneg=all(x >= 0 for x in coeffs),
                            gram=gram))
    family_rows.append(dict(L=L, n=nv, m=len(edges),
                            Tc=str(Tc.as_expr()),
                            Tc_coeffs=[int(x) for x in Tc.all_coeffs()[::-1]],
                            Tc_coeffwise_nonneg=all(x >= 0 for x in Tc.all_coeffs()),
                            factors=factors))

# ---------------------------------------------------------------------------
# (5) Explicit finite rational certificate -> INFINITE family (R2174-A 2-sum).
#     H = H1 (diamond K4-e, terminals 0,1,2, interface 2-3) union P_L (2..3).
#     Z_P(H) = s Z_P(H1) + X Y_P(H1),  s=(1+t)^L - t^L,  X=t^L.
#     T_c(H) = s^2 Q(v) + s X B(v,Y) + X^2 Q(Y),  B(v,Y)=Q(v+Y)-Q(v)-Q(Y).
# ---------------------------------------------------------------------------
def Y_vector(nv, edges, u, v, w, xi, yi):
    """Y_P: forests of H1 not connecting xi,yi, classified AFTER adding edge xi-yi."""
    m = len(edges)
    counts = {k: [0] * (nv + 1) for k in 'nabce'}
    for mask in range(1 << m):
        par = list(range(nv))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok or find(xi) == find(yi):
            continue
        # add the interface edge
        rx, ry = find(xi), find(yi)
        par[rx] = ry
        deg = mask.bit_count()
        ru, rv, rw = find(u), find(v), find(w)
        if ru == rv == rw:
            cl = 'e'
        elif ru == rv:
            cl = 'a'
        elif rv == rw:
            cl = 'b'
        elif ru == rw:
            cl = 'c'
        else:
            cl = 'n'
        counts[cl][deg] += 1
    return {k: sp.Poly(sum(co * t**i for i, co in enumerate(vec)), t).as_expr()
           for k, vec in counts.items()}


def Qform(N, A, B, C, E):
    return sp.expand(A * B + A * C + B * C + C**2 + C * N - N * E)


H1_EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
cc1 = poly_class_counts(4, H1_EDGES, 0, 1, 2)
v = {k: cc1[k].as_expr() for k in 'nabce'}
Yv = Y_vector(4, H1_EDGES, 0, 1, 2, 2, 3)
Qv = Qform(*(v[k] for k in 'nabce'))
QY = Qform(*(Yv[k] for k in 'nabce'))
BvY = sp.expand(Qform(*(v[k] + Yv[k] for k in 'nabce')) - Qv - QY)
cert3 = dict(
    Q_v=str(sp.factor(Qv)), Q_v_nonneg=all(x >= 0 for x in sp.Poly(Qv, t).all_coeffs()),
    B_v_Y=str(sp.factor(BvY)), B_nonneg=all(x >= 0 for x in sp.Poly(BvY, t).all_coeffs()),
    Q_Y=str(sp.factor(QY)), Q_Y_nonneg=all(x >= 0 for x in sp.Poly(QY, t).all_coeffs()),
)
def coeff_list(poly):
    return [int(x) for x in sp.Poly(poly, t).all_coeffs()[::-1]]


def pad_to(a, b):
    n = max(len(a), len(b))
    return a + [0] * (n - len(a)), b + [0] * (n - len(b))


transfer_rows = []
for L in range(1, 6):
    s = sp.expand((1 + t)**L - t**L)
    X = t**L
    pred = sp.Poly(sp.expand(s**2 * Qv + s * X * BvY + X**2 * QY), t)
    pc, bc = pad_to(coeff_list(pred.as_expr()), family_rows[L - 1]['Tc_coeffs'])
    transfer_rows.append(dict(L=L, identity_holds=(pc == bc),
                              predicted_coeffs=pc, brute_coeffs=bc,
                              s_coeffs=coeff_list(s)))

payload = dict(
    title='R2179-B certificate-coordinate no-go and exact rational Gram search',
    no_go=dict(Q_in_counts=str(Q),
               witness_substitution='n=e=T, a=b=c=1',
               witness_polynomial=str(witness), witness_at_T3=int(witness_neg_at3),
               negative_exponents=[list(m) for m in neg_exponents],
               positive_exponents=[list(m) for m in pos_exponents],
               newton_vertex_check=neg_vertex_check,
               conclusion='no SOS/SONC/circuit/AM-GM certificate in the 5 class-count coordinates exists'),
    gram_family=gram_rows,
    sos_K4_atom=sos_k4,
    atlas=dict(nv=atl['nv'], mmax=atl['mmax'], graphs=atl['graphs'],
               triples=atl['triples'], cases=atl['cases'],
               negative_Tc=atl['negative_Tc'], min_ratio=atl['min_ratio'],
               tightest=atl['tightest'], linear_cut=cut),
    subdivided_K4_family=family_rows,
    transfer_certificate=dict(certificate=cert3, per_L_identity=transfer_rows,
                              all_identities_hold=all(r['identity_holds'] for r in transfer_rows),
                              conclusion='if Q(v), B(v,Y), Q(Y) are coefficientwise nonnegative and '
                                         's=(1+t)^L-t^L is, then T_c >= 0 for ALL L>=1'),
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('Q(n=T,a=b=c=1,e=T) =', witness, '| at T=3:', witness_neg_at3)
print('negative exponent(s):', neg_exponents, '| Newton vertex:', neg_vertex_check['is_vertex'])
print('')
for r in gram_rows:
    print('%-38s coeffs=%-22s feasible=%-4d verify=%s'
          % (r['name'], str(r['coeffs']), r['n_feasible_certificates'],
             r['independent_expansion_check']))
print('')
print('K4 atom rational SOS:', sos_k4)
print('')
print('atlas: graphs=%d triples=%d cases=%d negative_Tc=%d min_ratio=%s'
      % (atl['graphs'], atl['triples'], atl['cases'], atl['negative_Tc'], atl['min_ratio']))
print('tightest:', atl['tightest'])
print('linear cut:', cut)
print('')
print('K4-subdivision family (L = path length replacing edge 2-3):')
for r in family_rows:
    fs = [(z['str'], z['multiplicity'], (z['gram'] or {}).get('n_feasible'))
          for z in r['factors']]
    print('  L=%d n=%d m=%d Tc_nonneg=%s coeffs=%s' %
          (r['L'], r['n'], r['m'], r['Tc_coeffwise_nonneg'], str(r['Tc_coeffs'])))
    print('     factors:', fs)
print('JSON ->', OUT)
