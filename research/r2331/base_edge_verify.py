# -*- coding: utf-8 -*-
"""R2331: independent brute-force forests check + adversarial search.

Path A (symbolic): factor-convolution model for C_h (base_edge_cert.py).
Path B (independent): enumerate ALL edge subsets of an explicit multigraph H,
classify each forest by the partition of the three terminals, obtain the five
class polynomials n,a,b,c,e, then compute
    T_c(H) = (n+b+c)(n+a+c) - n Z,  Z = n+a+b+c+e,
    C_h = (T_c(H) - T_c(H-h) - t^2 T_c(H/h)) / t.
This is an independent engine (no factor formulas, no deletion-contraction).

Also: adversarial search for negative t-coefficients of C_h over random
(mu,nu,F), plus two exact identities:
    alpha*beta + alpha*gamma + beta*gamma = epsilon*(g-1)   for every base factor
    a*b + a*c + b*c - G*s coefficientwise nonnegative for explicit F.
"""
import json
import os
import random
import sys
import sympy as sp

t = sp.symbols('t')
G, a, b, c, w, s = sp.symbols('G a b c w s')
p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')


def star(P):
    P0, P1, P2 = P
    return (1 + (P0+P1+P2)*t, P0*P1*t**2, P1*P2*t**2, P0*P2*t**2,
            P0*P1*P2*t**3)


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0*g), sp.expand(a0*g+G0*al), sp.expand(b0*g+G0*be),
            sp.expand(c0*g+G0*ga), sp.expand(w0*g+G0*ep),
            sp.expand(g*s0 + a0*(be+ga) + b0*(al+ga) + c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


def model_ch():
    mu, nu = star(p), star(q)
    lam = star(tuple(p[i]+q[i] for i in range(3)))
    f0 = add(add((G, a, b, c, w, s), mu), nu)
    f1 = add((G, a, b, c, w, s), lam)
    X0, Y0, Z0, n0 = XYZ(f0)
    X1, Y1, Z1, n1 = XYZ(f1)
    return sp.expand(X0*Y1 + X1*Y0 - n0*Z1 - n1*Z0)


CH_EXPR = model_ch()
CH_POLY = sp.Poly(CH_EXPR, G, a, b, c, w, s)
CH_TERMS = [(mon, sp.expand(co)) for mon, co in CH_POLY.terms() if co != 0]
PQ_T = list(p) + list(q) + [t]


def factor_of_bundle(kind, m):
    return (sp.Integer(1), m*t if kind == 0 else 0, m*t if kind == 1 else 0,
            m*t if kind == 2 else 0, sp.Integer(0))


def build_F(facs):
    fam = (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0),
           sp.Integer(0), sp.Integer(0))
    for fac in facs:
        fam = add(fam, fac)
    return fam


def model_ch_value(pv, qv, facs):
    """Fast: pre-split CH into aggregate monomials; substitute p,q first."""
    fam = build_F(facs)
    subpq = {p[0]: pv[0], p[1]: pv[1], p[2]: pv[2],
             q[0]: qv[0], q[1]: qv[1], q[2]: qv[2]}
    vals = (fam[0], fam[1], fam[2], fam[3], fam[4], fam[5])
    out = sp.Integer(0)
    for mon, coeff in CH_TERMS:
        cp = sp.expand(coeff.subs(subpq))
        if cp == 0:
            continue
        term = cp
        for v, e in zip(vals, mon):
            if e:
                term *= v**e
        out += term
    return sp.Poly(sp.expand(out), t)


# ---------------- Path B: explicit multigraph, brute force over edge subsets ----
def forest_classes(edges):
    m = len(edges)
    acc = [[0]*(m+1) for _ in range(5)]
    for mask in range(1 << m):
        parent = {}

        def find(x):
            root = x
            while parent.get(root, root) != root:
                root = parent[root]
            while parent.get(x, x) != x:
                nxt = parent[x]
                parent[x] = root
                x = nxt
            return root

        ok = True
        k = 0
        for i in range(m):
            if not (mask >> i) & 1:
                continue
            k += 1
            u, v = edges[i]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            parent[ru] = rv
        if not ok:
            continue
        r0, r1, r2 = find(0), find(1), find(2)
        if r0 != r1 and r1 != r2 and r0 != r2:
            cl = 0
        elif r0 == r1 and r1 != r2:
            cl = 1
        elif r1 == r2 and r0 != r1:
            cl = 2
        elif r0 == r2 and r0 != r1:
            cl = 3
        else:
            cl = 4
        acc[cl][k] += 1
    return [sp.Poly(sum(co*t**i for i, co in enumerate(row)), t) for row in acc]


def tc_from_classes(cl):
    n, aa, bb, cc, ee = [x.as_expr() for x in cl]
    Z = n+aa+bb+cc+ee
    return sp.expand((n+bb+cc)*(n+aa+cc) - n*Z)


def make_graph(pv, qv, facs, include_h=True):
    edges = []
    for kind, m in [(0, facs['b01']), (1, facs['b12']), (2, facs['b02'])]:
        for _ in range(m):
            edges.append(((0, 1), (1, 2), (0, 2))[kind])
    for j, (m0, m1, m2) in enumerate(facs['stars']):
        v = 5+j
        for _ in range(m0):
            edges.append((v, 0))
        for _ in range(m1):
            edges.append((v, 1))
        for _ in range(m2):
            edges.append((v, 2))
    for i, m in enumerate(pv):
        for _ in range(m):
            edges.append((3, i))
    for i, m in enumerate(qv):
        for _ in range(m):
            edges.append((4, i))
    if include_h:
        edges.append((3, 4))
    return edges


def contract_h(edges):
    out = []
    for u, v in edges:
        if (u, v) == (3, 4) or (v, u) == (3, 4):
            continue
        u = 3 if u == 4 else u
        v = 3 if v == 4 else v
        if u != v:
            out.append((u, v))
    return out


def brute_ch(pv, qv, facs):
    eH = make_graph(pv, qv, facs, True)
    e0 = make_graph(pv, qv, facs, False)
    e1 = contract_h(eH)
    clH, cl0, cl1 = (forest_classes(e) for e in (eH, e0, e1))
    tcH, tc0, tc1 = (tc_from_classes(cl) for cl in (clH, cl0, cl1))
    diff = sp.expand(tcH - tc0 - t**2*tc1)
    poly = sp.Poly(diff, t)
    if poly.coeff_monomial(1) != 0:
        return ('NOT_DIVISIBLE', str(diff))
    return ('OK', sp.Poly(sp.expand(diff/t), t), len(eH))


def random_facs(rng, nf):
    facs = {'b01': rng.randint(0, 2), 'b12': rng.randint(0, 2),
            'b02': rng.randint(0, 2), 'stars': []}
    seq = []
    for _ in range(nf):
        seq.append(tuple(rng.randint(0, 2) for _ in range(3)))
    facs['stars'] = seq
    mfacs = [factor_of_bundle(i, facs[k])
             for i, k in enumerate(('b01', 'b12', 'b02')) if facs[k]]
    for m in seq:
        mfacs.append(star(m))
    return facs, mfacs


def main():
    rng = random.Random(20261106)
    report = {'sympy': sp.__version__, 'brute': [], 'adversarial': {},
              'identities': {}}

    bad = []
    for m0 in range(5):
        for m1 in range(5):
            for m2 in range(5):
                g, al, be, ga, ep = star((m0, m1, m2))
                if sp.expand(al*be+al*ga+be*ga - ep*(g-1)) != 0:
                    bad.append((m0, m1, m2))
    report['identities']['W_f_equals_eps_g_minus_1'] = {
        'checked': 125, 'failures': len(bad)}
    print('identity1', len(bad), flush=True)

    neg, checked = 0, 0
    for _ in range(150):
        facs, mfacs = random_facs(rng, rng.randint(0, 3))
        fam = build_F(mfacs)
        val = sp.expand(fam[1]*fam[2]+fam[1]*fam[3]+fam[2]*fam[3]-fam[0]*fam[5])
        checked += 1
        if min(sp.Poly(val, t).all_coeffs()) < 0:
            neg += 1
    report['identities']['abc_minus_Gs'] = {'checked': checked, 'negative': neg}
    print('identity2', neg, flush=True)

    negcases, total = [], 0
    for it in range(800):
        pv = tuple(rng.randint(0, 4) for _ in range(3))
        qv = tuple(rng.randint(0, 4) for _ in range(3))
        facs, mfacs = random_facs(rng, rng.randint(0, 4))
        poly = model_ch_value(pv, qv, mfacs)
        total += 1
        coeffs = poly.all_coeffs()
        if any(int(x) < 0 for x in coeffs):
            negcases.append({'p': pv, 'q': qv, 'facs': str(facs),
                             'coeffs': [int(x) for x in coeffs]})
            if len(negcases) >= 5:
                break
        if it % 200 == 0:
            print('adv', it, flush=True)
    report['adversarial'] = {'checked': total, 'negative_cases': len(negcases),
                             'examples': negcases}
    print('adversarial done', total, len(negcases), flush=True)

    for case in range(25):
        pv = tuple(rng.randint(0, 2) for _ in range(3))
        qv = tuple(rng.randint(0, 2) for _ in range(3))
        facs, mfacs = random_facs(rng, rng.randint(0, 1))
        ne = (sum(pv)+sum(qv)+1+sum(sum(m) for m in facs['stars'])
              + facs['b01']+facs['b12']+facs['b02'])
        if ne > 13:
            continue
        br = brute_ch(pv, qv, facs)
        if br[0] != 'OK':
            report['brute'].append({'skip': br[0], 'p': pv, 'q': qv})
            continue
        ch_brute = br[1]
        ch_model = model_ch_value(pv, qv, mfacs)
        residual = sp.expand(ch_brute.as_expr()-ch_model.as_expr())
        report['brute'].append({
            'p': pv, 'q': qv, 'edges': br[2], 'facs': str(facs),
            'residual': str(residual),
            'min_coeff': min(int(x) for x in ch_brute.all_coeffs()),
            'match': residual == 0})
        print('brute', case, residual == 0, flush=True)
    good = [x for x in report['brute'] if 'match' in x]
    report['brute_summary'] = {
        'cases': len(good),
        'all_match': all(x['match'] for x in good),
        'all_nonnegative': all(x['min_coeff'] >= 0 for x in good),
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'base_edge_verify.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(report, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != 'brute'},
                     ensure_ascii=False, indent=1))
    print('BRUTE_CASES', len(good), 'MATCH',
          report['brute_summary']['all_match'], 'NONNEG',
          report['brute_summary']['all_nonnegative'])


if __name__ == '__main__':
    main()
