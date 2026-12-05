# -*- coding: utf-8 -*-
"""R2331: independent brute-force verification of the R2329-A(i) recurrence
    C_h(H) = C_h(H-g) + t^2 C_h(H/g) + t D_{h,g}
and of the factor-model formula for D_{h,g}, on explicit small multigraphs.

Engine: enumerate all 2^m edge subsets, DSU acyclicity, five terminal classes.
No factor convolution, no deletion-contraction identities are assumed.
"""
import json
import os
import random
import sympy as sp
from base_edge_verify import (t, star, add, build_F, factor_of_bundle,
                              forest_classes, tc_from_classes)


def make_H(pv, qv, rv, sv, facs, topology):
    """vertices 3,4,5,6 = non-terminal stars mu,nu,rho,sigma.
    topology 'shared': h=(3,4), g=(4,5);  'disjoint': h=(3,4), g=(5,6)."""
    edges = []
    for kind, key in enumerate(('b01', 'b12', 'b02')):
        for _ in range(facs[key]):
            edges.append(((0, 1), (1, 2), (0, 2))[kind])
    for j, (m0, m1, m2) in enumerate(facs['stars']):
        v = 7+j
        for _ in range(m0):
            edges.append((v, 0))
        for _ in range(m1):
            edges.append((v, 1))
        for _ in range(m2):
            edges.append((v, 2))
    for v, mults in zip((3, 4, 5, 6), (pv, qv, rv, sv)):
        for i, m in enumerate(mults):
            for _ in range(m):
                edges.append((v, i))
    edges.append((3, 4))
    if topology == 'shared':
        edges.append((4, 5))
    else:
        edges.append((5, 6))
    return edges


def contract(edges, e):
    u0, v0 = e
    lo, hi = min(u0, v0), max(u0, v0)
    out = []
    for u, v in edges:
        if (u, v) == e or (v, u) == e:
            continue
        u = lo if u == hi else u
        v = lo if v == hi else v
        if u != v:
            out.append((u, v))
    return out


def delete(edges, e):
    out = []
    for x in edges:
        if x == e or (x[1], x[0]) == e:
            continue
        out.append(x)
    return out


def tc(edges):
    return tc_from_classes(forest_classes(edges))


def ch(edges, h):
    """C_h = (T_c(H) - T_c(H-h) - t^2 T_c(H/h)) / t."""
    e0 = delete(edges, h)
    e1 = contract(edges, h)
    diff = sp.expand(tc(edges)-tc(e0)-t**2*tc(e1))
    assert sp.Poly(diff, t).coeff_monomial(1) == 0, 'not divisible by t'
    return sp.Poly(sp.expand(diff/t), t)


def D_model(pv, qv, rv, facs, topology):
    """factor-model expression for D_{h,g} (shared topology only here)."""
    mu, nu, ro = star(pv), star(qv), star(rv)
    mfacs = [factor_of_bundle(i, facs[k])
             for i, k in enumerate(('b01', 'b12', 'b02')) if facs[k]]
    for m in facs['stars']:
        mfacs.append(star(m))
    F = build_F(mfacs)

    def bd(fl):
        fam = F
        for fac in fl:
            fam = add(fam, fac)
        return fam

    def XYZ(fam):
        G0, a0, b0, c0, w0, s0 = fam
        return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)

    def pol(f0, f1):
        X0, Y0, Z0, n0 = XYZ(f0)
        X1, Y1, Z1, n1 = XYZ(f1)
        return sp.expand(X0*Y1+X1*Y0-n0*Z1-n1*Z0)

    if topology == 'shared':
        K1 = bd([mu, nu, ro])
        K2 = bd([star(tuple(pv[i]+qv[i]+rv[i] for i in range(3)))])
        L1 = bd([mu, star(tuple(qv[i]+rv[i] for i in range(3)))])
        L2 = bd([star(tuple(pv[i]+qv[i] for i in range(3))), ro])
        return sp.Poly(sp.expand(pol(K1, K2)+pol(L1, L2)), t)
    return None


def main():
    rng = random.Random(20261110)
    rep = {'sympy': sp.__version__, 'cases': []}
    for case in range(40):
        pv = tuple(rng.randint(0, 1) for _ in range(3))
        qv = tuple(rng.randint(0, 1) for _ in range(3))
        rv = tuple(rng.randint(0, 1) for _ in range(3))
        sv = tuple(rng.randint(0, 1) for _ in range(3))
        facs = {'b01': rng.randint(0, 1), 'b12': rng.randint(0, 1),
                'b02': rng.randint(0, 1), 'stars': []}
        topology = 'shared' if case % 2 == 0 else 'disjoint'
        # shared topology has only three non-terminal stars (3,4,5); vertex 6
        # must be absent, otherwise it is an extra free star in F.
        sv_use = sv if topology == 'disjoint' else (0, 0, 0)
        H = make_H(pv, qv, rv, sv_use, facs, topology)
        if len(H) > 13:
            continue
        h = (3, 4)
        g = (4, 5) if topology == 'shared' else (5, 6)
        chH = ch(H, h)
        chHg_del = ch(delete(H, g), h)
        chHg_con = ch(contract(H, g), h)
        Dval = sp.Poly(sp.expand(
            (chH.as_expr()-chHg_del.as_expr()-t**2*chHg_con.as_expr())/t), t)
        entry = {'case': case, 'topology': topology, 'edges': len(H),
                 'p': pv, 'q': qv, 'r': rv, 's': sv,
                 'C_h_min': min(int(x) for x in chH.all_coeffs()),
                 'D_min': min(int(x) for x in Dval.all_coeffs()),
                 'D_coeffs': [int(x) for x in Dval.all_coeffs()]}
        if topology == 'shared':
            dm = D_model(pv, qv, rv, facs, topology)
            entry['model_residual'] = str(sp.expand(
                Dval.as_expr()-dm.as_expr()))
        rep['cases'].append(entry)
        print('case', case, topology, 'Cmin', entry['C_h_min'],
              'Dmin', entry['D_min'],
              entry.get('model_residual', '-'), flush=True)
    good = [x for x in rep['cases'] if 'model_residual' in x]
    rep['summary'] = {
        'cases': len(rep['cases']),
        'all_C_h_nonnegative': all(x['C_h_min'] >= 0 for x in rep['cases']),
        'all_D_nonnegative': all(x['D_min'] >= 0 for x in rep['cases']),
        'shared_model_match': all(x['model_residual'] == '0' for x in good),
        'shared_cases': len(good),
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'D_hg_brute.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False))


if __name__ == '__main__':
    main()
