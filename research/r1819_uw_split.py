# -*- coding: utf-8 -*-
"""R1819: does the terminal-chord case close outright?  Test u_E >= u_D.

For g = uw we proved  uu3=0, uu1=uu2=u_E, uu0 = u_E+u_D, hence
    H1 = u_E^2                        (manifest >= 0)
    H2 = u_E(z10+z01-zA) - u_D z_A .
If moreover u_E >= u_D (coefficientwise), then
    H2 >= u_E(z10+z01-2z_A) >= 0
because z10 >= z_A and z01 >= z_A.  This script tests u_E >= u_D and locates
counterexamples if any; same test u_B >= u_D for the g=uv case.

usage: python research/r1819_uw_split.py
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def remove_idx(E, idxs):
    return [e for i, e in enumerate(E) if i not in idxs]


def coeffvec(p, D=14):
    P = sp.Poly(sp.expand(p), t)
    return [P.coeff_monomial(t ** k) for k in range(D)] if not P.is_zero else [0] * D


def ge(p, q):
    return all(a >= b for a, b in zip(coeffvec(p), coeffvec(q)))


def nonneg(p):
    return all(c >= 0 for c in coeffvec(p))


def scan_graph(n, E, ie, if_, u, v, w, out):
    idxE0 = [i for i in range(len(E)) if i not in (ie, if_)]
    E0 = [E[i] for i in idxE0]
    for pos, ig in enumerate(idxE0):
        g = E0[pos]
        s = set(g)
        if s == {u, w}:
            kind = 'uw'
        elif s == {u, v}:
            kind = 'uv'
        elif s == {v, w}:
            kind = 'vw'
        else:
            continue
        F0 = remove_idx(E0, [pos])
        z, uu = type_polys(n, F0, u, v, w, extra=g)
        if kind == 'uw':
            uE, uD = uu[1], sp.expand(uu[0] - uu[1])
            H2 = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3])
            rec = dict(kind='uw', uE=str(uE), uD=str(uD),
                       uE_ge_uD=ge(uE, uD), H2nn=nonneg(H2),
                       H2_ge_wedge=ge(H2, sp.expand(uE * (z[1] + z[2] - 2 * z[3]))))
        elif kind == 'uv':
            uB, uD = uu[2], sp.expand(uu[0] - uu[2])
            H2 = sp.expand(uu[2] * z[1] - uu[0] * z[3])
            rec = dict(kind='uv', uB=str(uB), uD=str(uD),
                       uB_ge_uD=ge(uB, uD), H2nn=nonneg(H2), H2_ge_wedge=None)
        else:  # vw
            uB, uD = uu[1], sp.expand(uu[0] - uu[1])
            H2 = sp.expand(uu[1] * z[2] - uu[0] * z[3])
            rec = dict(kind='vw', uB=str(uB), uD=str(uD),
                       uB_ge_uD=ge(uB, uD), H2nn=nonneg(H2), H2_ge_wedge=None)
        rec['H2'] = str(sp.factor(H2))
        out.append(rec)


def main():
    rng = random.Random(11)
    out = []
    for trial in range(70):
        n = rng.randint(5, 8)
        allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
        m = rng.randint(n, min(len(allp), 13))
        E = rng.sample(allp, m)
        cand = []
        for i, (a, b) in enumerate(E):
            for j, (c, d) in enumerate(E):
                if j == i:
                    continue
                if b == c and len({a, b, d}) == 3:
                    cand.append((i, j, a, b, d))
                if b == d and len({a, b, c}) == 3:
                    cand.append((i, j, a, b, c))
                if a == c and len({b, a, d}) == 3:
                    cand.append((i, j, b, a, d))
                if a == d and len({b, a, c}) == 3:
                    cand.append((i, j, b, a, c))
        if not cand:
            continue
        ie, if_, u, v, w = rng.choice(cand)
        scan_graph(n, E, ie, if_, u, v, w, out)
    for trial in range(50):
        n = rng.randint(4, 6)
        E = [(0, 1), (1, 2), (0, 1), (1, 2)]
        for _ in range(rng.randint(0, 5)):
            a, b = rng.randrange(n), rng.randrange(n)
            if a != b:
                E.append((min(a, b), max(a, b)))
        scan_graph(n, E, 0, 1, 0, 1, 2, out)

    agg = {}
    for r in out:
        a = agg.setdefault(r['kind'], dict(n=0, split=0, H2nn=0, wedge=0, wedge_n=0))
        a['n'] += 1
        key = 'uE_ge_uD' if r['kind'] == 'uw' else 'uB_ge_uD'
        a['split'] += 1 if r[key] else 0
        a['H2nn'] += 1 if r['H2nn'] else 0
        if r['H2_ge_wedge'] is not None:
            a['wedge_n'] += 1
            a['wedge'] += 1 if r['H2_ge_wedge'] else 0
    print('[aggregate]', json.dumps(agg, indent=1))
    bad = [r for r in out if not r['H2nn']]
    print('[H2 negative]', len(bad))
    bads = [r for r in out if not (r['uE_ge_uD'] if r['kind'] == 'uw' else r['uB_ge_uD'])]
    print('[split failures]', len(bads))
    for r in bads[:6]:
        print('  ', r['kind'], 'H2=', r['H2'], ' uE/uB=', r.get('uE', r.get('uB')), ' uD=', r['uD'])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1819_uw_split.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(dict(agg=agg, rows=out), indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
