# -*- coding: utf-8 -*-
"""R1818: the terminal-chord case g = uw (and the multigraph cases g = uv/vw).

Facts to gate
-------------
(A) g = uw (chord between the two terminals): every g-addable forest of E0-g has
    post-type E or D, so
        uu3 = 0,  uu1 = uu2 = u_E,  uu0 = u_E + u_D,
        H1 = u_E^2  >= 0   (coefficientwise),
        H2 = u_E (z10+z01) - (u_E+u_D) z_A .
    u_E^2 >= 0 is manifest; the sign of H2 is the remaining question.
(B) g = uv or g = vw (parallel to e/f, multigraphs only):
        uu1 = 0, uu3 = 0, H1 = 0,
        H2 = u_B z10 - (u_B+u_D) z_A   (g=uv),
    symmetrically H2 = u_B' z01 - (u_B'+u_D) z_A for g=vw.
(C) sign search for H2 in both cases over random simple graphs and multigraphs.

usage: python research/r1818_terminal_uw.py
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def remove_idx(E, idxs):
    return [e for i, e in enumerate(E) if i not in idxs]


def Delta_z(n, E0, u, v, w):
    Z, nuv, nvw, sep = type_polys(n, E0, u, v, w)
    return sp.expand(nuv * nvw - Z * sep)


def nonneg(p):
    P = sp.Poly(sp.expand(p), t)
    return P.is_zero or all(c >= 0 for c in P.all_coeffs())


def kind_of(g, u, v, w):
    s = set(g)
    if s == {u, w}:
        return 'uw'
    if s == {u, v}:
        return 'uv'
    if s == {v, w}:
        return 'vw'
    return 'other'


def scan(name, n, E, ie, if_, u, v, w, rows):
    idxE0 = [i for i in range(len(E)) if i not in (ie, if_)]
    E0 = [E[i] for i in idxE0]
    dG = Delta_z(n, E0, u, v, w)
    for pos, ig in enumerate(idxE0):
        g = E0[pos]
        k = kind_of(g, u, v, w)
        if k == 'other':
            continue
        F0 = remove_idx(E0, [pos])
        z, uu = type_polys(n, F0, u, v, w, extra=g)
        H1 = sp.expand(uu[1] * uu[2] - uu[0] * uu[3])
        H2 = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])
        rec = dict(name=name, g=list(g), kind=k, uu0=str(uu[0]),
                   uu1_eq_uu2=(sp.expand(uu[1] - uu[2]) == 0),
                   uu3_zero=(sp.expand(uu[3]) == 0),
                   H1=str(sp.factor(H1)), H2=str(sp.factor(H2)),
                   H1nn=nonneg(H1), H2nn=nonneg(H2),
                   H2_eq_norm=(sp.expand(H2 - (uu[1] * (z[1] + z[2]) - uu[0] * z[3])) == 0))
        rows.append(rec)


def main():
    rows = []
    rng = random.Random(7)
    # ---- simple graphs (uw case) ----
    for trial in range(60):
        n = rng.randint(5, 8)
        allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
        m = rng.randint(n, min(len(allp), 13))
        E = rng.sample(allp, m)
        Es = set(E)
        cand = []
        for i, (a, b) in enumerate(E):
            for j, (c, d) in enumerate(E):
                if j == i:
                    continue
                for (u, v, w) in ((a, b, d), (a, b, c), (b, a, d), (b, a, c)):
                    pass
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
        scan('s%d' % trial, n, E, ie, if_, u, v, w, rows)

    # ---- multigraphs (uv/vw case) ----
    for trial in range(40):
        n = rng.randint(4, 6)
        E = [(0, 1), (1, 2), (0, 1), (1, 2)]      # guarantee parallel copies of e and f
        for _ in range(rng.randint(0, 4)):
            a = rng.randrange(n)
            b = rng.randrange(n)
            if a != b:
                E.append((min(a, b), max(a, b)))
        scan('m%d' % trial, n, E, 0, 1, 0, 1, 2, rows)

    # ---- aggregate ----
    agg = {}
    for r in rows:
        k = r['kind']
        a = agg.setdefault(k, dict(n=0, uu1_2=0, uu3z=0, H1nn=0, H2nn=0, norm=0))
        a['n'] += 1
        a['uu1_2'] += 1 if r['uu1_eq_uu2'] else 0
        a['uu3z'] += 1 if r['uu3_zero'] else 0
        a['H1nn'] += 1 if r['H1nn'] else 0
        a['H2nn'] += 1 if r['H2nn'] else 0
        a['norm'] += 1 if r['H2_eq_norm'] else 0
    print('[aggregate]', json.dumps(agg, indent=1))
    bad = [r for r in rows if not r['H2nn']]
    print('[negative H2] count =', len(bad))
    for r in bad[:8]:
        print('  ', r['name'], r['g'], r['kind'], r['H2'])
    bad2 = [r for r in rows if not (r['uu1_eq_uu2'] and r['uu3_zero'] and r['H1nn'] and r['H2_eq_norm'])]
    print('[structural failures] count =', len(bad2))
    for r in bad2[:6]:
        print('  ', r['name'], r['g'], r['kind'], r['uu1_eq_uu2'], r['uu3_zero'], r['H1nn'],
              r['H2_eq_norm'])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1818_terminal_uw.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(dict(agg=agg, neg=len(bad), rows=rows),
                                                       indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
