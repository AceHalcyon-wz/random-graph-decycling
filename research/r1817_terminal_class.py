# -*- coding: utf-8 -*-
"""R1817: terminal classification of the added edge g (u,v,w = terminals of e,f).

R1773-A is an identity for every g:
    Delta(G) - Delta(G-g) = t*H2 + t^2*H1,
    H1 = u10*u01 - u00*uA,   H2 = u10*z01 + u01*z10 - u00*zA - uA*z00,
where u_X counts the g-addable forests of E0-g typed AFTER adding g, and z is
the split of E0-g.

Classification by g cap {u,v,w}:
  (0/1) g misses the terminals, or meets exactly one: H1 = Delta(G/g)  [R1774-A extension]
  (uw)  g = uw (terminal chord):
            every g-addable forest becomes E-type, hence
            uu = (u0,u0,u0,0)  =>  H1 = u0^2,  H2 = u0*(z10+z01-zA) >= 0.
  (uv/vw) g parallel to e (or f), multigraphs only: H1 = 0,
            H2 = uB*z10 - (uB+uD)*zA   (g=uv; symmetric for g=vw).

usage: python research/r1817_terminal_class.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def remove_idx(E, idxs):
    return [e for i, e in enumerate(E) if i not in idxs]


def Delta_z(n, E0, u, v, w):
    Z, nuv, nvw, sep = type_polys(n, E0, u, v, w)
    return sp.expand(nuv * nvw - Z * sep)


def contract_graph(n, E, ig, u, v, w):
    """contract E[ig]; returns (n, Enew, u',v',w') with indices resolved, loops dropped."""
    a, b = E[ig]
    if a > b:
        a, b = b, a
    mp = {i: (a if i == b else i) for i in range(n)}
    Enew = []
    for i, (p, q) in enumerate(E):
        if i == ig:
            continue
        p2, q2 = mp[p], mp[q]
        if p2 == q2:
            continue
        Enew.append((min(p2, q2), max(p2, q2)))
    return Enew, mp[u], mp[v], mp[w]


def nonneg(p):
    P = sp.Poly(sp.expand(p), t)
    return P.is_zero or all(c >= 0 for c in P.all_coeffs())


def analyze(name, n, E, ie, if_, u, v, w, verbose=True):
    e, f = E[ie], E[if_]
    idxE0 = [i for i in range(len(E)) if i not in (ie, if_)]
    E0 = [E[i] for i in idxE0]
    dG = Delta_z(n, E0, u, v, w)
    rows = []
    for pos, ig in enumerate(idxE0):
        g = E0[pos]
        F0 = remove_idx(E0, [pos])
        z, uu = type_polys(n, F0, u, v, w, extra=g)
        H1 = sp.expand(uu[1] * uu[2] - uu[0] * uu[3])
        H2 = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])
        dGm = Delta_z(n, F0, u, v, w)
        inc = sp.expand(dG - dGm - t * H2 - t ** 2 * H1) == 0
        cap = len(set(g) & {u, v, w})
        kind = 'miss' if cap == 0 else 'one' if cap == 1 else (
            'uw' if set(g) == {u, w} or set(g) == {u, w} else
            'uv' if set(g) == {u, v} else 'vw')
        rec = dict(g=list(g), kind=kind, cap=cap, inc=inc,
                   H1=str(sp.factor(H1)), H2=str(sp.factor(H2)),
                   H1nn=nonneg(H1), H2nn=nonneg(H2))
        if kind in ('miss', 'one'):
            Enew, u2, v2, w2 = contract_graph(n, E, ig, u, v, w)
            dC = Delta_z(n, Enew, u2, v2, w2)
            rec['H1_eq_Delta_contraction'] = sp.expand(H1 - dC) == 0
        elif kind == 'uw':
            rec['H1_eq_u0sq'] = sp.expand(H1 - uu[0] ** 2) == 0
            rec['H2_eq_u0_sum'] = sp.expand(H2 - uu[0] * (z[1] + z[2] - z[3])) == 0
        elif kind in ('uv', 'vw'):
            rec['H1_zero'] = sp.expand(H1) == 0
        rows.append(rec)
        if verbose:
            print('  g=%-7s kind=%-4s inc=%s H1=%s [%s] H2=%s [%s]' % (
                str(g), kind, inc, sp.factor(H1), rec['H1nn'], sp.factor(H2), rec['H2nn']))
            for k in ('H1_eq_Delta_contraction', 'H1_eq_u0sq', 'H2_eq_u0_sum', 'H1_zero'):
                if k in rec:
                    print('        %s = %s' % (k, rec[k]))
    return dict(name=name, Delta=str(sp.factor(dG)), Delta_nn=nonneg(dG), rows=rows)


def main():
    out = []
    K4 = [(0, 2), (0, 4), (0, 5), (2, 4), (2, 5), (4, 5)]
    C4 = [(0, 2), (0, 4), (4, 5), (5, 2)]
    DIA = [(0, 1), (1, 2), (0, 3), (2, 3)]

    # (1) diamond + K4 / C4 / edge, e=(0,1) [idx0], f=(1,2) [idx1]
    for nm, B in [('dia+K4', K4), ('dia+C4', C4), ('dia+edge', [(0, 2)])]:
        G = DIA + B
        print('=== %s ===' % nm)
        out.append(analyze(nm, 6, G, 0, 1, 0, 1, 2))

    # (2) multigraph: double edge uv (e at idx0, g at idx1), f=(v,w), plus a path u-x-w
    print('=== multi uv ===')
    G = [(0, 1), (0, 1), (1, 2), (0, 3), (3, 2)]
    out.append(analyze('multi_uv', 4, G, 0, 2, 0, 1, 2))
    print('=== multi vw ===')
    G = [(0, 1), (1, 2), (1, 2), (0, 3), (3, 2)]
    out.append(analyze('multi_vw', 4, G, 0, 1, 0, 1, 2))

    # (3) random simple battery
    import random
    rng = random.Random(2026)
    tally = dict(rows=0, inc_bad=0, ext_bad=0, uw_bad=0, uvH1_bad=0, H1neg=0, H2neg=0,
                 kinds={})
    for trial in range(40):
        n = rng.randint(5, 7)
        allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
        m = rng.randint(n, min(len(allp), 10))
        E = rng.sample(allp, m)
        # pick e=(u,v), f=(v,w) adjacent
        cand = []
        for i in range(m):
            a, b = E[i]
            for j in range(m):
                if j == i:
                    continue
                c, d = E[j]
                for (vv, uu2, ww) in ((b, a, d), (b, d, a), (a, b, d), (a, d, b)):
                    if vv in (c, d) and {vv} != {c, d}:
                        pass
                # orient: e=(u,v), f=(v,w) with v shared
                if b == c:
                    cand.append((i, j, a, b, d))
                if b == d:
                    cand.append((i, j, a, b, c))
                if a == c:
                    cand.append((i, j, b, a, d))
                if a == d:
                    cand.append((i, j, b, a, c))
        if not cand:
            continue
        ie, if_, u, v, w = rng.choice(cand)
        if len({u, v, w}) < 3:
            continue
        r = analyze('rnd%d' % trial, n, E, ie, if_, u, v, w, verbose=False)
        out.append(r)
        for rec in r['rows']:
            tally['rows'] += 1
            tally['kinds'][rec['kind']] = tally['kinds'].get(rec['kind'], 0) + 1
            if not rec['inc']:
                tally['inc_bad'] += 1
            if 'H1_eq_Delta_contraction' in rec and not rec['H1_eq_Delta_contraction']:
                tally['ext_bad'] += 1
            if 'H1_eq_u0sq' in rec and not (rec['H1_eq_u0sq'] and rec['H2_eq_u0_sum']):
                tally['uw_bad'] += 1
            if 'H1_zero' in rec and not rec['H1_zero']:
                tally['uvH1_bad'] += 1
            if not rec['H1nn']:
                tally['H1neg'] += 1
            if not rec['H2nn']:
                tally['H2neg'] += 1
    print('[random battery]', tally)
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1817_terminal_class.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(dict(tally=tally, cases=out),
                                                       indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
