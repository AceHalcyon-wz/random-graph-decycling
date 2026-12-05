# -*- coding: utf-8 -*-
"""R1765: adjacent-pair Delta on the cycle background (and the square boundary).

(A) E0 = C_n.  Every edge subset except the full one is a forest, hence
    z00 = (1+t)^n - t^n  and, for arc lengths x and n-x between u and v,
    z10 = (1+t)^n - t^x (1+t)^{n-x} - t^{n-x} (1+t)^x .
    For n = 5..10 and every distinct (u,v,w) with uv, vw not edges of C_n the
    exact Delta is computed by brute force and factored; the script checks the
    empirical form  Delta = t^p (1+t)^p S(t)^2  with S having nonneg coeffs.

(B) Square boundary.  On K4, K5, K3,3, W4, Petersen the script checks that
    Delta admits NO representation t^p (1+t)^p S^2 with S >= 0 coefficientwise
    (the irreducible factorisation is printed), while all coefficients of
    Delta stay nonnegative.

usage: python research/r1765_cycle_background.py [nmax]
"""
from __future__ import annotations
import io, itertools, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1764_tree_background import brute_delta  # noqa: E402

t = sp.symbols('t')


def to_sp(p):
    return sum(c * t ** i for i, c in enumerate(p))


def square_form(poly):
    """poly == t^p (1+t)^p S^2 with S having nonneg coeffs?  Return (p,S) or None."""
    P = sp.Poly(poly, t)
    if P.is_zero:
        return (0, sp.Integer(0))
    fac = sp.factor_list(poly)
    mt = m1 = 0
    S = sp.Integer(1)
    for f, m in fac[1]:
        if f == t:
            mt += m
            continue
        if f == t + 1:
            m1 += m
            continue
        if m % 2:
            return None
        co = sp.Poly(f, t).all_coeffs()
        if any(c < 0 for c in co):
            return None
        S *= f ** (m // 2)
    # need base = t^p (1+t)^p with p = mt, i.e. m1 >= mt and (m1-mt) even
    if m1 < mt or (m1 - mt) % 2:
        return None
    S *= (1 + t) ** ((m1 - mt) // 2)
    return (mt, sp.expand(S))


def delta_poly(n, E, e, f):
    at = A.atoms(n, E, e, f)
    PA = [0]; PB = [0]; PBp = [0]; PE = [0]; PD = [0]
    for kind, pp, qq, xx in at:
        if kind == 'I':
            PA = A.padd(PA, xx)
            PB = A.padd(PB, A.pshift(xx, 1, pp))
            PBp = A.padd(PBp, A.pshift(xx, 1, qq))
            PD = A.padd(PD, A.pshift(xx, 2, pp * qq))
        else:
            PE = A.padd(PE, xx)
            PD = A.padd(PD, A.pshift(xx, 1, pp))
    z00 = A.padd(PA, A.padd(PB, A.padd(PBp, A.padd(PE, PD))))
    z10 = A.padd(PA, A.padd(PBp, PE))
    z01 = A.padd(PA, A.padd(PB, PE))
    return to_sp(A.ptrim(A.psub(A.polymul(z10, z01), A.polymul(z00, PA))))


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    rep = dict(cycle=[], square_ok=0, square_bad=0, dense=[])
    # (A) cycle background
    for n in range(5, nmax + 1):
        E0 = [tuple(sorted((i, (i + 1) % n))) for i in range(n)]
        E0set = set(E0)
        seen = set()
        for (u, v, w) in itertools.permutations(range(n), 3):
            if tuple(sorted((u, v))) in E0set or tuple(sorted((v, w))) in E0set:
                continue
            dt = tuple(brute_delta(n, E0, u, v, w))
            if dt in seen:
                continue
            seen.add(dt)
            poly = to_sp(list(dt))
            sf = square_form(poly)
            ok = sf is not None
            rep['square_ok' if ok else 'square_bad'] += 1
            rep['cycle'].append(dict(n=n, uvw=[u, v, w], ok=ok,
                                     factored=str(sp.factor(poly)),
                                     p=(sf[0] if sf else None),
                                     S=(str(sf[1]) if sf else None)))
            print('  C%-2d (u,v,w)=%-10s %s  %s'
                  % (n, str((u, v, w)), 'OK ' if ok else 'NO ',
                     sp.factor(poly)), flush=True)
    print('[CYCLE] square-form %d/%d' % (rep['square_ok'], rep['square_ok'] + rep['square_bad']))
    # (B) dense boundary
    fams = [('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
            ('K5', 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
            ('K33', 6, [(i, j) for i in range(3) for j in range(3, 6)]),
            ('W4', 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (2, 3), (2, 4)]),
            ('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6),
                              (2, 7), (3, 8), (4, 9), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)])]
    for (tag, n, E) in fams:
        cnt = 0
        for e in range(len(E)):
            for f in range(e + 1, len(E)):
                if A.orient(E, e, f) is None:
                    continue
                poly = delta_poly(n, E, e, f)
                sf = square_form(poly)
                nonneg = all(c >= 0 for c in sp.Poly(poly, t).all_coeffs())
                rep['dense'].append(dict(tag=tag, e=e, f=f, factored=str(sp.factor(poly)),
                                         square=(sf is not None), coeff_nonneg=nonneg))
                cnt += 1
                if cnt >= 3:
                    break
            if cnt >= 3:
                break
        print('  %-8s sample: %s' % (tag, rep['dense'][-1]['factored']), flush=True)
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1765_cycle_background.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('[DENSE] square forms: %d/%d' % (sum(1 for d in rep['dense'] if d['square']), len(rep['dense'])))
    print('saved ->', p)


if __name__ == '__main__':
    main()
