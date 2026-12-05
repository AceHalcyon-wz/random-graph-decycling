# -*- coding: utf-8 -*-
"""R1763: anatomy of the second shell [t^{2n-5}] Delta_ef.

For E0 = G - e - f connected, with z00,z10,z01,zA the forest polynomials of E0
(types A,B,B',E,D as in R1749), the degree-(2n-5) part of
    Delta = z10 z01 - z00 zA
collects exactly four degree-compatible products:

    [t^{2n-5}] Delta = tau R_uv * (z01 at n-3) + tau R_vw * (z10 at n-3)
                       - tau * (zA at n-4) - (z00 at n-2) * A3root,

where A3root = [t^{n-3}] zA = tau (R_uv R_vw - TI^2) (R1751-A) and
tau, R_uv, R_vw, TI are the spanning-tree count and (transfer) impedances of E0.

The four unknown coefficients are UNWEIGHTED spanning-forest counts:
    z01 at n-3 = # 3-forests with v !~ w,
    z10 at n-3 = # 3-forests with u !~ v,
    zA  at n-4 = # 4-forests with u,v,w pairwise separated,
    z00 at n-2 = # 2-forests (all).

The script verifies the identity and tests two "term-by-term" sufficient
inequalities for the second shell:
    (S1)  z00 * A3root <= tau R_uv * (z01 at n-3)
    (S2)  z00 * A3root <= tau R_vw * (z10 at n-3) + tau * (zA at n-4)

usage: python research/r1763_second_shell.py
"""
from __future__ import annotations
import io, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402


def zpolys(n, E0, e, f):
    at = A.atoms(n, E0, e, f)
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
    return dict(A=PA, B=PB, Bp=PBp, E=PE, D=PD, z00=z00, z10=z10, z01=z01, zA=PA)


def get(p, k):
    return p[k] if 0 <= k < len(p) else 0


def laplacian_data(n, E0):
    """tau, R_uv, R_vw, TI from the Laplacian of E0 (must be connected)."""
    L = np.zeros((n, n))
    for (u, v) in E0:
        L[u, u] += 1; L[v, v] += 1
        L[u, v] -= 1; L[v, u] -= 1
    # tau = any cofactor
    tau = round(float(np.linalg.det(np.delete(np.delete(L, 0, 0), 0, 1))))
    Lp = np.linalg.pinv(L)

    def R(a, b):
        return float(Lp[a, a] + Lp[b, b] - 2 * Lp[a, b])

    return tau, Lp


def main():
    fams = []
    fams.append(('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]))
    fams.append(('K5', 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]))
    fams.append(('K33', 6, [(i, j) for i in range(3) for j in range(3, 6)]))
    fams.append(('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6),
                                  (2, 7), (3, 8), (4, 9), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]))
    fams.append(('W4', 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (2, 3), (2, 4)]))
    fams.append(('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
                 [(i, i ^ 4) for i in range(8)]))
    rep = dict(cases=[], id_ok=0, s1_bad=0, s2_bad=0, tot=0)
    for (tag, n, E) in fams:
        m = len(E)
        for e in range(m):
            for f in range(e + 1, m):
                o = A.orient(E, e, f)
                if o is None:
                    continue
                u, v, w, E2 = o
                E0 = [E2[i] for i in range(m) if i not in (e, f)]
                # connectivity of E0
                par = list(range(n))

                def find(a):
                    while par[a] != a:
                        par[a] = par[par[a]]
                        a = par[a]
                    return a

                for (a, b) in E0:
                    ra, rb = find(a), find(b)
                    if ra != rb:
                        par[ra] = rb
                if len({find(i) for i in range(n)}) > 1:
                    continue
                z = zpolys(n, E2, e, f)
                tau, Lp = laplacian_data(n, E0)

                def R(a, b):
                    return float(Lp[a, a] + Lp[b, b] - 2 * Lp[a, b])

                Ruv, Rvw = R(u, v), R(v, w)
                TI = float(Lp[u, v] - Lp[u, w] - Lp[v, v] + Lp[v, w])
                A3 = get(z['zA'], n - 3)
                A4 = get(z['zA'], n - 4)
                s01 = get(z['z01'], n - 3)
                s10 = get(z['z10'], n - 3)
                s00 = get(z['z00'], n - 2)
                # second shell of Delta
                Delta2 = 0
                for i in range(n + 1):
                    for j in range(n + 1):
                        if i + j == 2 * n - 5:
                            Delta2 += get(z['z10'], i) * get(z['z01'], j) \
                                      - get(z['z00'], i) * get(z['zA'], j)
                pred = tau * Ruv * s01 + tau * Rvw * s10 - tau * A4 - s00 * A3
                rep['tot'] += 1
                ok = abs(Delta2 - pred) < 1e-6 * max(1.0, abs(Delta2))
                rep['id_ok'] += ok
                s1 = s00 * A3 <= tau * Ruv * s01 + 1e-9 * max(1.0, abs(s00 * A3))
                s2 = s00 * A3 <= tau * Rvw * s10 + tau * A4 + 1e-9 * max(1.0, abs(s00 * A3))
                rep['s1_bad'] += (not s1)
                rep['s2_bad'] += (not s2)
                if len(rep['cases']) < 12:
                    rep['cases'].append(dict(tag=tag, n=n, e=e, f=f, tau=tau, Ruv=Ruv,
                                             Rvw=Rvw, TI2=TI * TI, A3=A3, A4=A4,
                                             s01=s01, s10=s10, s00=s00, Delta2=Delta2,
                                             pred=pred, s1=bool(s1), s2=bool(s2)))
        print('  %-8s n=%2d done' % (tag, n), flush=True)
    print('[SECOND SHELL] pairs=%d identity_ok=%d  S1_bad=%d  S2_bad=%d'
          % (rep['tot'], rep['id_ok'], rep['s1_bad'], rep['s2_bad']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1763_second_shell.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
