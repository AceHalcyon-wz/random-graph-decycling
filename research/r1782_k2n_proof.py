# -*- coding: utf-8 -*-
"""R1782: PROOF of the K_{2,n} closed form for (H2) by column transfer.

K_{2,n} with sides {s,t} and T, e=sa, f=sb (a,b in T), g=tc (c in T\\{a,b}).
E0' = {ta,tb} + {s-c} + columns {s-c_i, t-c_i : i>=2}, m = n-3 columns.

Column lemma: acyclic subsets of the core = at most one column "both";
    Y1 = (1+2t)^m            (s≁t)
    X1 = m t^2 (1+2t)^{m-1}  (s~t)
Pre-side types (E0'):
    Z=(1+t)^3 (X1+Y1), D=t^2(1+t)X1, E=t^2(1+t)Y1, B=B'=t(1+t)X1.
H'-side (contract g, c carries only the s-edge, addable excludes s-c & s~t):
    Zh=(1+t)^2 (X1+(1+t)Y1), Dh=t^2(X1+tY1), Eh=t^2 Y1,
    Bh=B'h=t(X1+tY1), Ah=Zh-Dh-Eh-2Bh.
Claim: (H2) = 2 t^2 (1+t)^3 (1+2t)^{2m}, i.e. independent of X1.

usage: python research/r1782_k2n_proof.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

t, m, s0 = sp.symbols('t m s0')


def transfer_identity(form='bilinear'):
    X1 = m * t ** 2 * s0 / (1 + 2 * t)
    Y1 = s0
    Zh = (1 + t) ** 2 * (X1 + (1 + t) * Y1)
    Dh = t ** 2 * (X1 + t * Y1)
    Eh = t ** 2 * Y1
    Bh = t * (X1 + t * Y1)
    Ah = sp.expand(Zh - Dh - Eh - 2 * Bh)
    Zp = (1 + t) ** 3 * (X1 + Y1)
    Dp = t ** 2 * X1 * (1 + t)
    Ep = t ** 2 * Y1 * (1 + t)
    Bp = t * X1 * (1 + t)
    Ap = sp.expand(Zp - Dp - Ep - 2 * Bp)
    if form == 'bilinear':
        H2 = sp.expand(Ap * (Eh - Dh) + Ah * (Ep - Dp) + Bp * (Bh + Eh)
                       + Bh * (Bp + Ep) + Bp * Eh + Bh * Ep + 2 * Ep * Eh)
    else:
        # kernel six-term form: c_A z_E + c_B(z_B'+z_E) + c_B'(z_B+z_E)
        #                       + c_E(z_A+z_B+z_B'+2z_E) - c_A z_D - c_D z_A
        H2 = sp.expand(Ah * Ep + Bh * (Bp + Ep) + Bh * (Bp + Ep)
                       + Eh * (Ap + Bp + Bp + 2 * Ep) - Ah * Dp - Dh * Ap)
    target = 2 * t ** 2 * (1 + t) ** 3 * s0 ** 2
    return sp.factor(sp.simplify(H2 - target))


def brute_check(nmax=6):
    import r1749_vertex_atoms as Ao
    from r1773_increment import type_polys
    from r1779_refined_h2 import forest_scan
    out = []
    for n in range(3, nmax + 1):
        N = n + 2
        E = [(0, 2 + i) for i in range(n)] + [(1, 2 + i) for i in range(n)]
        E = [tuple(sorted(x)) for x in E]
        u, v, w, _ = Ao.orient(E, 0, 1)
        e, f = E[0], E[1]
        ok = 0
        bad = 0
        for k in range(2, len(E)):
            if E[k][0] in (u, v, w) or E[k][1] in (u, v, w):
                continue
            g = E[k]
            E0 = [E[i] for i in range(len(E)) if i not in (0, 1, k)]
            z, uu = type_polys(N, E0, u, v, w, extra=g)
            H2 = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])
            pred = 2 * t ** 2 * (1 + t) ** 3 * (2 * t + 1) ** (2 * (n - 3))
            if sp.expand(H2 - pred) == 0:
                ok += 1
            else:
                bad += 1
        out.append(dict(n=n, ng=ok + bad, ok=ok, bad=bad))
    return out


def main():
    d1 = transfer_identity('bilinear')
    d2 = transfer_identity('kernel')
    print('[transfer] bilinear residual =', d1)
    print('[transfer] kernel   residual =', d2)
    br = brute_check(6)
    print('[brute] ', br)
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1782_k2n_proof.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(
        dict(transfer_bilinear=str(d1), transfer_kernel=str(d2), brute=br), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
