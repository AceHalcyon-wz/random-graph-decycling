# -*- coding: utf-8 -*-
"""R1776: H2 as two cross-Delta terms, and the split test.

With H' = (E0+g)/g and the cross form
    Delta_cross(M1,M2) = z10(M1) z01(M2) - z00(M1) zA(M2),
one has   (H2) = Delta_cross(H',G) + Delta_cross^{f,e}(H',G),
where the second term swaps u <-> w.  The script tests each half and the sum.

usage: python research/r1776_h2_split.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def nonneg(p, D=40):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 61
    rng = random.Random(seed)
    rep = dict(total=0, mixed_ok=0, mixed_bad=0, swapped_ok=0, swapped_bad=0,
               h2_ok=0, h2_bad=0, fails=[])
    for _ in range(ntrials):
        n = rng.randint(5, 7)
        E = A.random_graph(n, rng.randint(n, 2 * n), rng)
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            continue
        e, f = rng.choice(pairs)
        o = A.orient(E, e, f)
        if o is None:
            continue
        u, v, w, _ = o
        cand = [i for i in range(len(E)) if i not in (e, f)
                and E[i][0] not in (u, v, w) and E[i][1] not in (u, v, w)]
        if not cand:
            continue
        gi = rng.choice(cand)
        g = E[gi]
        E0del = [E[i] for i in range(len(E)) if i not in (e, f, gi)]
        z, uu = type_polys(n, E0del, u, v, w, extra=g)
        z00, z10, z01, zA = z
        u00, u10, u01, uA = uu
        rep['total'] += 1
        d_mixed = sp.expand(u10 * z01 - u00 * zA)
        d_sw = sp.expand(u01 * z10 - uA * z00)
        H2 = sp.expand(d_mixed + d_sw)
        rep['mixed_ok' if nonneg(d_mixed) else 'mixed_bad'] += 1
        rep['swapped_ok' if nonneg(d_sw) else 'swapped_bad'] += 1
        rep['h2_ok' if nonneg(H2) else 'h2_bad'] += 1
        if not nonneg(d_mixed) and len(rep['fails']) < 3:
            rep['fails'].append(dict(n=n, e=E[e], f=E[f], g=g))
    print('[H2 SPLIT] pairs=%d | cross(H\",G)>=0: %d/%d | swapped: %d/%d | H2: %d/%d'
          % (rep['total'], rep['mixed_ok'], rep['total'], rep['swapped_ok'],
             rep['total'], rep['h2_ok'], rep['total']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1776_h2_split.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
