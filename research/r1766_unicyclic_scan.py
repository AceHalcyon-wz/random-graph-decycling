# -*- coding: utf-8 -*-
"""R1766: how far does the square form of Delta reach?  (unicyclic E0 scan)

R1764-A: E0 a tree  =>  Delta = t^p (1+t)^p S^2 with S >= 0 (proved).
R1765-A: E0 = C_n    =>  same form (34/34).
Here: random unicyclic E0 (tree + one extra edge) for n = 6..9, and the
smallest explicit counterexample (K4: E0 = triangle + pendant).

usage: python research/r1766_unicyclic_scan.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import square_form, delta_poly  # noqa: E402

t = sp.symbols('t')


def random_unicyclic(n, rng):
    T = [(rng.randrange(v), v) for v in range(1, n)]
    Tset = {tuple(sorted(e)) for e in T}
    cand = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in Tset]
    if not cand:
        return None
    return T + [rng.choice(cand)]


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 99
    rng = random.Random(seed)
    rep = dict(unicyclic_ok=0, unicyclic_bad=0, fails=[], k4=None)
    for _ in range(ntrials):
        n = rng.randint(6, 9)
        E0 = random_unicyclic(n, rng)
        if E0 is None:
            continue
        pairs = [(e, f) for e in range(len(E0)) for f in range(e + 1, len(E0))
                 if A.orient(E0, e, f) is not None]
        rng.shuffle(pairs)
        for (e, f) in pairs[:3]:
            dt = delta_poly(n, E0, e, f)
            sf = square_form(dt)
            if sf is not None:
                rep['unicyclic_ok'] += 1
            else:
                rep['unicyclic_bad'] += 1
                if len(rep['fails']) < 5:
                    rep['fails'].append(dict(n=n, E0=E0, e=e, f=f,
                                             factored=str(sp.factor(dt))))
    print('[UNICYCLIC] square-form ok=%d bad=%d'
          % (rep['unicyclic_ok'], rep['unicyclic_bad']))
    # K4 as the smallest counterexample: E0 = K4 minus an adjacent pair
    n = 4
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    e, f = 0, 1  # (0,1) and (0,2): adjacent
    dt = delta_poly(n, K4, e, f)
    E0 = [K4[i] for i in range(6) if i not in (e, f)]
    rep['k4'] = dict(E0=E0, factored=str(sp.factor(dt)), square=(square_form(dt) is not None),
                     coeff_nonneg=all(c >= 0 for c in sp.Poly(dt, t).all_coeffs()))
    print('[K4 counterexample] E0=%s  Delta=%s  square=%s'
          % (E0, sp.factor(dt), rep['k4']['square']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1766_unicyclic_scan.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
