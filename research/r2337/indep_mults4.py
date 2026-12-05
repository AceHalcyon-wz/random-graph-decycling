# -*- coding: utf-8 -*-
"""R2338 (probe): independent-multiplicity coefficient for |U|=4 on 5 stars.
Cases: path P5 and star K_{1,4}. Checkpoint JSON per case; long runtime."""
import json
import os
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
import A_sum_general as AG

CASES = {
    'path5': (5, [(0, 1), (1, 2), (2, 3), (3, 4)], (1, 1, 1, 1)),
    'star4': (5, [(0, 1), (0, 2), (0, 3), (0, 4)], (1, 1, 1, 1)),
    'T4': (5, [(0, 1), (0, 2), (1, 3), (2, 4)], (1, 1, 1, 1)),
}


def main():
    name = sys.argv[1]
    n, U, alpha = CASES[name]
    out = os.path.join(HERE, 'indep_mults4_%s.json' % name)
    t0 = time.time()
    MULTS = AG.build_mults(n, shared=False)
    val = AG.coefficient(alpha, U, n, MULTS)
    dt = time.time() - t0
    syms = []
    for v in range(n):
        syms += list(sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)))
    syms += [AG.tv]
    rep = {'n_vertices': n, 'U': U, 'alpha': alpha, 'seconds': dt}
    if val == 0:
        rep['zero'] = True
    else:
        cf = [int(x) for x in sp.Poly(val, *syms).coeffs()]
        rep.update({'n_terms': len(cf), 'min': min(cf),
                    'n_neg': sum(1 for x in cf if x < 0)})
        rep['poly'] = str(val)
    with open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(name, {k: v for k, v in rep.items() if k != 'poly'}, flush=True)


if __name__ == '__main__':
    main()
