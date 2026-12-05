# -*- coding: utf-8 -*-
"""R2337: independent-multiplicity coefficient checks for |U|=3.
Cases: path3 (P_4), star K_{1,3}, triangle K_3 (cyclic U)."""
import json, os, sys, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
import A_sum_general as AG

OUT = os.path.join(HERE, 'indep_mults2.json')


def load():
    if os.path.exists(OUT):
        return json.load(open(OUT, encoding='utf-8'))
    return {}


def save(d):
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(d, f, ensure_ascii=False, indent=1)


def run(name, n, U, alpha, d):
    if name in d and 'n_terms' in d[name]:
        print('skip', name, flush=True)
        return
    t0 = time.time()
    MULTS = AG.build_mults(n, shared=False)
    val = AG.coefficient(alpha, U, n, MULTS)
    dt = time.time() - t0
    syms = []
    for v in range(n):
        syms += list(sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)))
    syms += [AG.tv]
    rep = {'n_vertices': n, 'U': list(U), 'alpha': list(alpha),
           'seconds': dt}
    if val == 0:
        rep['zero'] = True
    else:
        cf = [int(x) for x in sp.Poly(val, *syms).coeffs()]
        rep.update({'n_terms': len(cf), 'min': min(cf),
                    'n_neg': sum(1 for x in cf if x < 0)})
        rep['poly'] = str(val)
    d[name] = rep
    save(d)
    p = {k: v for k, v in rep.items() if k != 'poly'}
    print(name, json.dumps(p), flush=True)


def main():
    d = load()
    d.setdefault('sympy', sp.__version__)
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if which in ('all', 'tri'):
        run('triangle_alpha111', 3, [(0, 1), (1, 2), (0, 2)], (1, 1, 1), d)
    if which in ('all', 'star'):
        run('star3_alpha111', 4, [(0, 1), (0, 2), (0, 3)], (1, 1, 1), d)
    if which in ('all', 'path3'):
        run('path3_alpha111', 4, [(0, 1), (1, 2), (2, 3)], (1, 1, 1), d)
    save(d)


if __name__ == '__main__':
    main()
