# -*- coding: utf-8 -*-
"""R2337: symbolic [x^alpha] T_c on pure-star graphs with INDEPENDENT
multiplicities at every non-terminal vertex (the open case flagged in
R2331-A(xii)/(xiv)). Reuses the R2331 convolution machinery verbatim.
Checks coefficient-wise positivity in (m-variables, t)."""
import json, os, sys, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
import A_sum_general as AG


def run(name, n, U, alpha):
    t0 = time.time()
    MULTS = AG.build_mults(n, shared=False)
    val = AG.coefficient(alpha, U, n, MULTS)
    dt = time.time() - t0
    tsyms = []
    for v in range(n):
        tsyms += list(sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)))
    syms = tsyms + [AG.tv]
    rep = {'n_vertices': n, 'U': U, 'alpha': alpha, 'seconds': dt}
    if val == 0:
        rep['zero'] = True
    else:
        py = sp.Poly(val, *syms)
        cf = [int(x) for x in py.coeffs()]
        rep.update({'n_terms': len(cf), 'min': min(cf),
                    'n_neg': sum(1 for x in cf if x < 0),
                    'n_pos': sum(1 for x in cf if x > 0),
                    'poly': str(val)})
    print(name, json.dumps({k: v for k, v in rep.items() if k != 'poly'}),
          flush=True)
    return rep


def main():
    out = {'sympy': sp.__version__}
    out['path1_alpha1'] = run('path1_alpha1', 2, [(0, 1)], (1,))
    out['path2_alpha11'] = run('path2_alpha11', 3, [(0, 1), (1, 2)], (1, 1))
    fn = os.path.join(HERE, 'indep_mults.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
