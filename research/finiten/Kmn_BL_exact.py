import sympy as sp, sys, numpy as np
sys.path.insert(0, 'research/finiten')
from type_engine import five_types, contract_edge, polar5
from Kmn_BL_exact_core import build, coeffs_poly

t, n, s = sp.symbols('t n s', positive=True)


def direct_phi(m, nn, g_edge):
    H = [(a, b) for a in range(m) for b in range(m, m + nn)]
    g = H.index(g_edge)
    n2, e2, T = contract_edge(m + nn, H, g)
    a0, b0 = H[g]
    def img(v):
        if v == b0: v = a0
        return T[v]
    tu, tv, tw = img(0), img(1), img(2)
    def pad(p, L): return np.pad(p, (0, L - len(p)))
    v0 = five_types(m + nn, H, 0, 1, 2)
    v1 = five_types(n2, e2, tu, tv, tw)
    L = max([len(x) for x in v0 + v1])
    v0 = [pad(x, L) for x in v0]; v1 = [pad(x, L) for x in v1]
    return list(map(int, polar5(*v0, *v1)))


def main():
    for m in [5, 6]:
        base = 1 + m * t
        e = 2 * n - 2 * m + 3
        Phis = build(m)
        for x, Phi in enumerate(Phis):
            print('=== m=%d x=%d ===' % (m, x), flush=True)
            # symbolic extraction of the bracket Q from the exact factorisation
            fac = sp.factor(Phi)
            Qsym = None
            try:
                tmp = sp.powsimp(sp.expand(fac * base**(-e)), force=True)
                tmp = sp.expand(tmp)
                if not tmp.has(base) and sp.Poly(tmp, t) is not None:
                    Qsym = tmp
            except Exception as exc:
                print('   powsimp extraction failed:', type(exc).__name__, flush=True)
            if Qsym is not None:
                ok_poly = True
                try:
                    cs = [sp.expand(c) for c in sp.Poly(sp.expand(Qsym), t).all_coeffs()[::-1]]
                except sp.PolynomialError:
                    ok_poly = False; cs = []
                if ok_poly:
                    bad = []
                    for k, c in enumerate(cs):
                        sh = sp.Poly(sp.expand(c.subs(n, 1 + s)), s)
                        if any(cf < 0 for cf in sh.all_coeffs()):
                            bad.append(k)
                    print('   symbolic Q: polynomial in (n,t) with %d t-terms, deg %d, nonneg4n>=1: %s %s'
                          % (len(cs), len(cs) - 1, not bad, ('bad t-deg ' + str(bad[:5])) if bad else ''), flush=True)
            # per-n integer checks
            div_ok, nondiv_ok, nn_ok, engine_ok = [], [], [], []
            for n0 in range(1, 13):
                Pn = sp.Poly(sp.cancel(sp.expand(Phi.subs(n, n0))), t)
                e0 = 2 * n0 - 2 * m + 3
                if e0 >= 1:
                    q, r = sp.div(Pn, sp.Poly(base**e0, t))
                    div_ok.append((n0, r.is_zero))
                    if r.is_zero:
                        nn_ok.append((n0, all(c >= 0 for c in q.all_coeffs())))
                    else:
                        nn_ok.append((n0, False))
                    _, r2 = sp.div(q, sp.Poly(base, t))
                    nondiv_ok.append((n0, not r2.is_zero))
                else:
                    nn_ok.append((n0, all(c >= 0 for c in Pn.all_coeffs())))
            print('   lam-divisibility n=1..12:', all(v for _, v in div_ok),
                  '| quotient nonneg:', all(v for _, v in nn_ok),
                  '| exact exponent:', all(v for _, v in nondiv_ok), flush=True)
            # engine comparison
            for nv in (1, 2, 3):
                symc = coeffs_poly(Phi.subs(n, nv))
                symc = [int(c) for c in symc]
                eng = direct_phi(m, nv, (x, m))
                while len(eng) > 1 and eng[-1] == 0: eng.pop()
                while len(symc) > 1 and symc[-1] == 0: symc.pop()
                engine_ok.append(symc == eng)
                if symc != eng:
                    print('   MISMATCH n=%d\n     sym=%s\n     eng=%s' % (nv, symc[:14], eng[:14]), flush=True)
            print('   engine n=1,2,3:', engine_ok, flush=True)


if __name__ == '__main__':
    main()
