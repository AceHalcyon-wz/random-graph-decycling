import sympy as sp, itertools, json, os, sys
sys.path.insert(0, 'research/finiten')
import vc3_BL_full_sym as F

t = F.t
S_LIST = F.S_LIST
CS = F.CS
LAM = F.LAM
ZS = F.ZS
I5 = sp.eye(5)
MSYM = {S: sp.Symbol('M_' + str(i)) for i, S in enumerate(S_LIST)}
INV = {S: sp.Symbol('J_' + str(i)) for i, S in enumerate(S_LIST)}


def cvec_formal(counts, fixed, contracted=None):
    B = I5 * 1
    for S in S_LIST:
        nS = counts[S]
        Fm = MSYM[S] * I5 + nS * MSYM[S] * INV[S] * ZS[S] + (nS*(nS-1)/2) * MSYM[S] * (INV[S] ** 2) * (ZS[S] ** 2)
        B = B * Fm
    if contracted is not None:
        B = B * INV[contracted]
    v = F.apply_fixed(fixed)
    w = [sum(v[i] * B[i, j] for i in range(5)) for j in range(5)]
    return [sp.expand(x) for x in w]


def phi_formal(x, S, uw):
    counts0 = {T: CS[T] for T in S_LIST}
    counts1 = dict(counts0)
    counts1[S] = counts1[S] - 1
    fixed0 = [(0, 2)] if uw else []
    fixed1 = fixed0 + [(x, s) for s in S if s != x]
    c0 = cvec_formal(counts0, fixed0)
    c1 = cvec_formal(counts1, fixed1, contracted=S)
    return sp.expand(2 * F.polar(c0, c1))


def core(x, S, uw):
    Phi = sp.expand(phi_formal(x, S, uw).subs({MSYM[T]: 1 for T in S_LIST}))
    Phi = Phi.subs({INV[T]: 1 / LAM[T] for T in S_LIST})
    Phi = sp.cancel(sp.expand(Phi))
    B = sp.cancel(sp.expand(Phi * sp.prod([LAM[T] ** (5 if T == S else 4) for T in S_LIST])))
    return B


if __name__ == '__main__':
    syms = [CS[T] for T in S_LIST] + [t]
    res = {}
    nbad = 0
    for x in range(3):
        for S in S_LIST:
            if x not in S:
                continue
            for uw in (False, True):
                key = 'x%d_S%s_uw%d' % (x, ''.join(map(str, S)), int(uw))
                B = core(x, S, uw)
                try:
                    P = sp.Poly(sp.expand(B), *syms)
                    neg = [m for m, c in zip(P.monoms(), P.coeffs()) if c < 0]
                    pod = True
                except sp.PolynomialError as exc:
                    neg = ['NONPOLY']; pod = False
                res[key] = {'poly': pod, 'nneg': len(neg)}
                if neg:
                    nbad += 1
                    print(key, 'poly=%s neg=%s' % (pod, neg[:3]), flush=True)
                else:
                    print(key, 'core nonneg, terms=%d' % len(P.monoms()), flush=True)
    print('cases 24 bad', nbad, flush=True)
    os.makedirs('decycling_results', exist_ok=True)
    with open('decycling_results/vc3_BL_formal.json', 'w') as f:
        json.dump(res, f, indent=1)
