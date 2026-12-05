import sys, itertools
sys.path.insert(0, 'research/finiten')
import sympy as sp
import vc3_BL_formal as V
import vc3_BL_full_sym as F

t = V.t
CS = V.CS
S_LIST = V.S_LIST
LAM = V.LAM
lp = 1 + 2 * t
lq = 1 + 3 * t


def phi_case(counts, uw):
    fixed = [(0, 2)] if uw else []
    c0 = V.cvec_formal(counts, fixed)
    counts1 = dict(counts)
    counts1[(0, 1, 2)] = counts[(0, 1, 2)] - 1
    c1 = V.cvec_formal(counts1, fixed + [(1, 0), (1, 2)], contracted=(0, 1, 2))
    return sp.expand(2 * F.polar(c0, c1))


def run(mode_a, mode_b, mode_c, mode_d, uw):
    sa, sb, sc, sd = sp.symbols('sa sb sc sd', nonnegative=True)
    def val(mode, sym):
        if mode == 0: return sp.Integer(0)
        if mode == 1: return sp.Integer(1)
        return sym + 2
    counts = {T: sp.Integer(0) for T in S_LIST}
    counts[(0, 1)] = val(mode_a, sa)
    counts[(1, 2)] = val(mode_b, sb)
    counts[(0, 2)] = val(mode_c, sc)
    counts[(0, 1, 2)] = val(mode_d, sd)
    Phi = phi_case(counts, uw)
    Pf = sp.expand(Phi.subs({V.MSYM[T]: 1 for T in S_LIST}))
    Pf = Pf.subs({V.INV[T]: 1 / LAM[T] for T in S_LIST})
    # per-type clearing: symbolic coords (shifted by 2) need lambda^4, fixed coords with count 1 need lambda^2
    def k_of(mode):
        return 4 if mode == 2 else (2 if mode == 1 else 0)
    Kp = k_of(mode_a) + k_of(mode_b) + k_of(mode_c)
    Kq = k_of(mode_d)
    B = sp.cancel(sp.expand(Pf * lp**Kp * lq**Kq))
    syms = [s for s, m in ((sa, mode_a), (sb, mode_b), (sc, mode_c), (sd, mode_d)) if m == 2] + [t]
    P = sp.Poly(sp.expand(B), *syms)
    neg = [m for m, co in zip(P.monoms(), P.coeffs()) if co < 0]
    return len(P.monoms()), len(neg)


if __name__ == '__main__':
    total = 0
    bad = 0
    for mode_a in (0, 1, 2):
        for mode_b in (0, 1, 2):
            for mode_c in (0, 1, 2):
                if mode_a == 0 and mode_b == 0:
                    continue  # a=b=0 is the (c,d) slice, R1921-A
                for mode_d in (1, 2):
                    for uw in (False, True):
                        try:
                            terms, nneg = run(mode_a, mode_b, mode_c, mode_d, uw)
                        except Exception as e:
                            print('FAIL', (mode_a, mode_b, mode_c, mode_d, uw), type(e).__name__, flush=True)
                            bad += 1
                            continue
                        total += 1
                        tag = 'OK' if nneg == 0 else 'NEG'
                        print((mode_a, mode_b, mode_c, mode_d, uw), tag, 'terms', terms, 'neg', nneg, flush=True)
                        if nneg: bad += 1
    print('cases', total, 'bad', bad, flush=True)
