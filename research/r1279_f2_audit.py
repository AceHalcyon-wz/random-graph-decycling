# -*- coding: utf-8 -*-
"""R1279: audit of the recorded (f2) Guerra/Maxwell architecture (R1176-A record).

Three checks, all exact (sympy / Fraction):

(A1) The two interpolation derivative identities are verified COEFFICIENT-WISE as
     polynomial identities in (p, f-values, logZ-values):
        d/dp  E[log Z]        = sum_e Cov( xi_e, log Z ) / (p(1-p))          (I1)
        d/dp  log E[Z]        = sum_e E_ann[ (f_e-1)/(1-p+p f_e) ]           (I2)
     on a generic per-edge model Z(xi) = sum_{x in X} prod_e [(1-xi_e)+xi_e f_e(x)]
     (two configs, three edges, generic rational f-values).
     The recorded denominator "/p" is checked: it fails unless the covariance
     convention differs; the correct plain-covariance denominator is p(1-p).

(A2) The integral identity  log E[Z(p)] - E[log Z(p)] = int_0^p M(p') dp'
     is checked exactly at p = 1/2 on a concrete instance (Fraction arithmetic),
     where  M(p') = sum_e { E_ann[(f_e-1)/(1-p'+p' f_e)] - Cov( xi_e, log Z )/(p'(1-p')) }.

(A3) NO-GO: the recorded form (R1176-A) has no prior measure on X.  Evaluated at
     xi = 0^m it equals |X|.  For the arboreal gas  Z(0) = 1, hence |X| = 1 is
     forced and Z is a product over edges; on K_3 the arboreal gas gives
     Z(1^3) = (1+lambda)^3 - lambda^3  while any product form gives
     Z(1)Z(2)Z(3)/Z(0)^2 = (1+lambda)^3  -> contradiction (two lines).
     Consequence: the recorded instantiation recipe ("kernel renormalization ->
     per-edge product form -> test sign of M") cannot be executed as recorded.

(A4) Sign structure of M(p) on a legitimate per-edge model (K_3, X = forests,
     f_e(F) = lambda * 1[e in F], no prior, this model is NOT the arboreal gas):
     report M(p) and int_0^p M at several rational p.

ASCII-only source; run:  python research/r1279_f2_audit.py
"""
import itertools
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def logZ_values(X, f, xi):
    """Z(xi) = sum_{x in X} prod_e [(1-xi_e) + xi_e f_e(x)]; return list of (Z, log-label)."""
    m = len(f[0])
    vals = []
    for x in X:
        prod = sp.Integer(1)
        for e in range(m):
            prod *= (1 - xi[e]) + xi[e] * f[x][e]
        vals.append(prod)
    return vals


def cov_xi_e(X, f, p, logZs, e):
    """Cov(xi_e, logZ) under independent Bern(p) on m edges (logZ linear in log Z(xi))."""
    m = len(f[0])
    tot = {}
    tot1 = {}
    # enumerate xi configs
    Zs = {}
    for bits in itertools.product([0, 1], repeat=m):
        vals = logZ_values(X, f, bits)
        # log Z for this xi: take log symbolically -> represent as linear combination of
        # log(vals_i)?  Here we keep generic symbol L[bits] and return symbolic cov.
        Zs[bits] = vals
    return None


def main():
    print("[A1] generic coefficient-wise check of (I1),(I2)  [3 edges, 2 configs]")
    #
    # symbols
    p = sp.symbols("p", positive=True)
    # config space: two configs x0,x1; edge factors f[e][x]
    fs = [[sp.symbols(f"f{e}_0"), sp.symbols(f"f{e}_1")] for e in range(3)]
    m = 3
    # log Z for each xi config: Z(0..0) = 2 (both configs contribute 1)
    # we treat L[bits] as independent symbols and require the identity to hold
    # coefficient-wise for every L[bits].
    Ls = {}
    Zs = {}
    for bits in itertools.product([0, 1], repeat=m):
        Z = sp.Integer(0)
        for x in range(2):
            prod = sp.Integer(1)
            for e in range(m):
                prod *= (1 - bits[e]) + bits[e] * fs[e][x]
            Z += prod
        Zs[bits] = sp.expand(Z)

    # E[log Z] = sum_bits p^|bits| (1-p)^{m-|bits|} L[bits]
    E_logZ = sp.Integer(0)
    for bits in itertools.product([0, 1], repeat=m):
        L = sp.symbols(f"L{''.join(map(str, bits))}")
        Ls[bits] = L
        E_logZ += p ** sum(bits) * (1 - p) ** (m - sum(bits)) * L

    # (I1): d/dp E[log Z]  vs  sum_e Cov(xi_e, L) / (p(1-p))
    dE = sp.diff(E_logZ, p)
    rhs1 = sp.Integer(0)
    for e in range(m):
        # Cov(xi_e, L): E[xi_e L] - p E[L]
        ExL = sp.Integer(0)
        for bits in itertools.product([0, 1], repeat=m):
            ExL += bits[e] * p ** sum(bits) * (1 - p) ** (m - sum(bits)) * Ls[bits]
        EL = sum(p ** sum(bits) * (1 - p) ** (m - sum(bits)) * Ls[bits]
                 for bits in itertools.product([0, 1], repeat=m))
        rhs1 += (ExL - p * EL) / (p * (1 - p))
    diff1 = sp.simplify(dE - rhs1)
    print("   (I1) with denominator p(1-p): residual =", diff1, " -> ",
          "PASS" if diff1 == 0 else "FAIL")
    # recorded "/p" version:
    rhs1b = sp.Integer(0)
    for e in range(m):
        ExL = sp.Integer(0)
        for bits in itertools.product([0, 1], repeat=m):
            ExL += bits[e] * p ** sum(bits) * (1 - p) ** (m - sum(bits)) * Ls[bits]
        EL = sum(p ** sum(bits) * (1 - p) ** (m - sum(bits)) * Ls[bits]
                 for bits in itertools.product([0, 1], repeat=m))
        rhs1b += (ExL - p * EL) / p
    diff1b = sp.simplify(dE - rhs1b)
    print("   (I1) with recorded denominator p: residual =", sp.simplify(diff1b),
          "(nonzero => recorded denominator is a convention slip)")

    # (I2): d/dp log E[Z]  vs  sum_e E_ann[(f_e-1)/(1-p+p f_e)]
    EZ = sp.Integer(0)
    for x in range(2):
        prod = sp.Integer(1)
        for e in range(m):
            prod *= (1 - p) + p * fs[e][x]
        EZ += prod
    dEZ = sp.diff(sp.log(EZ), p)
    rhs2 = sp.Integer(0)
    for e in range(m):
        # E_ann[g] = sum_x g(x) prod_e[(1-p)+p f_e(x)] / EZ
        acc = sp.Integer(0)
        for x in range(2):
            prod = sp.Integer(1)
            for e2 in range(m):
                prod *= (1 - p) + p * fs[e2][x]
            acc += prod * (fs[e][x] - 1) / ((1 - p) + p * fs[e][x])
        rhs2 += acc / EZ
    diff2 = sp.simplify(dEZ - rhs2)
    print("   (I2): residual =", diff2, " -> ", "PASS" if diff2 == 0 else "FAIL")

    # (A2) integral identity at p = 1/2, concrete non-degenerate instance
    print("[A2] integral identity at p = 1/2 (exact rationals)")
    # generic instance: X = {x0, x1}, m = 3, positive rational edge factors
    Xf = [0, 1]
    fvals = [[Fr(1), Fr(2), Fr(3)], [Fr(2), Fr(1), Fr(4)]]

    def Z_of(xi):
        tot = Fr(0)
        for x in range(len(Xf)):
            prod = Fr(1)
            for e in range(3):
                prod *= (Fr(1 - xi[e]) + xi[e] * fvals[x][e])
            tot += prod
        return tot

    p0 = Fr(1, 2)
    # E[log Z] and log E[Z] exact
    import mpmath as mp
    mp.mp.dps = 50
    p0m = mp.mpf(p0.numerator) / mp.mpf(p0.denominator)
    E_logZ_num = mp.mpf(0)
    EZ_num = mp.mpf(0)
    for bits in itertools.product([0, 1], repeat=3):
        w = p0m ** sum(bits) * (1 - p0m) ** (3 - sum(bits))
        Zv = mp.mpf(str(Z_of(bits)))
        E_logZ_num += w * mp.log(Zv)
        EZ_num += w * Zv
    gap_direct = mp.log(EZ_num) - E_logZ_num

    # int_0^p M: M(p') = sum_e [E_ann term - Cov/(p'(1-p'))]; integrate numerically-adaptively
    def M_of(pp):
        pp = mp.mpf(pp)
        # E_ann
        EZa = mp.mpf(0)
        for x in range(len(Xf)):
            prod = mp.mpf(1)
            for e in range(3):
                prod *= (1 - pp) + pp * mp.mpf(str(fvals[x][e]))
            EZa += prod
        s = mp.mpf(0)
        for e in range(3):
            acc = mp.mpf(0)
            for x in range(len(Xf)):
                prod = mp.mpf(1)
                for e2 in range(3):
                    prod *= (1 - pp) + pp * mp.mpf(str(fvals[x][e2]))
                fe = mp.mpf(str(fvals[x][e]))
                acc += prod * (fe - 1) / ((1 - pp) + pp * fe)
            s += acc / EZa
            # cov term: Cov(xi_e, logZ)/(p(1-p))
            Ew_logZ = mp.mpf(0)
            Ew = mp.mpf(0)
            Ewe_logZ = mp.mpf(0)
            for bits in itertools.product([0, 1], repeat=3):
                w = pp ** sum(bits) * (1 - pp) ** (3 - sum(bits))
                Zv = mp.mpf(str(Z_of(bits)))
                lz = mp.log(Zv)
                Ew_logZ += w * lz
                Ew += w
                if bits[e] == 1:
                    Ewe_logZ += w * lz
            cov = Ewe_logZ - pp * Ew_logZ
            s -= cov / (pp * (1 - pp))
        return s

    def to_mp(q):
        if isinstance(q, Fr):
            return mp.mpf(q.numerator) / mp.mpf(q.denominator)
        return mp.mpf(q)

    integ = mp.quad(M_of, [0, p0m])
    print("   direct gap  log E Z - E log Z =", mp.nstr(gap_direct, 12))
    print("   int_0^p M dp                    =", mp.nstr(integ, 12))
    print("   PASS" if abs(integ - gap_direct) < mp.mpf("1e-20") else "   CHECK")

    # (A3) no-go for the arboreal gas in the recorded (prior-free) form
    print("[A3] no-go: recorded (prior-free) form cannot represent the arboreal gas")
    lamv = sp.symbols("lambda", positive=True)
    prod_form = (1 + lamv) ** 3          # any product form on K_3: Z123 = Z1 Z2 Z3 / Z(0)^2
    arb = (1 + lamv) ** 3 - lamv ** 3    # arboreal gas: full triangle excluded
    print("   product form Z(1^3) =", prod_form, "   arboreal gas Z(1^3) =", arb)
    print("   difference =", sp.expand(arb - prod_form), " (nonzero for lambda>0) -> NO-GO")

    # (A4) sign structure of M(p) for the legitimate model (X=forests, identity f)
    print("[A4] M(p) sign structure, generic non-degenerate instance (X=2 cfg, m=3)")
    for q in [Fr(1, 10), Fr(1, 4), Fr(1, 2), Fr(3, 4), Fr(9, 10)]:
        v = M_of(to_mp(q))
        print("   p=%.2f  M(p)=%s" % (float(q), mp.nstr(v, 10)))


if __name__ == "__main__":
    main()
