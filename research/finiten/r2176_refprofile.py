# -*- coding: utf-8 -*-
"""R2176 reference profile: addability probability pi(f) as a function of the
tree-fraction f, at mean neighbour count mu.  Exact polynomial in f.

Model: d ~ Poisson(mu); given d=j neighbours of v in A, X_j = number of distinct
ACYCLIC components touched; assume X_j ~ Binomial(j, f) (neighbours land independently
in the acyclic part, components small).  v addable iff d<=1 or X_d>=d-1:
  pi(f) = w0 + w1 + sum_{j>=2} w_j * P(Bin(j,f) >= j-1).
Endpoints: pi(0) = e^{-mu}(1+mu) (cap model), pi(1) = 1 (forest), so Lambda=-log pi
decreases from Lambda^cap(mu)=mu-log(1+mu) to 0.
"""
import sympy as sp

f, mu = sp.symbols('f mu')


def pi_poly(muval, J=14):
    w = [sp.exp(-muval) * muval ** j / sp.factorial(j) for j in range(J + 1)]
    p = (w[0] + w[1])
    for j in range(2, J + 1):
        # P(Bin(j,f) >= j-1) = j f^{j-1}(1-f) + f^j
        c = sp.expand(j * f ** (j - 1) * (1 - f) + f ** j)
        p += w[j] * c
    return sp.expand(p)


if __name__ == '__main__':
    for muval in (sp.Rational(26, 10), sp.Integer(2), sp.Rational(30, 10), sp.Rational(21, 10)):
        p = pi_poly(muval)
        cap = sp.exp(-muval) * (1 + muval)
        print('mu=%s  pi(0)=%s  Lambda(0)=%s  Lambda(1)=%s'
              % (muval, sp.nsimplify(cap), sp.log(cap).evalf(6), 0))
        vals = []
        for i in range(11):
            fv = sp.Rational(i, 10)
            pv = p.subs(f, fv).evalf(20)
            L = -sp.log(pv)
            vals.append((fv, float(pv), float(L)))
        print('  f, pi, Lambda:')
        for (fv, pv, L) in vals:
            print('   %4.1f  %8.5f  %8.5f' % (fv, pv, L))
        # bisection for Lambda(f) = target
        def Lam(x):
            return -float(sp.log(p.subs(f, x).evalf(30)))
        for target in (0.30, 0.40, 0.457, 0.55, 0.70, 0.95):
            lo, hi = 0.0, 1.0
            if Lam(0.0) < target or Lam(1.0) > target:
                print('   target %.3f outside range [%.3f, %.3f]' % (target, Lam(0.0), Lam(1.0)))
                continue
            for _ in range(60):
                mid = (lo + hi) / 2
                if Lam(mid) > target:
                    lo = mid
                else:
                    hi = mid
            print('   target Lambda=%.3f  <=>  f*=%.4f' % (target, (lo + hi) / 2))
        print()
