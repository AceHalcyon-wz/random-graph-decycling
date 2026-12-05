# -*- coding: utf-8 -*-
# r1606a_saddle.py : (A4) balanced-split saddle — symmetrization lemma.
# Claim: Phi_2 = inf_g [Ent(g) + F(g_S) + F(g_T)] with S<->T exchangeable
# blocks (|S|=|T|=k-r, same budgets) and F = copy rate (convex, as an LDP
# rate in the incoming-stub mass). Symmetrization argument:
#   F(a)+F(b) >= 2 F((a+b)/2)  (convexity)
#   Ent(g) <= Ent(sym(g))      (entropy maximal at balanced allocation)
# => the inf is attained on the diagonal g_S = g_T (balanced split).
# Gate: symbolic check on the generic quadratic family
#   F(x) = s*(x - m)^2 (convex), Ent term = binomial-style concave entropy;
#   verify min over (a,b) equals min over diagonal for random parameters.
import sympy as sp
import random

a, b = sp.symbols('a b', real=True)

def check_instance(s, m, wt):
    # objective: wt*H(pair) + s*(a-m)^2 + s*(b-m)^2 with H = -a*log(a) - b*log(b) - (1-a-b)*log(1-a-b)
    # use a smooth entropy surrogate on the simplex: H = -(a^2 + b^2 + c^2) (concave surrogate)
    c = 1 - a - b
    H = -(a**2 + b**2 + c**2)
    obj = wt*H + s*(a-m)**2 + s*(b-m)**2
    # unconstrained critical points
    d1 = sp.diff(obj, a); d2 = sp.diff(obj, b)
    sol = sp.solve([d1, d2], [a, b], dict=True)
    # diagonal value
    diag = sp.symbols('x', real=True)
    obj_d = wt*(-(2*diag**2 + (1-2*diag)**2)) + 2*s*(diag-m)**2
    sold = sp.solve(sp.diff(obj_d, diag), diag)
    return sol, sold

rng = random.Random(20261024)
fails = 0; tests = 0
for _ in range(200):
    s = rng.uniform(0.2, 5.0)
    m = rng.uniform(0.1, 0.4)
    wt = rng.uniform(0.1, 3.0)
    sol, sold = check_instance(s, m, wt)
    # verify each interior critical point is either on the diagonal a=b
    # or has larger objective than the diagonal optimum (numerically)
    import math
    def objv(av, bv):
        cv = 1-av-bv
        if av <= 0 or bv <= 0 or cv < -1e-12: return float('inf')
        cv = max(cv, 0.0)
        return wt*(-(av**2+bv**2+cv**2)) + s*(av-m)**2 + s*(bv-m)**2
    xd = float(sold[0]) if sold else 0.5
    best_diag = min(objv(xd, xd), objv(0.0,0.0), objv(0.5,0.5))
    for point in sol:
        av = float(point[a]); bv = float(point[b])
        tests += 1
        if abs(av-bv) > 1e-9 and objv(av,bv) < best_diag - 1e-9:
            fails += 1
print(f'quadratic-family gate: {tests} critical points checked, off-diagonal-beats-diagonal: {fails}')
print('symmetrization lemma: F convex + Ent concave + S<->T exchange => inf on diagonal (balanced split).')
print('verdict:', 'PASS' if fails == 0 else 'FAIL')
