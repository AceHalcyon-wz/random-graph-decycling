# r1877_sing.py : symbolic branch-point singularity analysis -> A_j constants of R_j = [x^k](F phi^j)/[x^k]F
import sympy as sp

d = sp.symbols('d', positive=True)
eps, w = sp.symbols('epsilon w', positive=True)
ORD = 7

B = (1-eps)/(d-2)
x = sp.simplify(B*2**d/(1+B)**(d-1))
xstar = sp.simplify(sp.limit(x, eps, 0))
u = sp.series(1 - x/xstar, eps, 0, ORD).removeO()
print("x* =", sp.simplify(xstar))
print("u(eps) =", sp.expand(u))
# u starts at order eps^2 (branch point)
ulist = sp.Poly(sp.expand(u), eps).all_coeffs()[::-1]
print("coeffs:", [sp.simplify(c) for c in ulist][:6])

# revert: eps = sum a_n w^n with u = w^2
N = 5
a = sp.symbols('a1:%d'%(N+1))
epsW = sum(a[i-1]*w**i for i in range(1, N+1))
uW = sp.expand(u.subs(eps, epsW))
uW = sp.series(uW, w, 0, N+1).removeO()
eqs = []
for i in range(1, N+1):
    target = w**2 if i == 2 else 0
    eqs.append(sp.Eq(sp.expand(uW.coeff(w, i)), target.coeff(w, i) if i == 2 else 0))
sol = sp.solve(eqs, a, dict=True)[0]
print("reversion:", {k: sp.simplify(v) for k, v in sol.items()})
epsW = sp.expand(epsW.subs(sol))

# f_j = phi^j (1-phi)^{-1/2} = (d-1)^j (1-eps)^j (d-1-eps)^{-j+1/2} eps^{-1/2} (d-2)^{-1/2}
def fj(j):
    return (d-1)**j * (1-eps)**j * (d-1-eps)**(-j+sp.Rational(1,2)) * eps**(-sp.Rational(1,2)) * (d-2)**(-sp.Rational(1,2))

def series_w(j):
    # write f_j = eps^{-1/2} * G(eps), G analytic; expand G to order ORD
    s = fj(j).subs(eps, eps)  # keep
    # series in eps: put eps^{-1/2} aside by expanding S = f_j*eps^{1/2}
    S = sp.simplify((d-1)**j * (1-eps)**j * (d-1-eps)**(-j+sp.Rational(1,2)) * (d-2)**(-sp.Rational(1,2)))
    Sser = sp.series(S, eps, 0, ORD).removeO()
    # eps^{-1/2} = (sum a_n w^n)^{-1/2}: expand eps(w) series in w then power -1/2
    eW = sp.series(epsW, w, 0, ORD).removeO()
    ehalf = sp.series(eW**sp.Rational(-1,2), w, 0, ORD).removeO()
    SW = sp.series(Sser.subs(eps, eW), w, 0, ORD).removeO()
    return sp.expand(SW*ehalf)

for j in (0,1,2,3,4):
    fw = series_w(j)
    c = {m: sp.simplify(fw.coeff(w, m)) for m in (0,1,2,3,4)}
    print("j=%d w-coeffs (w^{m} where m=0 means w^0):"%j, {k: sp.simplify(v) for k, v in c.items()})
