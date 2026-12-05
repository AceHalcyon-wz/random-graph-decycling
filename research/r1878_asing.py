# r1878_asing.py : symbolic (numeric d) branch-point analysis of f_j = phi^j (1-phi)^{-1/2}
# f_j = eps^{-1/2} S_j(eps), u = 1 - x/x* = c2 eps^2 + ..., eps = a1 w + ..., w = sqrt(u)
# => f_j = sum_p cc_p w^{p-1/2}; A_j = -(Gamma(1/4)/(4Gamma(3/4))) * cc_1/cc_0
import sympy as sp, mpmath as mp, json
mp.mp.dps = 30
G = mp.gamma(mp.mpf(1)/4)/(4*mp.gamma(mp.mpf(3)/4))
res = {}
ORD = 8
for d in (3,4,5,6):
    eps, w = sp.symbols('epsilon w')
    B = (1-eps)/(d-2)
    x = sp.simplify(B*2**d/(1+B)**(d-1))
    xs = sp.nsimplify(x.subs(eps,0))
    u = sp.series(1 - x/xs, eps, 0, ORD).removeO()
    up = sp.Poly(sp.expand(u), eps)
    cs = [sp.nsimplify(c) for c in up.all_coeffs()[::-1]]  # cs[n] = coeff eps^n
    # invert u = w^2
    N = 6
    a = sp.symbols('a1:%d'%(N+1))
    epsW = sum(a[i-1]*w**i for i in range(1, N+1))
    uW = sp.series(sp.expand(u.subs(eps, epsW)), w, 0, N+1).removeO()
    eqs = []
    for i in range(1, N+1):
        tgt = 1 if i == 2 else 0
        eqs.append(sp.Eq(sp.simplify(uW.coeff(w, i)), tgt))
    sol = sp.solve(eqs, a, dict=True)[0]
    epsW = sp.expand(epsW.subs(sol))
    # f_j = eps^{-1/2} S_j(eps), S_j = (d-1)^j (1-eps)^j (d-1-eps)^{-j+1/2} (d-2)^{-1/2}
    out = {}
    for j in (0,1,2,3,4):
        Sj = (d-1)**j * (1-eps)**j * (d-1-eps)**sp.Rational(-2*j+1,2) * (d-2)**sp.Rational(-1,2)
        Sser = sp.series(Sj, eps, 0, ORD).removeO()
        SW = sp.series(Sser.subs(eps, epsW), w, 0, ORD).removeO()
        ehalf = sp.series(epsW**sp.Rational(-1,2), w, 0, ORD).removeO()
        fw = sp.expand(SW*ehalf)
        c0 = sp.simplify(fw.coeff(w, -1))   # w^{-1/2}? careful: eps^{-1/2} ~ w^{-1/2}
        # actually epsW^{1/2} = w *(...) so eps^{-1/2} = w^{-1}*(...)
        out[j] = dict(c0=sp.simplify(fw.coeff(w,-1)), c1=sp.simplify(fw.coeff(w,0)),
                      c2=sp.simplify(fw.coeff(w,1)), c3=sp.simplify(fw.coeff(w,2)))
    # ratios and A_j
    A = {}
    for j in (0,1,2,3,4):
        A[j] = -G*mp.mpf(str(sp.N(out[j]['c1']/out[j]['c0'], 25)))
    res[d] = dict(A={str(j): str(A[j]) for j in A},
                  c0={str(j): str(sp.N(out[j]['c0'],20)) for j in out},
                  c1={str(j): str(sp.N(out[j]['c1'],20)) for j in out})
    print("d=%d"%d)
    for j in (0,1,2,3,4):
        print("  j=%d c0=%.10s c1=%.10s  A_j=%s"%(j, str(sp.N(out[j]['c0'],10)), str(sp.N(out[j]['c1'],10)), mp.nstr(A[j],12)))
    print("  predicted A_1 (=2*(EL-1/2)*sqrtk), A_2 (=4*(ED-1/4)*sqrtk):", mp.nstr(A[1],10), mp.nstr(A[2],10))
    # Var coefficient: -A1/4 + A2/8 + A3/4 + A4/16
    cv = -A[1]/4 + A[2]/8 + A[3]/4 + A[4]/16
    print("  Var coefficient c(d) =", mp.nstr(cv,12))
    res[d]['var_coef'] = str(cv)
json.dump(res, open("logs/r1878_sing.json","w"), indent=1)
