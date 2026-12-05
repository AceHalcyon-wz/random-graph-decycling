import sympy as sp
import itertools, json

t, a, b, c, d = sp.symbols('t a b c d')
lp = 1 + 2*t
lq = 1 + 3*t
PARTS = [(0,1,2), (0,0,1), (0,1,1), (0,1,0), (0,0,0)]
IDX = {p: i for i, p in enumerate(PARTS)}
def canon(p):
    m = {}; out = []
    for x in p:
        if x not in m: m[x] = len(m)
        out.append(m[x])
    return tuple(out)
def edge_step(v, a_, b_):
    out = [sp.expand(x) for x in v]
    for st, part in enumerate(PARTS):
        if part[a_] == part[b_]: continue
        q = canon(tuple(part[i] if part[i] != part[b_] else part[a_] for i in range(3)))
        out[IDX[q]] = sp.expand(out[IDX[q]] + t * v[st])
    return out
def apply_fixed(edges):
    v = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    for (x, y) in edges:
        v = edge_step(v, x, y)
    return v
def mat(E):
    M = sp.zeros(5, 5)
    for (i, j), x in E.items(): M[i, j] = x
    return M
Mq = mat({(0,0):lq,(0,1):t**2,(0,2):t**2,(0,3):t**2,(0,4):t**3,
          (1,1):lq,(1,4):2*t**2,(2,2):lq,(2,4):2*t**2,(3,3):lq,(3,4):2*t**2,(4,4):lq})
Zq = Mq/lq - sp.eye(5)
Muv = mat({(0,0):lp,(0,1):t**2,(1,1):lp,(2,2):lp,(2,4):t**2,(3,3):lp,(3,4):t**2,(4,4):lp})
Mvw = mat({(0,0):lp,(0,2):t**2,(1,1):lp,(1,4):t**2,(2,2):lp,(3,3):lp,(3,4):t**2,(4,4):lp})
Muw = mat({(0,0):lp,(0,3):t**2,(1,1):lp,(1,4):t**2,(2,2):lp,(2,4):t**2,(3,3):lp,(4,4):lp})
Yu = Muv/lp - sp.eye(5); Yv = Mvw/lp - sp.eye(5); Yw = Muw/lp - sp.eye(5)
def vmul(v, M):
    return [sp.expand(sum(v[i]*M[i, j] for i in range(5))) for j in range(5)]
def cvec(prof, fixed):
    av, bv, cv, dv = prof
    np_ = av + bv + cv
    X = av*Yu + bv*Yv + cv*Yw
    P2 = (X*X)/2
    T1 = dv*Zq
    T2 = dv*(dv-1)/2*(Zq*Zq)
    v = [sp.expand(x) for x in apply_fixed(fixed)]
    t1 = vmul(v, X); t2 = vmul(v, P2); t3 = vmul(v, T1); t4 = vmul(v, T2)
    t5 = vmul(vmul(v, X), dv*Zq)
    w = [sp.expand(v[i] + t1[i] + t2[i] + t3[i] + t4[i] + t5[i]) for i in range(5)]
    return [sp.cancel(lp**np_ * lq**dv * x) for x in w]
def Q(v):
    A, B, Bp, E, D = v
    return sp.expand(B*Bp + B*E + Bp*E + E**2 + A*E - A*D)
def polar(u, v):
    return sp.expand((Q([sp.expand(u[i]+v[i]) for i in range(5)]) - Q(u) - Q(v))/2)
def poly_part(expr):
    e = sp.cancel(sp.together(expr))
    num, den = sp.fraction(e)
    q, r = sp.div(sp.expand(num), sp.expand(den), t)
    if sp.simplify(r) != 0:
        return None
    return sp.expand(q)
def coeffs_nonneg(poly):
    P = sp.Poly(sp.expand(poly), t)
    for k in range(P.degree() + 1):
        ck = sp.expand(P.coeff_monomial(t**k))
        if ck == 0: continue
        Qp = sp.Poly(ck, a, b, c, d)
        for mono, coef in Qp.terms():
            if coef < 0:
                return False, (k, mono, int(coef))
    return True, None

if __name__ == '__main__':
    cases = []
    for x in range(3):
        for S in itertools.chain(itertools.combinations([0,1,2],2), [(0,1,2)]):
            if x not in S: continue
            for uw in (False, True):
                cases.append((x, tuple(S), uw))
    out = []
    for (x, S, uw) in cases:
        typ = {frozenset({0,1}):0,frozenset({1,2}):1,frozenset({0,2}):2,frozenset({0,1,2}):3}[frozenset(S)]
        fixed1 = [(0,2)] if uw else []
        fixed2 = fixed1 + [(x, s) for s in S if s != x]
        c0 = cvec([a,b,c,d], fixed1)
        prof2 = [a,b,c,d]; prof2[typ] = prof2[typ] - 1
        c1 = cvec(prof2, fixed2)
        Phi = sp.simplify(2*polar(c0, c1))
        P = poly_part(Phi)
        if P is None:
            rec = {'case': [x, S, uw], 'poly': False}
        else:
            ok, bad = coeffs_nonneg(P)
            rec = {'case': [x, S, uw], 'poly': True, 'coeff_nonneg': bool(ok),
                   'bad': None if ok else str(bad), 'deg': sp.Poly(P, t).degree()}
        out.append(rec)
        print(rec, flush=True)
    json.dump(out, open('decycling_results/vc3_BL_coeff.json', 'w'), default=str, indent=0)
    print('all poly:', all(r.get('poly') for r in out))
    print('all coeff nonneg:', all(r.get('coeff_nonneg') for r in out))
