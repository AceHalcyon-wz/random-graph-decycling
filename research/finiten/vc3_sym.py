import sympy as sp

t = sp.symbols('t')
a, b, c, d = sp.symbols('a b c d', nonnegative=True)
lp = 1 + 2*t
lq = 1 + 3*t

def mat(entries):
    M = sp.zeros(5, 5)
    for (i, j), v in entries.items():
        M[i, j] = v
    return M

# states: 0=A(u|v|w) 1=B(uv|w) 2=B'(vw|u) 3=E(uw|v) 4=D(uvw)
Muv = mat({(0,0):lp,(0,1):t**2,(1,1):lp,(2,2):lp,(2,4):t**2,(3,3):lp,(3,4):t**2,(4,4):lp})
Mvw = mat({(0,0):lp,(0,2):t**2,(1,1):lp,(1,4):t**2,(2,2):lp,(3,3):lp,(3,4):t**2,(4,4):lp})
Muw = mat({(0,0):lp,(0,3):t**2,(1,1):lp,(1,4):t**2,(2,2):lp,(2,4):t**2,(3,3):lp,(4,4):lp})
Muvw= mat({(0,0):lq,(0,1):t**2,(0,2):t**2,(0,3):t**2,(0,4):t**3,
           (1,1):lq,(1,4):2*t**2,(2,2):lq,(2,4):2*t**2,(3,3):lq,(3,4):2*t**2,(4,4):lq})

def Q(vec):
    A,B,Bp,E,D = vec
    return sp.expand(B*Bp + B*E + Bp*E + E**2 + A*E - A*D)

# verify commutation
print('commute:', sp.simplify(Muv*Mvw - Mvw*Muv) == sp.zeros(5,5),
      sp.simplify(Muv*Muvw - Muvw*Muv) == sp.zeros(5,5),
      sp.simplify(Muw*Muvw - Muvw*Muw) == sp.zeros(5,5),
      sp.simplify(Mvw*Muw - Muw*Mvw) == sp.zeros(5,5),
      sp.simplify(Muv*Muw - Muw*Muv) == sp.zeros(5,5),
      sp.simplify(Mvw*Muvw - Muvw*Mvw) == sp.zeros(5,5))

# numeric check of the closed-form expansion vs matrix power
import itertools
def cvec_direct(av,bv,cv,dv):
    M = Muv**av * Mvw**bv * Muw**cv * Muvw**dv
    e = sp.Matrix([[1,0,0,0,0]])
    return (e*M)[0,:]

# expansion: M = lambda*(I + N/lambda); N^3 = 0
def split(M, lam):
    return sp.simplify(M/lam - sp.eye(5))
Nu = split(Muv, lp); Nv = split(Mvw, lp); Nw = split(Muw, lp); Nq = split(Muvw, lq)
def cvec_expand(av,bv,cv,dv):
    # product = lp^(a+b+c) lq^d * [I + (a Nu + b Nv + c Nw)/lp + d Nq/lq
    #            + (pair-pair) /lp^2 + (pairs x triple)/ (lp lq) + C(d,2) Nq^2/lq^2 ]
    P1 = (av*Nu + bv*Nv + cv*Nw)
    T1 = dv*Nq
    X = P1
    P2 = (X*X)/2
    T2 = dv*(dv-1)/2 * (Nq*Nq)
    PT = X*dv*Nq
    prod = sp.eye(5) + P1 + T1 + P2 + T2 + PT
    e = sp.Matrix([[1,0,0,0,0]])
    return lp**(av+bv+cv) * lq**dv * (e*prod)[0,:]

for (av,bv,cv,dv) in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,0,0),(1,0,1,1),(2,1,3,2),(0,0,0,3)]:
    c1 = cvec_direct(av,bv,cv,dv)
    c2 = cvec_expand(av,bv,cv,dv)
    ok = all(sp.simplify(c1[i]-c2[i])==0 for i in range(5))
    print('expand check', (av,bv,cv,dv), ok)

vec = cvec_expand(a,b,c,d)
Delta = sp.factor(Q(vec))
print('Delta =', sp.factor(sp.simplify(Delta)))
print('num =', sp.factor(sp.numer(sp.simplify(Delta))))
