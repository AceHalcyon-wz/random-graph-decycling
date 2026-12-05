"""R1941 test: correct extension operator E^3_S (5 -> 15 states) and the failure of the
2-chain collapse K = pi M4(Tx + y) E3(Sy) == (1+t) M3(Tx) M3(Sy).
Counterexample graph: n=5, edges (01),(02),(12),(14),(24),(23),(34), terminals 012."""
import itertools
import sympy as sp
t = sp.symbols('t')

def parts_of(k):
    out = []
    def rec(i, b):
        if i == k: out.append(tuple(b)); return
        for x in range(max(b) + 2 if b else 1): rec(i + 1, b + [x])
    rec(0, []); return out

P3 = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]; IDX3 = {p:i for i,p in enumerate(P3)}
P4 = parts_of(4); IDX4 = {p:i for i,p in enumerate(P4)}

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def indep(part, T): return len({part[s] for s in T}) == len(T)

def join3(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(3)))

def join4(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(4)))

def J3(T):
    M = sp.zeros(5,5)
    for pi,p in enumerate(P3):
        if indep(p,T): M[IDX3[join3(p,T)],pi] += 1
    return M

def J4(T):
    M = sp.zeros(15,15)
    for pj,p in enumerate(P4):
        if indep(p,T): M[IDX4[join4(p,T)],pj] += 1
    return M

def M3(S):
    M = sp.zeros(5,5)
    for k in range(len(S)+1):
        for T in itertools.combinations(sorted(S),k): M = M + t**k*J3(T)
    return M

def M4(S):
    M = sp.zeros(15,15)
    for k in range(len(S)+1):
        for T in itertools.combinations(sorted(S),k): M = M + t**k*J4(T)
    return M

def E3(S):
    """add a NEW vertex (label 3) adjacent to S subset {0,1,2}: 5 -> 15"""
    M = sp.zeros(15,5)
    for pi,p in enumerate(P3):
        for k in range(len(S)+1):
            for T in itertools.combinations(sorted(S),k):
                if not indep(p,T): continue
                if T:
                    labs = {p[s] for s in T}; lab = p[min(T)]
                    q = tuple(lab if p[i] in labs else p[i] for i in range(3))
                    newp = canon(tuple(list(q)+[lab]))
                else:
                    newp = canon(tuple(list(p)+[max(p)+1]))
                M[IDX4[newp],pi] += t**k
    return M

Pm = sp.zeros(5,15)
for i,p in enumerate(P4): Pm[IDX3[canon(p[:3])],i] += 1

if __name__ == '__main__':
    ALL = [(),(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
    ok = 0
    for Sy in ALL:
        for Tx in ALL:
            S = tuple(sorted(set(Tx)|{3}))
            K = sp.expand(Pm*M4(S)*E3(Sy))
            want = sp.expand((1+t)*M3(Tx)*M3(Sy))
            if sp.expand(K-want) == sp.zeros(5,5): ok += 1
    print('2-chain collapse exact count', ok, '/64')
    c0 = [sp.Integer(1), t, t, t, 3*t**2]   # triangle 012
    K = Pm*M4((2,3))*E3((1,2))
    cact = K*sp.Matrix(5,1,c0)
    Q = lambda c: sp.expand((c[1]+c[3])*(c[2]+c[3]) - c[0]*(c[4]-c[3]))
    print('Delta actual =', sp.factor(Q(list(cact))))
    dsk = sp.factor(t*(1+t)**3*(2*t+1)**2)
    print('Delta skeleton =', dsk)
    print('difference =', sp.factor(Q(list(cact)) - (1+t)**2*dsk))
