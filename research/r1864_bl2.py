# R1864: decompose Phi = Q(c') + polar(c-c', c') and test the bilinear part (BL2).
import random
from sympy import Integer, Poly, symbols, expand, factor

t = symbols('t')

def types5(n, edges, u, v, w):
    m = len(edges); c = [Integer(0)]*5
    for mask in range(1<<m):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        k = 0; ok = True
        for i,(p,q) in enumerate(edges):
            if (mask>>i)&1:
                rp,rq = find(p),find(q)
                if rp==rq: ok=False; break
                par[rp]=rq; k+=1
        if not ok: continue
        wgt = t**k
        uv = find(u)==find(v); vw = find(v)==find(w); uw = find(u)==find(w)
        if uv and vw: c[4]+=wgt
        elif uv: c[1]+=wgt
        elif vw: c[2]+=wgt
        elif uw: c[3]+=wgt
        else: c[0]+=wgt
    return c

def Q(c):
    A,B,Bp,E,D = c
    return expand(B*Bp + B*E + Bp*E + E**2 + A*E - A*D)

def polar(c, cp):
    A,B,Bp,E,D = c
    a,b,bp,e,d = cp
    return expand(B*bp + b*Bp + B*e + b*E + Bp*e + bp*E + 2*E*e + A*e + a*E - A*d - a*D)

def contract(n, edges, g, u, v, w):
    x,y = g; keep, drop = min(x,y), max(x,y)
    def m(a): return keep if a==drop else a
    ne = []
    for (p,q) in edges:
        p2,q2 = m(p), m(q)
        if p2 != q2: ne.append((p2,q2))
    verts = sorted(i for i in range(n) if i != drop)
    idx = {a:i for i,a in enumerate(verts)}
    ne = [(idx[p],idx[q]) for (p,q) in ne]
    return n-1, ne, idx[m(u)], idx[m(v)], idx[m(w)]

def vec(p, deg):
    P = Poly(expand(p), t)
    return [int(P.coeff_monomial(t**k)) for k in range(deg+1)]

def main():
    rng = random.Random(1864); deg = 18
    ok_id = 0; bad2 = 0; cases = 0
    nonneg_diff = 0; nonneg_m = 0
    fails = []
    both_nonterm = 0; both_ok = 0
    for _ in range(300):
        n = rng.choice([5,6,7])
        allE = [(i,j) for i in range(n) for j in range(i+1,n)]
        m = rng.randint(n-1, min(len(allE)-1, n+4))
        edges = rng.sample(allE, m)
        rest = [e for e in allE if e not in edges]
        if not rest: continue
        g = rng.choice(rest)
        u,v,w = rng.sample(range(n), 3)
        if len(set(g) & {u,v,w}) == 2: continue
        c = types5(n, edges, u, v, w)
        n2,e2,u2,v2,w2 = contract(n, edges+[g], g, u, v, w)
        cp = types5(n2, e2, u2, v2, w2)
        diff = [expand(c[i]-cp[i]) for i in range(5)]
        phi = polar(c, cp)
        ident = expand(phi - Q(cp) - polar(diff, cp))
        if ident == 0: ok_id += 1
        else: print('IDENTITY FAIL', ident)
        bl2 = polar(diff, cp)
        cases += 1
        if min(vec(bl2, deg)) < 0:
            bad2 += 1
            if len(fails) < 4: fails.append({'n':n,'edges':edges,'g':g,'uvw':[u,v,w],'bl2':str(bl2),'vec':vec(bl2,deg),'diff':[str(x) for x in diff]})
        if all(Poly(x,t).as_poly().coeffs() and min(int(z) for z in Poly(x,t).as_poly().coeffs()) >= 0 for x in diff):
            nonneg_diff += 1
        if not (set(g) & {u,v,w}):
            both_nonterm += 1
            if min(vec(bl2, deg)) >= 0: both_ok += 1
    print('identity Phi = Q(cp) + polar(diff,cp): %d / %d' % (ok_id, cases))
    print('(BL2) polar(diff,cp) >= 0 coefficientwise: failures %d / %d' % (bad2, cases))
    print('cases with c >= c\' componentwise: %d / %d' % (nonneg_diff, cases))
    print('both-non-terminal cases: %d, all (BL2) ok: %d' % (both_nonterm, both_ok))
    for f in fails: print('BL2 FAIL:', f)

if __name__ == '__main__':
    main()
