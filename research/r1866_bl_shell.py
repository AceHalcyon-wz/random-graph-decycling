# R1866: (BL) gate at n<=9 + leading coefficient of Phi + shell profile
import json, random
from sympy import Integer, Poly, symbols, expand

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

def D_of(n, edges, u, v, w):
    A,B,Bp,E,Dd = types5(n, edges, u, v, w)
    Z = A+B+Bp+E+Dd
    return expand((B+Dd)*(Bp+Dd) - Z*(Dd-E))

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

def coef(p,k):
    return int(Poly(expand(p), t).coeff_monomial(t**k))

def main():
    rng = random.Random(1866)
    bad = 0; cases = 0; top_ok = 0; top_cases = 0
    deg_hist = {}
    fails = []
    for _ in range(400):
        n = rng.choice([4,5,6,7,8,9])
        allE = [(i,j) for i in range(n) for j in range(i+1,n)]
        m = rng.randint(n-1, min(len(allE)-1, n+5))
        edges = rng.sample(allE, m)
        rest = [e for e in allE if e not in edges]
        if not rest: continue
        g = rng.choice(rest)
        u,v,w = rng.sample(range(n), 3)
        if len(set(g) & {u,v,w}) == 2: continue
        A,B,Bp,E,Dd = types5(n, edges, u, v, w)
        n2,e2,u2,v2,w2 = contract(n, edges+[g], g, u, v, w)
        a,b,bp,e,d = types5(n2, e2, u2, v2, w2)
        Phi = expand(e*(A+B+Bp+E+Dd) + (B+E)*bp + (Bp+E)*b - (Dd-E)*(e+a) - A*d)
        # direct check that this equals the ten-term form
        Phi10 = expand(B*bp + b*Bp + B*e + b*E + Bp*e + bp*E + 2*E*e + A*e + a*E - A*d - a*Dd)
        assert expand(Phi-Phi10) == 0
        cases += 1
        dg = Poly(Phi, t).degree() if Phi != 0 else -1
        deg_hist[dg] = deg_hist.get(dg,0)+1
        nz = [coef(Phi,k) for k in range(0, 2*n+4)]
        if min(nz) < 0:
            bad += 1
            if len(fails)<3: fails.append({'n':n,'edges':edges,'g':g,'uvw':[u,v,w],'Phi':str(Phi)})
        # leading coefficient prediction at k = 2n-4: tau(H) * (top B + top B' of H/g)
        tauH = coef(types5(n, edges, u, v, w)[4], n-1)
        lead = coef(b, n-3) + coef(bp, n-3)
        pred = tauH*lead
        top_cases += 1
        if coef(Phi, 2*n-4) == pred: top_ok += 1
        else:
            if len(fails)<6: fails.append({'n':n,'TOP':True,'Phi':str(Phi),'pred':pred,'actual':coef(Phi,2*n-4),'tauH':tauH,'lead':lead})
    print('cases', cases, ' Phi<0 coefficientwise failures:', bad)
    print('leading-coefficient formula [t^(2n-4)]Phi = tau(H)*(topB+topB\' of H/g): %d / %d' % (top_ok, top_cases))
    print('degree histogram:', deg_hist)
    for f in fails: print('NOTE:', f)
    # named
    named = {'K5': (5, [(i,j) for i in range(5) for j in range(i+1,5)]),
             'K6': (6, [(i,j) for i in range(6) for j in range(i+1,6)])}
    print('\n--- named degree/lead ---')
    for nm,(n,e) in named.items():
        g = (0,4) if n==5 else (0,4)
        if g in e: continue
        u,v,w = 1,2,3
        if len(set(g)&{u,v,w})==2: continue
        A,B,Bp,E,Dd = types5(n, e, u, v, w)
        n2,e2,u2,v2,w2 = contract(n, e+[g], g, u, v, w)
        a,b,bp,e_,d = types5(n2, e2, u2, v2, w2)
        Phi = expand(e_*(A+B+Bp+E+Dd) + (B+E)*bp + (Bp+E)*b - (Dd-E)*(e_+a) - A*d)
        print(nm, 'n=%d m=%d g=%s  degPhi=%s  2n-4=%d  [t^(2n-4)]=%s  pred=%s'
              % (n, len(e), g, Poly(Phi,t).degree() if Phi!=0 else -1, 2*n-4, coef(Phi,2*n-4),
                 coef(types5(n,e,u,v,w)[4], n-1)*(coef(b,n-3)+coef(bp,n-3))))

if __name__ == '__main__':
    main()
