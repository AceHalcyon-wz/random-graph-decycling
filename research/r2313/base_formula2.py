# -*- coding: utf-8 -*-
"""Corrected base-family formula: connectors = terminal-terminal edges + nonterminal stars,
global forest constraint on 3 terminals (at most one connector per pair; triple exclusive)."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')
def Tc(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))

def formula(H,nv,marks=(0,1,2)):
    u,v,w=marks
    factors=[]  # (g, c_uv, c_vw, c_uw, eps)
    # terminal-terminal bundles
    for (p,q) in [(u,v),(v,w),(u,w)]:
        m=sum(1 for (i,j) in H if {i,j}=={p,q})
        g=sp.Integer(1) if m>0 else sp.Integer(1)
        cuv=sp.Integer(m)*t if {p,q}=={u,v} else sp.Integer(0)
        cvw=sp.Integer(m)*t if {p,q}=={v,w} else sp.Integer(0)
        cuw=sp.Integer(m)*t if {p,q}=={u,w} else sp.Integer(0)
        factors.append([sp.expand(g),sp.expand(cuv),sp.expand(cvw),sp.expand(cuw),sp.Integer(0)])
    for x in range(nv):
        if x in marks: continue
        S=set()
        for (i,j) in H:
            if i==x and j in marks: S.add(j)
            if j==x and i in marks: S.add(i)
        g=1+len(S)*t
        cuv=t*t if (u in S and v in S) else sp.Integer(0)
        cvw=t*t if (v in S and w in S) else sp.Integer(0)
        cuw=t*t if (u in S and w in S) else sp.Integer(0)
        eps=t**3 if len(S)==3 else sp.Integer(0)
        factors.append([sp.expand(g),sp.expand(cuv),sp.expand(cvw),sp.expand(cuw),sp.expand(eps)])
    G=sp.Integer(1)
    for f in factors: G=sp.expand(G*f[0])
    def prod_except(ex):
        P=sp.Integer(1)
        for k,f in enumerate(factors):
            if k not in ex: P=sp.expand(P*f[0])
        return P
    a=b=cc=sp.Integer(0); e=sp.Integer(0)
    for i,f in enumerate(factors):
        a=sp.expand(a+f[1]*prod_except({i}))
        b=sp.expand(b+f[2]*prod_except({i}))
        cc=sp.expand(cc+f[3]*prod_except({i}))
        e=sp.expand(e+f[4]*prod_except({i}))
    for i in range(len(factors)):
        for j in range(i+1,len(factors)):
            # two pair connectors of distinct types (one from i, one from j)
            pair=(factors[i][1]*factors[j][2]+factors[i][1]*factors[j][3]
                  +factors[i][2]*factors[j][1]+factors[i][2]*factors[j][3]
                  +factors[i][3]*factors[j][1]+factors[i][3]*factors[j][2])
            if pair!=0:
                e=sp.expand(e+pair*prod_except({i,j}))
    return {'n':G,'a':a,'b':b,'c':cc,'e':e}

def is_base(H,nv,marks=(0,1,2)):
    return all((i in marks) or (j in marks) for (i,j) in H)

print('--- formula check ---')
random.seed(17)
bad=0; trials=0
for trial in range(60):
    nv=random.randint(4,7); marks=(0,1,2)
    H=[]
    for x in range(3,nv):
        S=[y for y in marks if random.random()<0.65]
        if not S: S=[random.choice(marks)]
        for y in S: H.append((x,y))
    for (i,j) in [(0,1),(1,2),(0,2)]:
        if random.random()<0.5: H.append((i,j))
    if not is_base(H,nv): continue
    trials+=1
    c1=fast_classes(H,nv); c2=formula(H,nv)
    ok=all(sp.expand(c1[k]-c2[k])==0 for k in 'nabce')
    if not ok:
        bad+=1
        if bad<=3:
            print('MISMATCH nv',nv,'H',H)
            for k in 'nabce': print('  ',k,sp.expand(c1[k]-c2[k]))
print('trials',trials,'mismatch',bad)
