
import sys, math, itertools
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def pairings(items):
    if not items: yield []; return
    a=items[0]
    for i in range(1,len(items)):
        for p in pairings(items[1:i]+items[i+1:]):
            yield [(a,items[i])]+p
def analyze(deg):
    s=len(deg); stubs=[]
    for i,x in enumerate(deg): stubs+= [i]*x
    tot=0; tree=0; uni=0; conn1=0
    for P in pairings(stubs):
        tot+=1
        par=list(range(s))
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for u,v in P:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
        # components
        vc={}; ec={}
        for w in range(s): vc[find(w)]=vc.get(find(w),0)+1
        for u,v in P: ec[find(u)]=ec.get(find(u),0)+1
        comps=len(vc)
        # connected?
        if comps==1:
            e=len(P); v=s
            if e==v: uni+=1
    return tot,uni
tests=[(2,),(3,1),(2,2),(3,2,1),(2,2,2),(4,1,1),(3,3,1,1),(2,2,2,2),(3,2,2,1),(4,2,1,1),(5,1,1,1),(4,3,1),(5,2,1),(6,1,1),(2,2,3,1)]
for deg in tests:
    s=len(deg); pr=1
    for x in deg: pr*=x
    tot,uni=analyze(deg)
    fact=math.factorial(s-1)*pr
    print('deg',deg,'s=%d tot=%d uni=%d  uni*fact/tot?  ratio_uni=%s  candA=(s-1)!*prod/2=%s'%(s,tot,uni,Fraction(uni).limit_denominator(),Fraction(fact,2)))
