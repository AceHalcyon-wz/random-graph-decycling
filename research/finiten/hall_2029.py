"""Background: Hall condition for the deep-case injection (MTP combinatorial form).
For each graph and adjacent pair (e,f):
  typeI0 = {(F1,F2): e in F1, f in F2, e not in F2}   (target set, with usage alpha)
  deep   = {(F,F'): e,f in F', v~w inside F}          (source set, with usage alpha)
Check, per alpha, whether a matching saturating deep exists inside typeI0 (bipartite Hall).
"""
import random, itertools, sys, time
import mtp_2012 as M
def forests(n,E): return M.forests_masks(n,E)
def conn(n,E,m,s,t):
    par=list(range(n))
    def f(z):
        while par[z]!=z: par[z]=par[par[z]]; z=par[z]
        return z
    for i,(a,b) in enumerate(E):
        if (m>>i)&1:
            ra,rb=f(a),f(b)
            if ra!=rb: par[ra]=rb
    return f(s)==f(t)
def thirds(E,ie,jf):
    c=set(E[ie])&set(E[jf])
    if len(c)!=1: return None
    v=next(iter(c)); e,f=E[ie],E[jf]
    return (e[0] if e[1]==v else e[1]), v, (f[0] if f[1]==v else f[1])
def hall(src, dst):
    """src,dst lists of tuples(key) with usage keys already grouped; bipartite matching via Hopcroft-Karp simple."""
    # src entries: (alpha, idx); dst: (alpha, idx)
    byA_dst={}
    for a,i in dst: byA_dst.setdefault(a,[]).append(i)
    okall=True
    for a in set(x[0] for x in src):
        S=[i for aa,i in src if aa==a]
        D=byA_dst.get(a,[])
        # matching S -> D
        adj={i:D for i in S}  # every dst of same alpha is compatible (usage-only)
        # Hall trivially satisfied iff |D|>=|S| since complete bipartite
        if len(D)<len(S): okall=False; break
    return okall
def test(n,E,ie,jf):
    t=thirds(E,ie,jf)
    if not t: return None
    u,v,w=t
    fl=forests(n,E)
    I0=[]; DP=[]
    for m1 in fl:
        if not ((m1>>ie)&1): continue
        for m2 in fl:
            if not ((m2>>jf)&1): continue
            if (m2>>ie)&1: continue
            alpha=tuple(((m1>>i)&1)+((m2>>i)&1) for i in range(len(E)) if i not in (ie,jf))
            I0.append(alpha)
    for Fp in fl:
        if not ((Fp>>ie)&1 and (Fp>>jf)&1): continue
        for F in fl:
            if not conn(n,E,F,v,w): continue
            alpha=tuple(((F>>i)&1)+((Fp>>i)&1) for i in range(len(E)) if i not in (ie,jf))
            DP.append(alpha)
    src=[(a,i) for i,a in enumerate(DP)]
    dst=[(a,i) for i,a in enumerate(I0)]
    return len(I0),len(DP),hall(src,dst)
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 3)
out=open('hall_2029.log','a',encoding='utf-8')
t0=time.time(); tot=0; fails=0
while time.time()-t0<520:
    n=rng.randint(5,6)
    allp=[(a,b) for a in range(n) for b in range(a+1,n)]
    E=rng.sample(allp, rng.randint(n-1,min(len(allp),n+2)))
    for ie in range(len(E)):
        for jf in range(ie+1,len(E)):
            r=test(n,E,ie,jf)
            if r is None: continue
            nI,nD,ok=r; tot+=1
            if not ok:
                fails+=1; out.write('HALLFAIL %s %d %d nI=%d nD=%d\n'%(E,ie,jf,nI,nD)); out.flush()
    out.write('progress pairs=%d fails=%d\n'%(tot,fails)); out.flush()
out.write('DONE pairs=%d fails=%d\n'%(tot,fails)); out.flush(); out.close()
