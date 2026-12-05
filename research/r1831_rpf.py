# -*- coding: utf-8 -*-
import sys, math, random, json, time
sys.stdout.reconfigure(encoding='utf-8')
# conditional measure given B independent (exact): dm B-stubs inject injectively into dk A-stubs,
# leftover 2k A-stubs paired uniformly.  Measure: pf (A-graph all comps unicyclic, loops/doubles allowed),
# simplicity of G (no A-loops, no AA doubles, no AB doubles), and the bad-event counts.
def alpha(d):
    g=math.gcd(d,2*d-2); return d//g,(2*d-2)//g
def stats(n,d,k,rng):
    # stub arrays
    Astub=list(range(k))*d
    Bstub=list(range(k,n))*d
    dk=len(Astub); dm=len(Bstub)
    rng.shuffle(Bstub); rng.shuffle(Astub)
    # injection: Bstub[i] -> Astub[i]
    ch=Astub[:dm]; left=Astub[dm:]
    # AB bad pairs
    ab={}
    badAB=0
    for i in range(dm):
        key=Bstub[i]*k+ch[i]
        c=ab.get(key,0)+1
        ab[key]=c
        if c==2: badAB+=1
    # AA pairs
    rng.shuffle(left)
    loops=0; aa={}
    badAA=0
    verts=[0]*k
    par=list(range(k))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    L=len(left)
    for i in range(0,L,2):
        u=left[i]; v=left[i+1]
        if u==v:
            loops+=1
        else:
            badAA_=0
            key=(u*k+v) if u<v else (v*k+u)
            c=aa.get(key,0)+1
            aa[key]=c
            if c==2: badAA+=1
        a=find(u); b=find(v)
        if a!=b: par[a]=b
    badA=loops+badAA
    # components: vertices & edges per root
    vc={}; ec={}
    for w in range(k):
        r=find(w); vc[r]=vc.get(r,0)+1
    for i in range(0,L,2):
        r=find(left[i]); ec[r]=ec.get(r,0)+1
    pf=all(ec.get(r,0)==c for r,c in vc.items())
    return pf, badA, badAB, loops, badAA
def pair_simple(n,d,rng):
    stub=list(range(n))*d
    rng.shuffle(stub)
    seen=set(); loops=0; doubles=0
    for i in range(0,len(stub),2):
        u=stub[i]; v=stub[i+1]
        if u==v: loops+=1
        else:
            key=(u*n+v) if u<v else (v*n+u)
            if key in seen: doubles+=1
            else: seen.add(key)
    return (loops+doubles)==0, loops+doubles
def run(n,d,nsamp,seed):
    k=(d*n)//(2*d-2); assert (2*d-2)*k==d*n
    rng=random.Random(seed)
    npf=0; nsp=0; sumA=0.0; sumAB=0.0; sumL=0.0; sumAA=0.0
    for _ in range(nsamp):
        pf,badA,badAB,loops,badAA=stats(n,d,k,rng)
        if pf:
            npf+=1; sumA+=badA; sumAB+=badAB; sumL+=loops; sumAA+=badAA
            if badA+badAB==0: nsp+=1
    # pi by direct pairing MC (cheap, separate)
    ns2=max(20000,min(300000,int(nsamp)))
    rng2=random.Random(seed+1)
    sim=0; badsum=0.0
    for _ in range(ns2):
        s,b=pair_simple(n,d,rng2)
        if s: sim+=1
        badsum+=b
    pi=sim/ns2; sempi=math.sqrt(max(pi*(1-pi),1e-12)/ns2)
    out=dict(n=n,d=d,k=k,m=n-k,nsamp=nsamp,npf=npf,
             Ppf=npf/nsamp,
             P_simple_given_pf=(nsp/npf if npf else None),
             lamA_pf=(sumA/npf if npf else None),
             lamAB_pf=(sumAB/npf if npf else None),
             lamloops_pf=(sumL/npf if npf else None),
             lamAA_pf=(sumAA/npf if npf else None),
             pi=pi, sem_pi=sempi, lamCM_meas=badsum/ns2,
             J=(nsp/nsamp if nsamp else None))
    if out['P_simple_given_pf'] is not None:
        out['Rpf_meas']=out['P_simple_given_pf']/pi
        out['Rpf_sem']=out['Rpf_meas']*math.sqrt((1-nsp/npf)/max(nsp,1)+ (sempi/pi)**2)
        out['rate_pred']=math.exp(out['lamCM_meas']-out['lamA_pf']-out['lamAB_pf'])
    return out
if __name__=='__main__':
    import sys
    mode=sys.argv[1] if len(sys.argv)>1 else 'bench'
    if mode=='bench':
        for n in (30,60):
            t0=time.time(); k=(4*n)//(2*4-2)
            rng=random.Random(7)
            G=20000
            for _ in range(G): stats(n,4,k,rng)
            print('n=%d  %.1f us/sample'%(n,(time.time()-t0)/G*1e6)); sys.stdout.flush()
