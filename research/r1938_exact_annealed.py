
# -*- coding: utf-8 -*-
# r1938_exact_annealed.py : EXACT annealed (CM) pf moments by enumerating ALL stub pairings (tiny n)
# n=8,d=3 : 12 stubs, 11!!=10395 pairings ; n=6,d=4 : 12 stubs same
import sys,json,time
from math import comb
sys.stdout.reconfigure(encoding='utf-8')

def all_pairings(stubs):
    # yield list of (u,v) pairs (stub indices)
    if not stubs:
        yield []; return
    a=stubs[0]; rest=stubs[1:]
    for i in range(len(rest)):
        b=rest[i]
        for tail in all_pairings(rest[:i]+rest[i+1:]):
            yield [(a,b)]+tail

def pf_sets(n,k,edges):
    # edges: list of (u,v) with multiplicity
    out=[]
    A=(1<<k)-1; lim=1<<n
    while A<lim:
        par=list(range(n))
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        e_in=0; ents=[]; ok=True
        for u,v in edges:
            if (A>>u)&1 and (A>>v)&1:
                e_in+=1; ents.append((u,v))
                if e_in>k: ok=False; break
        if ok and e_in==k:
            for u,v in ents:
                ru,rv=find(u),find(v)
                if ru!=rv: par[rv]=ru
            comps={}
            for v in range(n):
                if (A>>v)&1: comps.setdefault(find(v),[0,0])[0]+=1
            for u,v in ents: comps[find(u)][1]+=1
            if all(a==b for a,b in comps.values()): out.append(A)
        c=A&-A; r=A+c
        A=(((r^A)>>2)//c)|r
    return out

def run(n,d):
    stubs=[(v,i) for v in range(n) for i in range(d)]
    k=n*d//(2*d-2)
    t0=time.time(); S1=0; S2=0; N=0; Npair_hist={}
    for pr in all_pairings(list(range(len(stubs)))):
        edges=[(min(stubs[a][0],stubs[b][0]),max(stubs[a][0],stubs[b][0])) for a,b in pr]
        pfs=pf_sets(n,k,edges)
        X=len(pfs); S1+=X; S2+=X*X; N+=1
        for i in range(len(pfs)):
            for j in range(len(pfs)):
                s=k-(pfs[i]^pfs[j]).bit_count()//2
                Npair_hist[s]=Npair_hist.get(s,0)+1
    # exact overlap weights w_s under uniform pairs of k-subsets
    EX=S1/N; EX2=S2/N; ratio=EX2/(EX*EX)
    w={}
    for s in range(max(0,2*k-n),k+1):
        w[s]=comb(k,s)*comb(n-k,k-s)/comb(n,k)
    tot=sum(Npair_hist.values())
    M={s:c/tot/EX**2 for s,c in Npair_hist.items()}
    print('EXACT CM n=%d d=%d k=%d  pairings=%d  EX=%.6f EX2=%.6f ratio=%.6f (ratio-1)*sqrt(n)=%+.4f  %.1fs'%(
        n,d,k,N,EX,EX2,ratio,(ratio-1)*n**0.5,time.time()-t0))
    print('   pair-mass  sum_s M_s = %.6f  (=ratio check)'%sum(M.values()))
    for s in sorted(M): print('   s=%2d w=%.6f M=%.6f p=M/w=%.5f'%(s,w.get(s,float('nan')),M[s],M[s]/w[s] if w.get(s,s and 0)>0 else float('nan')))
    return dict(n=n,d=d,k=k,EX=EX,EX2=EX2,ratio=ratio,w=w,M={str(s):v for s,v in M.items()},
                pairings=N,secs=time.time()-t0)

if __name__=='__main__':
    out=[]
    for (n,d) in ((6,4),(8,3)):
        out.append(run(n,d))
    json.dump(out,open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1938_exact_annealed.json','w'))
    print('ALL DONE')
