import sys, math, json, time
from functools import lru_cache
from math import lgamma, log, exp, comb
from itertools import product, combinations
from collections import defaultdict
sys.stdout.reconfigure(encoding='utf-8')
sys.setrecursionlimit(100000)

@lru_cache(maxsize=None)
def cnt_deg(deg):
    deg=tuple(sorted((x for x in deg if x>0)))
    if not deg: return 1
    if len(deg)==1: return 0
    n=len(deg)
    if deg[-1]>n-1: return 0
    if sum(deg)%2: return 0
    d0=deg[0]; rest=deg[1:]
    tot=0
    for idxs in combinations(range(len(rest)),d0):
        newl=list(rest)
        for i in idxs: newl[i]-=1
        if any(x<0 for x in newl): continue
        tot+=cnt_deg(tuple(newl))
    return tot

def cross_count(d,n,m,debug=False):
    ncols=n-m
    start=tuple([ncols]+[0]*d)
    cur={start:1}
    for step in range(m):
        nxt=defaultdict(int)
        for st,mult in cur.items():
            for t in product(*[range(0,min(st[k],d)+1) for k in range(d+1)]):
                if sum(t)!=d: continue
                if any(t[k]>st[k] for k in range(d+1)): continue
                w=1
                for k in range(d+1): w*=comb(st[k],t[k])
                ns=[st[k]-t[k] for k in range(d+1)]
                for k in range(d):
                    ns[k+1]+=t[k]
                nxt[tuple(ns)]+=mult*w
        cur=dict(nxt)
        if debug: print('  step',step,'states',len(cur))
    tot=0
    for st,mult in cur.items():
        deg=[]
        for k in range(d+1): deg += [d-k]*st[k]
        tot += mult*cnt_deg(tuple(deg))
    return tot

def log_dfact(mm):
    assert mm%2==0 and mm>=2
    return lgamma(mm+1)-0.5*mm*log(2.0)-lgamma(mm//2+1)
def p_CM(d,n,m):
    dm=d*m; dk=d*(n-m)
    lnp=(lgamma(dk+1)-lgamma(dk-dm+1))+log_dfact(dk-dm)-log_dfact(d*n)
    return exp(lnp)

def exact_R(d,n,verbose=True):
    k=(d*n)//(2*d-2); m=n-k
    t0=time.time(); Ntot=cnt_deg(tuple([d]*n)); t1=time.time()
    Ncross=cross_count(d,n,m); t2=time.time()
    p=p_CM(d,n,m); EXcm=comb(n,m)*p; EXsimp=comb(n,m)*Ncross/Ntot; R=EXsimp/EXcm
    if verbose:
        print('d=%d n=%d k=%d m=%d Ntot=%d EXcm=%.6f EXsimple=%.6f R_n=%.6f [cnt %.1fs cross %.1fs memo %d]'%(
            d,n,k,m,Ntot,EXcm,EXsimp,R,t1-t0,t2-t1,cnt_deg.cache_info().currsize))
    return dict(d=d,n=n,k=k,m=m,Ntot=str(Ntot),EXcm=EXcm,EXsimple=EXsimp,R=R)

if __name__=='__main__':
    print('sanity cnt_deg: (4,)*6 ->',cnt_deg(tuple([4]*6)),' (2,2,2,2) ->',cnt_deg((2,2,2,2)),' (3,)*8 ->',cnt_deg(tuple([3]*8)))
    print('cross(4,6,2) =',cross_count(4,6,2))
    out=[]
    for (d,n) in [(4,6),(3,8),(5,8),(6,10)]:
        try: out.append(exact_R(d,n))
        except Exception as e:
            import traceback; traceback.print_exc()
    json.dump(out,open('logs/r1671_exactR.json','w'),indent=1)