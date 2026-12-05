
import sys,numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng=np.random.default_rng(9137)
n,d=12,4; m=4; N=n*d; E=N//2
def make_sets(t):
    B=set(range(m)); Bp=set(range(m-t,m-t+m))
    return B,Bp
def sample(batch):
    # batch x N random permutations
    P=np.argsort(rng.random((batch,N)),axis=1)
    return P
def stats(t,nsamp=200000,batch=2000):
    B,Bp=make_sets(t)
    inB=np.zeros(N,dtype=bool); inBp=np.zeros(N,dtype=bool)
    for v in B: inB[v*d:(v+1)*d]=True
    for v in Bp: inBp[v*d:(v+1)*d]=True
    # vertex id of each stub
    vid=np.repeat(np.arange(n),d)
    c_pair=0; c_pair_simple=0; c_simple=0
    done=0
    while done<nsamp:
        P=sample(batch)
        a=P[:,0::2]; b=P[:,1::2]
        # internal edges of B: both endpoints' vertices in B
        va=vid[a]; vb=vid[b]
        inBa=np.isin(va,list(B)); inBb=np.isin(vb,list(B))
        eaB=(inBa&inBb).sum(axis=1)
        inBpa=np.isin(va,list(Bp)); inBpb=np.isin(vb,list(Bp))
        eaBp=(inBpa&inBpb).sum(axis=1)
        pairok=(eaB==0)&(eaBp==0)
        # simple: no self loop and no repeated edge
        noself=va!=vb
        lo=np.minimum(va,vb); hi=np.maximum(va,vb)
        key=lo*n+hi
        key_sorted=np.sort(key,axis=1)
        dup=(np.diff(key_sorted,axis=1)==0).any(axis=1)
        simple=(noself.all(axis=1))&(~dup)
        c_pair+=int(pairok.sum()); c_pair_simple+=int((pairok&simple).sum()); c_simple+=int(simple.sum())
        done+=batch
    f_simple=c_simple/nsamp; f_pair=c_pair/nsamp; f_both=c_pair_simple/nsamp
    S=(f_both/f_pair)/f_simple if f_pair>0 else float('nan')
    return f_pair,f_both,f_simple,S,c_pair
for t in (0,2,3,4):
    f_pair,f_both,f_simple,S,cp=stats(t,nsamp=200000)
    print('t=%d u=%.4f  P(pair)=%.6f (counts %d)  P(simple)=%.6f  P(both)=%.3e  S=%.4f'%(t,t/n,f_pair,cp,f_simple,f_both,S))
