
import sys,numpy as np,math
sys.stdout.reconfigure(encoding='utf-8')
rng=np.random.default_rng(555)
d=4
def pi_mc(n,nsamp=400000,batch=4000):
    N=n*d; vid=np.repeat(np.arange(n),d); hits=0; done=0
    while done<nsamp:
        P=np.argsort(rng.random((batch,N)),axis=1)
        a=P[:,0::2]; b=P[:,1::2]
        va=vid[a]; vb=vid[b]
        noself=(va!=vb).all(axis=1)
        lo=np.minimum(va,vb); hi=np.maximum(va,vb); key=lo*n+hi
        ks=np.sort(key,axis=1)
        nodup=~(np.diff(ks,axis=1)==0).any(axis=1)
        hits+=int((noself&nodup).sum()); done+=batch
    p=hits/nsamp; se=math.sqrt(p*(1-p)/nsamp)
    return p,se
lam=lambda d,n: n*(d*(d-1)/2)/(d*n-1)+ (n*(n-1)/2)*(2*(d*(d-1)/2)**2)/((d*n-1)*(d*n-3))
for n in (12,18,24,30):
    p,se=pi_mc(n)
    print('n=%d  P_CM(simple)=%.6f +- %.6f   e^{-lam_CM(n)}=%.6f  lam=%.5f'%(n,p,se,math.exp(-lam(d,n)),lam(d,n)))
print('asymptotic e^{-3.75}=%.6f'%math.exp(-3.75))
