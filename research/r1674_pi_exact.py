import sys, math, time, json
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cnt_deg
from r1666_mcmc import chain
from math import comb

def dfact(m):
    r=1
    for k in range(m,0,-2): r*=k
    return r
print('--- exact pi_n = cnt_deg((d,)*n)/(dn-1)!! ---')
for (d,n) in [(4,12),(4,15),(4,18),(4,21),(4,24),(3,12),(3,24),(5,16),(6,15)]:
    N=cnt_deg(tuple([d]*n)); tot=dfact(d*n-1)
    print('d=%d n=%d  pi_exact=%.8f'%(d,n,N/tot))
print('--- MCMC E_simple check ---')
for (n,d,G,thin) in [(18,4,12000,40),(21,4,8000,40),(24,4,6000,40),(24,3,20000,40)]:
    t0=time.time()
    r=chain(n,d,G,seed=4242,thin=thin,burn=3000,batch=200)
    print('MCMC n=%d d=%d G=%d acc=%.2f EXraw=%.4f+-%.4f EXpf=%.4f  %.0fs'%(n,d,G,r['acc'],r['EXraw'],r['sem_raw'],r['EXpf'],time.time()-t0),flush=True)
