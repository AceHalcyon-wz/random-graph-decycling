import sys, random, itertools, math, time
sys.stdout.reconfigure(encoding='utf-8')
sys.setrecursionlimit(100000)
sys.path.insert(0,'research')
from r1655_enum import count_x, rand_reg_simple
from r1666_mcmc import chain

def brute(adj,n,m):
    c=0
    for S in itertools.combinations(range(n),m):
        mask=0
        for v in S: mask|=1<<v
        ok=True
        for v in S:
            if adj[v]&mask: ok=False; break
        if ok: c+=1
    return c
rng=random.Random(31)
n,d=15,6
adj=rand_reg_simple(n,d,rng)
for m in (4,5,6):
    a=count_x(adj,n,m)[0]; b=brute(adj,n,m)
    print('brute-check (6,15) m=%d DFS=%d brute=%d match=%s'%(m,a,b,a==b))

# MCMC vs rejection for subcritical m (cheap observables)
def mcmc_counts(n,d,m,seed,thin,burn,G):
    rng=random.Random(seed)
    adj=rand_reg_simple(n,d,rng)
    from r1666_mcmc import edge_list, swap_step
    edges=edge_list(adj,n)
    for _ in range(burn): swap_step(adj,edges,rng)
    s=0; s2=0.0
    for g in range(G):
        for _ in range(thin): swap_step(adj,edges,rng)
        x=count_x(adj,n,m)[0]; s+=x; s2+=x*x
    mu=s/G; return mu, math.sqrt(max(s2/G-mu*mu,0)/G)

for (n_,d_,G_,thin_) in [(15,6,40000,50),(16,5,20000,50),(20,6,30000,50)]:
    t0=time.time()
    for m in ([4,5,6] if d_==6 else [5,6,7]):
        mu,se=mcmc_counts(n_,d_,m,seed=77+m,thin=thin_,burn=3000,G=G_)
        print('MCMC (%d,%d) m=%d  E[X_m]=%.5f +- %.5f'%(d_,n_,m,mu,se))
    print('  %.0fs'%(time.time()-t0))
