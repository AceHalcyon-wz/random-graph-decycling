import sys, random, math
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
import r1655_theory as T
def rand_cm(n,d,rng):
    stubs=[v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    adj=[0]*n; loops=0
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v: loops|=1<<u
        else:
            adj[u]|=1<<v; adj[v]|=1<<u
    return adj, loops
def count_ind(adj,loops,n,m):
    ok=((1<<n)-1)&~loops   # vertices eligible (no self-loop)
    full=ok; c=0
    def rec(cnt,cand):
        nonlocal c
        if cnt==m: c+=1; return
        if cnt+bin(cand).count('1')<m: return
        cc=cand
        while cc:
            b=cc&-cc; v=b.bit_length()-1; cc^=b
            rec(cnt+1, cc&~adj[v])
    rec(0,full)
    return c
for (n,d,G) in [(16,5,20000),(24,5,20000),(15,6,40000),(12,4,20000),(18,4,20000)]:
    k=(d*n)//(2*d-2); m=n-k
    rng=random.Random(4242+n)
    s=0; s2=0.0
    for _ in range(G):
        a,L=rand_cm(n,d,rng); x=count_ind(a,L,n,m); s+=x; s2+=x*x
    mean=s/G; var=s2/G-mean*mean
    pred=T.EX_CM(d,n)
    print('d=%d n=%d m=%d  CM sampled E=%.5f +- %.5f  exact=%.5f  ratio=%.4f  ratio_raw=%.2f'%(
        d,n,m,mean,math.sqrt(max(var,0)/G),pred,mean/pred,(s2/G)/(mean*mean)-1))
