import sys, random, math, time, json
sys.stdout.reconfigure(encoding='utf-8')
sys.setrecursionlimit(100000)
sys.path.insert(0,'research')
from r1655_enum import count_x

def rand_reg_reject(n,d,rng,tries=4000000):
    N=n*d
    for _ in range(tries):
        stubs=[v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        adj=[0]*n; ok=True
        for i in range(0,N,2):
            u,v=stubs[i],stubs[i+1]
            if u==v or (adj[u]>>v)&1:
                ok=False; break
            adj[u]|=1<<v; adj[v]|=1<<u
        if ok: return adj
    raise RuntimeError('reject too long')

def edge_list(adj,n):
    E=[]
    for u in range(n):
        m=adj[u]>>(u+1)
        while m:
            b=m&-m; v=(b.bit_length()-1)+u+1; m^=b
            E.append((u,v))
    return E

def swap_step(adj,edges,rng):
    ne=len(edges)
    i=rng.randrange(ne); j=rng.randrange(ne)
    if i==j: return False
    if i>j: i,j=j,i
    a,b=edges[i]; c,d=edges[j]
    if len({a,b,c,d})<4: return False
    if rng.random()<0.5: c,d=d,c
    # new edges (a,c),(b,d)
    if (adj[a]>>c)&1 or (adj[b]>>d)&1: return False
    # apply
    adj[a]^=1<<b; adj[b]^=1<<a; adj[c]^=1<<d; adj[d]^=1<<c
    adj[a]|=1<<c; adj[c]|=1<<a; adj[b]|=1<<d; adj[d]|=1<<b
    edges[i]=(a,c); edges[j]=(b,d)
    return True

def chain(n,d,G,seed,thin=100,burn=2000,batch=200):
    rng=random.Random(seed)
    adj=rand_reg_reject(n,d,rng)
    edges=edge_list(adj,n)
    k=(d*n)//(2*d-2); m=n-k
    for _ in range(burn):
        swap_step(adj,edges,rng)
    xs=[]; acc=0; tot=0
    for g in range(G):
        for _ in range(thin):
            tot+=1
            if swap_step(adj,edges,rng): acc+=1
        xs.append(count_x(adj,n,m))
    G2=len(xs)
    arr=[(x[0],x[1]) for x in xs]
    def stat(vals):
        mu=sum(vals)/len(vals); var=sum((v-mu)**2 for v in vals)/max(len(vals)-1,1)
        return mu, var
    mr=stat([a for a,b in arr]); mp=stat([b for a,b in arr])
    # batch means
    nb=G2//batch; bm_r=[]; bm_p=[]
    for i in range(nb):
        seg=arr[i*batch:(i+1)*batch]
        bm_r.append(sum(a for a,b in seg)/batch); bm_p.append(sum(b for a,b in seg)/batch)
    def bse(bm):
        mu=sum(bm)/len(bm); v=sum((x-mu)**2 for x in bm)/(len(bm)-1)
        return math.sqrt(v/len(bm))
    return dict(n=n,d=d,m=m,k=k,G=G2,thin=thin,burn=burn,acc=acc/tot,
                EXraw=mr[0],sem_raw=bse(bm_r),EXpf=mp[0],sem_pf=bse(bm_p),
                var_raw=mr[1],var_pf=mp[1],nbatch=nb)

if __name__=='__main__':
    tests=[(16,5,3000,60,2000,200),(12,4,3000,60,2000,200)]
    for (n,d,G,thin,burn,batch) in tests:
        t0=time.time(); r=chain(n,d,G,seed=99,thin=thin,burn=burn,batch=batch)
        print('n=%d d=%d G=%d thin=%d acc=%.2f EXraw=%.4f+-%.4f EXpf=%.4f+-%.4f  %.1fs'%(
            n,d,r['G'],thin,r['acc'],r['EXraw'],r['sem_raw'],r['EXpf'],r['sem_pf'],time.time()-t0))
