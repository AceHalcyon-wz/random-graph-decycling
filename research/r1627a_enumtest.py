
import time,sys
sys.path.insert(0,'research')
from r1626g_mode import Rng, sample_dregular
# variant A: current DFS (increasing index, need pruning)
def countA(n,adj,m):
    cnt=0
    def dfs(start,chosen,c):
        nonlocal cnt
        if c==m: cnt+=1; return
        need=m-c
        for v in range(start,n-need+1):
            if chosen & adj[v]: continue
            dfs(v+1, chosen|(1<<v), c+1)
    dfs(0,0,0); return cnt
# variant B: greedy-MIS bound prune
def countB(n,adj,m):
    cnt=0
    bc=int.bit_count
    def greedy_bound(avail):
        # greedy maximal independent set in induced subgraph on avail
        g=0
        while avail:
            # pick min-degree vertex in avail
            best=-1; bestd=99; tmp=avail
            while tmp:
                lb=tmp&-tmp; v=lb.bit_length()-1; tmp^=lb
                dv=bc(adj[v]&avail)
                if dv<bestd: bestd=dv; best=v
            g+=1
            avail &= ~(adj[best] | (1<<best))
        return g
    def dfs(start,chosen,c):
        nonlocal cnt
        if c==m: cnt+=1; return
        need=m-c
        avail = ((1<<n)-1) & ~((1<<start)-1)
        # remove vertices adjacent to chosen
        a2=avail; ch=chosen
        while ch:
            lb=ch&-ch; u=lb.bit_length()-1; ch^=lb
            a2 &= ~adj[u]
        if greedy_bound(a2) < need: return
        for v in range(start,n-need+1):
            if chosen & adj[v]: continue
            dfs(v+1, chosen|(1<<v), c+1)
    dfs(0,0,0); return cnt

rng=Rng(424242)
for n in (39,45,51):
    m=n-2*n//3
    e=sample_dregular(n,4,rng,800)
    adj=[0]*n
    for (a,b) in e: adj[a]|=1<<b; adj[b]|=1<<a
    t0=time.time(); a=countA(n,adj,m); t1=time.time()
    b=countB(n,adj,m); t2=time.time()
    print('n=%d m=%d A=%d (%.1fs) B=%d (%.1fs) ratio=%.1f'%(n,m,a,t1-t0,b,t2-t1,(t1-t0)/max(t2-t1,1e-9)))
