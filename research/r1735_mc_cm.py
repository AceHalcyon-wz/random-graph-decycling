
import sys,random,itertools
sys.stdout.reconfigure(encoding='utf-8')
def cm_pairing(n,d,rng):
    stubs=[v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    adj=[set() for _ in range(n)]
    for i in range(0,len(stubs),2):
        a,b=stubs[i],stubs[i+1]
        adj[a].add(b); adj[b].add(a)
    return adj
def count_indep(adj,n,m):
    cnt=0
    for B in itertools.combinations(range(n),m):
        s=set(B)
        if all(not (adj[v]&s) for v in B): cnt+=1
    return cnt
rng=random.Random(4242); d=4
for n in (12,15,18):
    m=n//3; G=600
    Xs=[count_indep(cm_pairing(n,d,rng),n,m) for _ in range(G)]
    EX=sum(Xs)/G; EX2=sum(x*x for x in Xs)/G
    print('CM multigraph MC: n=%d m=%d G=%d E[X]=%.3f ratio=%.5f'%(n,m,G,EX,EX2/EX**2))
