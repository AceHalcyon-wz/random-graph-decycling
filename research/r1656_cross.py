import sys, random, itertools, json
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1655_enum import rand_reg_simple, count_x, pf_check
rng=random.Random(999)
# cross-check DFS vs brute force on (5,16),(5,24),(6,15)
for (n,d) in [(5 and 16,5),(24,5),(15,6)]:
    m = n-(d*n)//(2*d-2)
    adj=rand_reg_simple(n,d,rng)
    xr,xp=count_x(adj,n,m)
    # brute force
    br=0; bp=0
    for S in itertools.combinations(range(n),m):
        mask=0
        for v in S: mask|=1<<v
        ok=True
        for v in S:
            if adj[v]&mask: ok=False; break
        if ok:
            br+=1
            if pf_check(adj,n,mask): bp+=1
    print('n=%d d=%d m=%d  DFS=(%d,%d)  brute=(%d,%d)  MATCH=%s'%(n,d,m,xr,xp,br,bp,(xr,xp)==(br,bp)))
# more brute-force graphs for (5,16) to check mean
cnt=0; pfs=0; G=60
for g in range(G):
    adj=rand_reg_simple(16,5,rng)
    m=6; br=0; bp=0
    for S in itertools.combinations(range(16),6):
        mask=0
        for v in S: mask|=1<<v
        ok=True
        for v in S:
            if adj[v]&mask: ok=False; break
        if ok:
            br+=1
            if pf_check(adj,16,mask): bp+=1
    cnt+=br; pfs+=bp
print('brute (5,16) G=%d: E[Xraw]=%.4f E[Xpf]=%.4f'%(G,cnt/G,pfs/G))
