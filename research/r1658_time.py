import sys, time, random
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1655_enum import rand_reg_simple, count_x
rng=random.Random(11)
for (n,d) in [(48,5),(56,5),(15,6),(20,6),(25,6),(30,6),(32,5)]:
    m=n-(d*n)//(2*d-2)
    ts=[]; xs=[]
    for _ in range(3):
        adj=rand_reg_simple(n,d,rng)
        t0=time.time(); xr,xp=count_x(adj,n,m); ts.append(time.time()-t0); xs.append((xr,xp))
    print('(n=%d,d=%d,m=%d) X=%s  time=%.3fs'%(n,d,m,xs,sum(ts)/3))
