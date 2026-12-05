import sys, time, random
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1655_enum import rand_reg_simple, count_x
rng=random.Random(5)
for (n,d) in [(32,5),(40,5)]:
    m=n-(d*n)//(2*d-2)
    adj=rand_reg_simple(n,d,rng)
    t=time.time(); xr,xp=count_x(adj,n,m); el=time.time()-t
    print('(n=%d,d=%d,m=%d) X=(%d,%d) time=%.2fs'%(n,d,m,xr,xp,el))
