import sys, json, time, math, random
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1655_enum import rand_reg_simple, count_x
out=[]
for (n,d,G) in [(40,5,2000),(48,5,900),(56,5,260)]:
    t0=time.time(); k=(d*n)//(2*d-2); m=n-k
    rng=random.Random(2000+n)
    hist={}
    for g in range(G):
        adj=rand_reg_simple(n,d,rng); xr,xp=count_x(adj,n,m)
        hist[(xr,xp)]=hist.get((xr,xp),0)+1
    Gt=sum(hist.values())
    def mom(i,j): return sum(c*(xr**i)*(xp**j) for (xr,xp),c in hist.items())/Gt
    a1=mom(1,0); a01=mom(0,1); a2=mom(2,0); a02=mom(0,2)
    rec=dict(n=n,d=d,m=m,G=Gt,EXraw=a1,sem_raw=math.sqrt(max(a2-a1*a1,0)/Gt),
             EXpf=a01,sem_pf=math.sqrt(max(a02-a01*a01,0)/Gt),seconds=time.time()-t0,
             hist={"%d,%d"%k_:v for k_,v in sorted(hist.items())})
    out.append(rec)
    print('d=%d n=%d G=%d EXraw=%.4f+-%.4f EXpf=%.4f+-%.4f  %.1fs'%(d,n,Gt,a1,rec['sem_raw'],a01,rec['sem_pf'],rec['seconds']))
    json.dump(out,open('logs/r1663_bign.json','w'),indent=1)
