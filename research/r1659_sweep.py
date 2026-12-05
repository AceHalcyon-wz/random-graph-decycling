import sys, json, time, math, random
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1655_enum import rand_reg_simple, count_x

def moments(hist):
    # hist: {(xr,xp): count}
    G=sum(hist.values())
    def m(i,j):
        return sum(c*(xr**i)*(xp**j) for (xr,xp),c in hist.items())/G
    return G, m(1,0), m(2,0), m(1,1), m(0,1), m(0,2)

def ratio_se(hist):
    G,a1,a2,a11,a01,a02=moments(hist)
    v1=a2-a1*a1; v2=a02-a01*a01; c12=a11-a1*a01
    r=(a2-1)/a1 if False else a2/(a1*a1)-1.0
    # delta for f = a2/a1^2
    f=a2/(a1*a1)
    sd_f=math.sqrt(v1/G*(2*f/a1)**2 + 0)  # placeholder
    return r

points=[(16,5,6000),(24,5,3000),(32,5,1500),(40,5,600),(48,5,250),
        (15,6,60000),(20,6,100000),(25,6,100000),(30,6,60000)]
out=[]
for (n,d,G) in points:
    t0=time.time()
    k=(d*n)//(2*d-2); m=n-k
    rng=random.Random(1000+n*7+d)
    hist={}
    for g in range(G):
        adj=rand_reg_simple(n,d,rng)
        xr,xp=count_x(adj,n,m)
        hist[(xr,xp)]=hist.get((xr,xp),0)+1
    Gt=sum(hist.values())
    def mom(i,j):
        return sum(c*(xr**i)*(xp**j) for (xr,xp),c in hist.items())/Gt
    a1=mom(1,0); a2=mom(2,0); a01=mom(0,1); a02=mom(0,2); a11=mom(1,1)
    v1=a2-a1*a1; v01=a02-a01*a01; c1p=a11-a1*a01
    rraw=a2/(a1*a1)-1.0
    # delta-method SE for rraw = a2/a1^2 - 1
    se_rraw=math.sqrt(max(v1,0.0)/Gt*(2*(a2/a1**3))**2 - 0.0)
    # proper: Var(a2/a1^2): d f/d a2 = 1/a1^2 ; d f/d a1 = -2 a2/a1^3 ; Var(a2)=mu4-mu2^2 (4th moment)
    a3=mom(3,0); a4=mom(4,0)
    varA2=a4-a2*a2; covA1A2=a3-a1*a2
    df2=1.0/a1**2; df1=-2*a2/a1**3
    varF=(df2**2*varA2+df1**2*v1+2*df2*df1*covA1A2)/Gt
    se_rraw=math.sqrt(max(varF,0.0))
    # pf ratio: a02/(a01^2)-1
    rpf=(a02/(a01*a01)-1.0) if a01>0 else float('nan')
    rec=dict(n=n,d=d,m=m,G=Gt,EXraw=a1,sem_raw=math.sqrt(max(v1,0)/Gt),EXpf=a01,sem_pf=math.sqrt(max(v01,0)/Gt),
             ratio_raw=rraw,se_ratio_raw=se_rraw,ratio_pf=rpf,EXraw2=a2,EXpf2=a02,EXrawpf=a11,
             hist={"%d,%d"%k_:v for k_,v in sorted(hist.items())}, seconds=time.time()-t0)
    out.append(rec)
    json.dump(out,open('logs/r1659_sweep.json','w'),indent=1)
    print('d=%d n=%d m=%d G=%d EXraw=%.4f+-%.4f EXpf=%.4f+-%.4f ratio_raw=%.3f+-%.3f ratio_pf=%.3f  %.1fs'%(
        d,n,m,Gt,a1,rec['sem_raw'],a01,rec['sem_pf'],rraw,se_rraw,rpf,rec['seconds']))
    json.dump(out,open('logs/r1659_sweep.json','w'),indent=1)
print('done')
