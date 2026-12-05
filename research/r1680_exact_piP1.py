import sys, math, json
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cnt_deg, cross_count, log_dfact, p_CM

def dfact_float(mm):
    return math.exp(log_dfact(mm))

def pi_exact_float(d,n):
    Ntot=cnt_deg((d,)*n)
    # pi = Ntot*(d!)^n/(dn-1)!!
    lg=math.log(Ntot)+n*math.lgamma(d+1)
    # ln (dn-1)!! = lgamma(dn+1)-0.5*dn*ln2-lgamma(dn/2+1)
    lgd=math.lgamma(d*n+1)-0.5*d*n*math.log(2)-math.lgamma(d*n/2+1)
    return math.exp(lg-lgd)

out={}
for (d,n) in [(3,8),(3,12),(3,16),(3,20),(3,24),(3,28),(4,12),(4,15),(4,18),(4,21),(4,24),(4,27),(4,30),(5,16),(5,24)]:
    k=(d*n)//(2*d-2); m=n-k
    try:
        Ntot=cnt_deg((d,)*n)
    except Exception as e:
        print(d,n,'cntfail',e); continue
    R=None
    try:
        lgp=log_dfact(d*n-d*m)-log_dfact(d*n)
        lgk=math.lgamma(d*k+1)-math.lgamma(d*k-d*m+1)
        lnp=lgk+lgp
        Ecm=math.comb(n,m)*math.exp(lnp)
        Nc=cross_count(d,n,m)
        Es=math.comb(n,m)*Nc/Ntot
        R=Es/Ecm
        pi=pi_exact_float(d,n)
        P1=R*pi
        out[(d,n)]=dict(d=d,n=n,m=m,pi=pi,P1=P1,R=R,lnpi=-math.log(pi),lnP1=-math.log(P1))
        print('d=%d n=%2d m=%d R=%.6f  pi=%.8f -lnpi=%.6f  P1=%.8f -lnP1=%.6f'%(d,n,m,R,pi,-math.log(pi),P1,-math.log(P1)))
    except Exception as e:
        print(d,n,'fail',type(e).__name__,e)
json.dump({'%d,%d'%k:v for k,v in out.items()},open('logs/r1680_exact_piP1.json','w'),indent=1)
# fits
def fit(pts):
    # a+b/n  via least squares on (1,1/n)
    import statistics
    xs=[1.0/n for (n,y) in pts]; ys=[y for (n,y) in pts]
    N=len(xs); mx=sum(xs)/N; my=sum(ys)/N
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    b=sxy/sxx; a=my-b*mx
    return a,b
for d in (3,4):
    pts_pi=[(n,v['lnpi']) for (dd,n),v in out.items() if dd==d]
    pts_P1=[(n,v['lnP1']) for (dd,n),v in out.items() if dd==d]
    for name,pts,pred in (('pi',pts_pi,3.75 if d==4 else 2.0),('P1',pts_P1,3.5625 if d==4 else 16/9)):
        if len(pts)>=3:
            pts2=sorted(pts)[-4:]
            a,b=fit(pts2)
            print('d=%d %s: a=%.5f b=%.3f (points %s) pred=%.5f'%(d,name,a,b,[p[0] for p in pts2],pred))
print('lamCM 3.75 | lamcond4 3.5625 | Rinf4 = exp(3.75-3.5625)=%.6f'%math.exp(3.75-3.5625))
