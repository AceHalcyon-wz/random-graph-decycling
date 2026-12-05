import math
from math import log, sqrt
import itertools
# Q(n) = E X_pf^simple / E X_pf^CM  (R1688/R1690 numbers)
Q4=[(12,1.9256),(15,2.0174),(18,2.0624),(21,2.1162),(24,2.1536),(30,2.2273),(36,2.2785),(48,2.3763)]
def fit(model,pts,p0,iter=200000):
    # crude Nelder-Mead-free: grid/coordinate descent + analytic where possible
    import math
    def sse(par):
        return sum((model(n,*par)-v)**2 for n,v in pts)
    par=list(p0); best=sse(par)
    step=[0.05]*len(par)
    for _ in range(20000):
        improved=False
        for j in range(len(par)):
            for sgn in (1,-1):
                cand=par[:]; cand[j]+=sgn*step[j]
                c=sse(cand)
                if c<best-1e-18:
                    par=cand; best=c; improved=True
                    break
        if not improved:
            step=[s*0.7 for s in step]
            if max(step)<1e-10: break
    return par,best
# model 1: ln Q = a + b/sqrt(n)
m1=lambda n,a,b: a+b/sqrt(n)
p1,s1=fit(m1,Q4,[0.6,0.6])
# model 2: ln Q = a + b/sqrt(n) + c/n
m2=lambda n,a,b,c: a+b/sqrt(n)+c/n
p2,s2=fit(m2,Q4,[0.6,0.7,0.0])
# model 3 (R1690 model, delta free, alpha=1/4): ln Q = a - d*n + 0.25 ln n
m3=lambda n,a,d: a-d*n+0.25*log(n)
p3,s3=fit(m3,Q4,[0.1,0.005])
# model 4: R1690 with delta=0: ln Q = a + 0.25 ln n  (equivalently Q ~ const n^{1/4})
m4=lambda n,a: a+0.25*log(n)
p4,s4=fit(m4,Q4,[0.5])
print('Q4 pts:',Q4)
print('fit lnQ = a + b/sqrt(n):        a=%.5f b=%.5f rms=%.5f'%(p1[0],p1[1],sqrt(s1/len(Q4))))
print('fit lnQ = a + b/sqrt(n) + c/n:  a=%.5f b=%.5f c=%.5f rms=%.5f'%(p2[0],p2[1],p2[2],sqrt(s2/len(Q4))))
print('fit lnQ = a - d n + 0.25 ln n:  a=%.5f d=%.6f rms=%.5f'%(p3[0],p3[1],sqrt(s3/len(Q4))))
print('fit lnQ = a + 0.25 ln n:        a=%.5f rms=%.5f'%(p4[0],sqrt(s4/len(Q4))))
print()
print('residuals: n, lnQ obs, m1, m2, m4')
for n,v in Q4:
    print('  %2d  %8.5f  %8.5f %8.5f %8.5f'%(n,log(v),m1(n,*p1),m2(n,*p2),m4(n,*p4)))
print()
# also d=3? use R1688(iv) had only d4. Print predicted Q_inf for m1 (a) and implied h difference
print('m1 limit Q_inf = exp(a) = %.4f ; m2 limit = exp(%.4f)=%.4f'%(math.exp(p1[0]),p2[0],math.exp(p2[0])))
# h_pf implied by m2: since ln Q = ln(EX_simple/EX_CM) = (h-c4)n + (const + ...) => slope term = 0 => h=c4
print()
print('R1690 model gives delta = %.6f (their -0.00519); with delta fixed 0 rms=%.5f'%(p3[1],sqrt(s4/len(Q4))))
