# research/r2079_Qdelta.py : reproduce R1690 delta fit, then drop heavy-tail points
import math
dat=[(12,1.9256,0.0625,293),(15,2.0174,0.0565,299),(18,2.0624,0.0509,199),(21,2.1162,0.0438,99),
     (24,2.1536,0.0430,59),(30,2.2273,0.0376,40),(36,2.2785,0.0385,24),
     (39,2.0987,0.0536,14),(42,2.1639,0.1122,10),(45,2.2222,0.0303,8),(48,2.3763,0.0250,6)]
def fitdelta(rows,label,alpha=0.25):
    ys=[math.log(Q)-alpha*math.log(n) for n,Q,rm1,G in rows]
    xs=[n for n,Q,rm1,G in rows]
    w=[1.0/(math.sqrt(rm1)/math.sqrt(G))**2 for n,Q,rm1,G in rows]
    S0=sum(w); S1=sum(w[i]*xs[i] for i in range(len(rows))); S11=sum(w[i]*xs[i]**2 for i in range(len(rows)))
    T0=sum(w[i]*ys[i] for i in range(len(rows))); T1=sum(w[i]*ys[i]*xs[i] for i in range(len(rows)))
    det=S0*S11-S1*S1
    a=(T0*S11-T1*S1)/det; d=(S0*T1-S1*T0)/det
    c2=sum(w[i]*(ys[i]-a-d*xs[i])**2 for i in range(len(rows)))
    sea=math.sqrt(S11/det); sed=math.sqrt(S0/det)
    print('%-28s a=%.4f+-%.4f  delta=%+.5f+-%.5f  chi2=%.2f/%d'%(label,a,sea,d,sed,c2,len(rows)-2))
    return d,sed,c2
fitdelta(dat,'all 11 (R1690 reproduction)')
fitdelta([r for r in dat if r[0]<=36],'n<=36 only (7 pts)')
fitdelta([r for r in dat if r[0]<=36 or r[0]==48],'n<=36 plus n=48 (8 pts)')
fitdelta([r for r in dat if r[0] in (39,42,45,48)],'n>=39 only (4 pts)')
print()
print('monotonicity check of Q: ', [Q for n,Q,_,_ in dat])
print('Q(39)/Q(36)=%.4f  Q(42)/Q(39)=%.4f  Q(45)/Q(42)=%.4f  Q(48)/Q(45)=%.4f'%(2.0987/2.2785,2.1639/2.0987,2.2222/2.1639,2.3763/2.2222))
print()
# predicted delta=0 test with alpha=0.25 fixed: chi2 of model lnQ=a+0.25 ln n
for rows,label in [(dat,'all 11'),([r for r in dat if r[0]<=36],'n<=36'),([r for r in dat if r[0]<=36 or r[0]==48],'n<=36+48')]:
    ys=[math.log(Q)-0.25*math.log(n) for n,Q,rm1,G in rows]
    w=[1.0/(math.sqrt(rm1)/math.sqrt(G))**2 for n,Q,rm1,G in rows]
    a=sum(w[i]*ys[i] for i in range(len(rows)))/sum(w)
    c2=sum(w[i]*(ys[i]-a)**2 for i in range(len(rows)))
    print('(A) alpha=0.25 fixed, delta=0: %-10s a=%.4f chi2=%.2f/%d'%(label,a,c2,len(rows)-1))
