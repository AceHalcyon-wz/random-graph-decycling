import numpy as np, math
dat=[(12,1.9256,0.0625,293),(15,2.0174,0.0565,299),(18,2.0624,0.0509,199),(21,2.1162,0.0438,99),
     (24,2.1536,0.0430,59),(30,2.2273,0.0376,40),(36,2.2785,0.0385,24),
     (39,2.0987,0.0536,14),(42,2.1639,0.1122,10),(45,2.2222,0.0303,8),(48,2.3763,0.0250,6)]
def fit(rows,label):
    n=np.array([r[0] for r in rows],float); y=np.log([r[1] for r in rows])
    w=np.array([r[3]/r[2] for r in rows])            # G/rm1
    z=y-0.25*np.log(n)
    A=np.vstack([np.ones_like(n), n]).T
    Aw=A*np.sqrt(w)[:,None]; zw=z*np.sqrt(w)
    coef,_,_,_=np.linalg.lstsq(Aw,zw,rcond=None)
    r=zw-Aw@coef; c2=float((r**2).sum())
    # se
    dof=len(n)-2; s2=c2/dof
    cov=s2*np.linalg.inv(A.T@(A*w[:,None])); se=np.sqrt(np.diag(cov))
    print('%-22s a=%.4f+-%.4f  d=%+.5f+-%.5f  chi2=%.2f/%d'%(label,coef[0],se[0],coef[1],se[1],c2,len(n)-2))
fit(dat,'11 pts')
fit([r for r in dat if r[0]<=36],'7 pts')
fit([r for r in dat if r[0]<=36 or r[0]==48],'8 pts')
print()
# and the same with sd defined as sqrt(rm1)/G  (no sqrt on G) just to see sensitivity
def fit2(rows,label):
    n=np.array([r[0] for r in rows],float); y=np.log([r[1] for r in rows])
    w=np.array([r[3]**2/r[2]**2 for r in rows])
    z=y-0.25*np.log(n); A=np.vstack([np.ones_like(n), n]).T
    Aw=A*np.sqrt(w)[:,None]; zw=z*np.sqrt(w)
    coef,_,_,_=np.linalg.lstsq(Aw,zw,rcond=None)
    r=zw-Aw@coef; c2=float((r**2).sum())
    print('%-22s a=%.4f d=%+.5f chi2=%.2f/%d'%(label,coef[0],coef[1],c2,len(n)-2))
fit2(dat,'11 pts (alt w)')
print()
# unweighted
n=np.array([r[0] for r in dat],float); y=np.log([r[1] for r in dat]); z=y-0.25*np.log(n)
A=np.vstack([np.ones_like(n), n]).T
coef,_,_,_=np.linalg.lstsq(A,z,rcond=None)
r=A@coef-z
print('unweighted 11: a=%.4f d=%+.5f rms=%.4f'%(coef[0],coef[1],np.sqrt((r**2).mean())))
