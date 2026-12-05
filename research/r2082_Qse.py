import numpy as np, math
dat=[(12,1.9256,0.0625,293),(15,2.0174,0.0565,299),(18,2.0624,0.0509,199),(21,2.1162,0.0438,99),
     (24,2.1536,0.0430,59),(30,2.2273,0.0376,40),(36,2.2785,0.0385,24),(48,2.3763,0.0250,6)]
rows=[r for r in dat if r[0]<=36]+[r for r in dat if r[0]==48]
n=np.array([r[0] for r in rows],float); y=np.log([r[1] for r in rows])
w=np.array([r[3]/r[2] for r in rows])
A=np.vstack([np.ones_like(n), n**-0.5]).T
Aw=A*np.sqrt(w)[:,None]; yw=y*np.sqrt(w)
coef,_,_,_=np.linalg.lstsq(Aw,yw,rcond=None)
r=yw-Aw@coef; c2=float((r**2).sum()); dof=len(n)-2
cov=(c2/dof)*np.linalg.inv(A.T@(A*w[:,None])); se=np.sqrt(np.diag(cov))
print('8pt fit lnQ = a + b n^-1/2: a=%.4f+-%.4f b=%.4f+-%.4f chi2=%.2f/%d Qinf=%.4f'%(coef[0],se[0],coef[1],se[1],c2,dof,math.exp(coef[0])))
print('Qinf err: %.4f'%(math.exp(coef[0])*se[0]))
# individual predictions
for r0 in rows:
    nn=r0[0]
    print('  n=%2d lnQ=%.5f pred=%.5f'%(nn,math.log(r0[1]),coef[0]+coef[1]*nn**-0.5))
# also the biased delta model for comparison on same rows
A2=np.vstack([np.ones_like(n), -n, 0.25*np.log(n)]).T
A2w=A2*np.sqrt(w)[:,None]
c2b,_,_,_=np.linalg.lstsq(A2w,yw,rcond=None)
rb=yw-A2w@c2b; chi=float((rb**2).sum()); dofb=len(n)-3
cov2=(chi/dofb)*np.linalg.inv(A2.T@(A2*w[:,None])); se2=np.sqrt(np.diag(cov2))
print('same 8 pts, R1690 model: a=%.4f d=%.5f+-%.5f alpha=%.3f chi2=%.2f/%d'%(c2b[0],c2b[1],se2[1],c2b[2],chi,dofb))
