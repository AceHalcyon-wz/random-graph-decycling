import numpy as np
from math import log, sqrt, exp
Q=[(12,1.9256),(15,2.0174),(18,2.0624),(21,2.1162),(24,2.1536),(30,2.2273),(36,2.2785),(48,2.3763)]
n=np.array([a for a,_ in Q]); y=np.array([log(b) for _,b in Q])
def ls(cols,names):
    A=np.vstack(cols).T
    coef,res,rank,sv=np.linalg.lstsq(A,y,rcond=None)
    pred=A@coef; r=y-pred
    rss=float((r**2).sum()); k=len(cols); N=len(y)
    return coef, sqrt(rss/N), list(zip(n,r/pred))
models={
 'a + b/sqrt(n)': [np.ones_like(n,dtype=float), 1/np.sqrt(n)],
 'a + b/sqrt(n) + c/n': [np.ones_like(n,dtype=float), 1/np.sqrt(n), 1/n],
 'a + b/n': [np.ones_like(n,dtype=float), 1/n],
 'a - d n + 0.25 ln n': [np.ones_like(n,dtype=float), -n, 0.25*np.log(n)],
 'a + 0.25 ln n': [np.ones_like(n,dtype=float), 0.25*np.log(n)],
 'a - d n': [np.ones_like(n,dtype=float), -n],
}
for name,cols in models.items():
    coef,rms,rel=ls(cols,name)
    print('%-24s coef=%s  rms(ln)=%.5f'%(name, np.array2string(coef,precision=5), rms))
print()
# delta estimate with alpha fixed 1/4, delta free: report both LS and its standard error
A=np.vstack([np.ones_like(n,dtype=float), -n, 0.25*np.log(n)]).T
coef,res,rank,sv=np.linalg.lstsq(A,y,rcond=None)
pred=A@coef; r=y-pred; rss=float((r**2).sum()); dof=len(y)-3
s2=rss/dof
cov=s2*np.linalg.inv(A.T@A)
print('alpha=0.25 fixed, delta free: ', coef, ' se=', np.sqrt(np.diag(cov)), ' rms=',sqrt(rss/len(y)))
# same for d=3? no data
print()
print('Q values:', [b for _,b in Q])
print('ln Q diff step: ', [round(log(Q[i+1][1])-log(Q[i][1]),5) for i in range(len(Q)-1)])
