import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np
from scipy.optimize import minimize
from decycling.graphthy.mathcore import analytic_core, pois

c=3; K=120
ac=analytic_core(c); lam=ac["lam"]; n2=ac["n2"]; r=ac["r"]
pi=pois(lam,K); pi[0]=pi[1]=0.0
d=np.arange(K+1,dtype=float); dbar=float((d*pi).sum()); rc=r/n2
idx=np.arange(2,K+1)
def g(x):
    return float((pi[idx]*(idx-1)*x).sum()) - float((pi[idx]*idx*x).sum())**2/(2*dbar)
def obj(x): return float((pi[idx]*x).sum())
x0=np.full(len(idx),0.5)
res=minimize(obj,x0,bounds=[(0,1)]*len(idx),constraints={'type':'ineq','fun':lambda x: g(x)-rc},method='SLSQP',options={'maxiter':5000,'ftol':1e-16})
x=res.x
print("success",res.success,"obj(per-core)=",res.fun)
print("constraint g-rc =", g(x)-rc, " (rc=",rc,")")
# 解的支撑结构
top = sorted(zip(idx, x), key=lambda t:-t[1])[:12]
print("top x by degree:", [(int(i), round(v,3)) for i,v in top])
print("g(x)=",g(x))
# 检查一个纯度高顶点解: x=1 for d>=J
for J in [30,40,50,60,80]:
    xx=np.zeros(len(idx)); xx[idx>=J]=1
    print(f"J={J}: obj={obj(xx):.4f} g={g(xx):.4f} (need rc={rc:.4f})")
