import numpy as np, math
c4=0.17441604792151555; c3=0.34657359027997264
d4=[(24,0.400825),(48,0.315353),(96,0.265258),(192,0.234858),(384,0.215651),(768,0.203057),(1152,0.197695),(1536,0.194550),(1920,0.192422),(2400,0.190529)]
d3=[(32,0.522146),(64,0.469797),(128,0.434317),(256,0.409594),(512,0.392024),(768,0.384141),(1024,0.379392),(1536,0.373694),(2048,0.370256),(3072,0.366129)]
def fit(data,c,label,nmin=0):
    pts=[(n,rate*n) for n,rate in data if n>=nmin]
    X=np.array([math.log(n) for n,_ in pts]); Y=np.array([y-c*n for n,y in pts])
    A=np.vstack([-X, np.ones_like(X)]).T
    coef,_,_,_=np.linalg.lstsq(A,Y,rcond=None)
    r=Y-A@coef
    print('%-40s a=%.4f b=%.4f rms=%.4f  (%d pts, nmin=%d)'%(label,coef[0],coef[1],np.sqrt((r**2).mean()),len(pts),nmin))
    return coef
fit(d4,c4,'d4 c fixed, all')
fit(d4,c4,'d4 c fixed, n>=192',192)
fit(d4,c4,'d4 c fixed, n>=768',768)
fit(d3,c3,'d3 c fixed, n>=512',512)
print()
# free c and a
def fit2(data,label,nmin=0):
    pts=[(n,rate*n) for n,rate in data if n>=nmin]
    n=np.array([p[0] for p in pts],float); y=np.array([p[1] for p in pts])
    A=np.vstack([n, -np.log(n), np.ones_like(n)]).T
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    r=y-A@coef
    print('%-40s c=%.6f a=%.4f b=%.3f rms=%.4f'%(label,coef[0],coef[1],coef[2],np.sqrt((r**2).mean())))
fit2(d4,'d4 free c,a (all)')
fit2(d4,'d4 free c,a (n>=192)',192)
fit2(d3,'d3 free c,a (n>=512)',512)
print()
print('theory: c4=%.9f c3=%.9f'%(c4,c3))
