
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
U={12:0.4894,15:0.3668,18:0.2749,21:0.2030,24:0.1492,27:0.1103,30:0.0799,36:0.0424,42:0.0223,48:0.0118,60:0.0033}
ns=sorted(U); y=[math.log(U[n]) for n in ns]
def fit(pairs):
    # least squares y = a*x + b
    N=len(pairs); sx=sum(p[0] for p in pairs); sy=sum(p[1] for p in pairs)
    sxx=sum(p[0]*p[0] for p in pairs); sxy=sum(p[0]*p[1] for p in pairs)
    den=N*sxx-sx*sx; a=(N*sxy-sx*sy)/den; b=(sy-a*sx)/N
    res=[p[1]-(a*p[0]+b) for p in pairs]
    return a,b,max(abs(r) for r in res),math.sqrt(sum(r*r for r in res)/(N-2))
print('two-param lnU = -a n + c, all n:', fit(list(zip(ns,y))))
print('n>=18:', fit([(n,math.log(U[n])) for n in ns if n>=18]))
print('n>=24:', fit([(n,math.log(U[n])) for n in ns if n>=24]))
print('n>=30:', fit([(n,math.log(U[n])) for n in ns if n>=30]))
print('36..60 slope:', (y[-1]-y[ns.index(36)])/(60-36))
# 1/n extrapolation of lnU/n
r=[(1.0/n, math.log(U[n])/n) for n in ns]
print('lnU/n vs 1/n:', fit(r))
print('lnU/n vs 1/n n>=24:', fit([(1.0/n, math.log(U[n])/n) for n in ns if n>=24]))
print('a_est from extrapolation', -fit(r)[1])
print('H(b)-a =', 0.287682072 - 0.1063)
