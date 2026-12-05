import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
from math import lgamma, log, exp
def log_dfact(m):
    assert m%2==0 and m>=2
    return lgamma(m+1)-0.5*m*log(2.0)-lgamma(m//2+1)
def EXm_CM(d,n,m):
    dm=d*m; dk=d*(n-m)
    lnp=(lgamma(dk+1)-lgamma(dk-dm+1))+log_dfact(dk-dm)-log_dfact(d*n)
    return exp(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1)+lnp)
out={}
for (d,n) in [(6,15),(6,20),(5,16),(5,24)]:
    k=(d*n)//(2*d-2); mt=n-k
    tab={}
    for m in range(2,mt+1):
        tab[m]=EXm_CM(d,n,m)
    out['%d_%d'%(d,n)]=dict(k=k,mt=mt,tab=tab)
    print('d=%d n=%d k=%d m*=%d  E_CM[X_m]: '%(d,n,k,mt)+', '.join('m=%d:%.5g'%(m,v) for m,v in tab.items()))
json.dump(out,open('logs/r1670_theory_m.json','w'),indent=1)
