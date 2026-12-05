import sys
from math import log
sys.stdout.reconfigure(encoding='utf-8')
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
d=4; a=d/(2*d-2); b=1-a
n=300; tau=0.11; w=0.446667
sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
terms=[Hf(b), b*Hf(tau/b), (1-b)*Hf((b-tau)/(1-b)), 2*sig*Hf(w/sig), w*log(w)-w, rho*Hf(r/rho), r*log(r)-r, 0.5*lam*(log(lam)-1), -0.5*d*(log(d)-1)]
print(['%.6f'%v for v in terms], 'sum=%.6f'%sum(terms), 'n*sum=%.4f'%(n*sum(terms)))
