import sys, json, math
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
import r1655_theory as T
from math import exp
out=[]
for (n,d) in [(16,5),(24,5),(32,5),(40,5),(48,5),(15,6),(20,6),(25,6),(30,6)]:
    k,m,N,_=T.pars(d,n)
    lnR=sum(T.lam_cm_exact(d,n))-sum(T.lam_cond_exact(d,n))
    R=exp(lnR); ECM=T.EX_CM(d,n); U=T.U_exact(d,n)
    out.append(dict(n=n,d=d,k=k,m=m,lnR=lnR,R=R,ECM=ECM,Esimp=R*ECM,U=U,ECMpf=ECM*U,Esimp_pf=R*ECM*U))
    print('d=%d n=%2d k=%2d m=%2d R=%.5f E_CM=%.5f E_simple_pred=%.5f U=%.6f E_CM_pf=%.5f'%(d,n,k,m,R,ECM,R*ECM,U,ECM*U))
json.dump(out,open('logs/r1659_theory.json','w'),indent=1)
print('--- asymptotic ---')
for d in (5,6):
    print('d=%d R_inf=%.6f a_d=%.6f rinf=%.6f EXPO=%.6f'%(d,exp(-0.24) if d==5 else 0.329193,T.a_d(d),T.rinf(d),T.H(1-d/(2*d-2))-T.rinf(d)-T.a_d(d)))
