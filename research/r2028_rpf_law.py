# -*- coding: utf-8 -*-
# r2028_rpf_law.py : R^pf = J/(U pi) 的解析形式与 R1651 界的可用域
import math
pi=[0.014839,0.016155,0.017240]; U=[0.48720,0.36662,0.27392]
J=[0.013846,0.012341,0.010055]; Sb=[0.0083357,0.0056258,0.0034604]
ns=[12,15,18]; rraw=[1.675295,1.703679,1.726943]
Rpf=[J[i]/(U[i]*pi[i]) for i in range(3)]
phi=[pi[i]*Sb[i]/J[i]**2 for i in range(3)]
print('n   Rpf     phi     ratio_simple=ratio_raw*phi  1/(pi Rpf^2)')
for i,n in enumerate(ns):
    print('%3d %7.4f %7.4f   %8.5f            %8.3f'%(n,Rpf[i],phi[i],rraw[i]*phi[i],1.0/(pi[i]*Rpf[i]**2)))
delta=-0.00519; alpha=0.25
# 拟合 C'
C=[math.exp(math.log(Rpf[i])-delta*ns[i]-alpha*math.log(ns[i])) for i in range(3)]
print('C prime per point:',['%.4f'%c for c in C],'mean %.4f'%(sum(C)/3))
Cbar=sum(C)/3
for n in [12,15,18,30,48,60,100,150,200,300,500,1000]:
    R=math.exp(delta*n)*n**alpha*Cbar
    print('n=%4d R^pf=%.4f  pi_inf*R^2=%.5f  1/(piR^2)=%8.3f  bound=2/(piR^2)=%8.2f'%(
        n,R,math.exp(-3.75)*R*R,1.0/(math.exp(-3.75)*R*R),2.0/(math.exp(-3.75)*R*R)))
# 峰值与过零点
nstar=-alpha/delta
print('peak at n*=%.1f  R=%.4f'%(nstar,math.exp(delta*nstar)*nstar**alpha*Cbar))
lo,hi=20.0,5000.0
for _ in range(200):
    mid=(lo+hi)/2
    if math.exp(delta*mid)*mid**alpha*Cbar>1.0: lo=mid
    else: hi=mid
print('R^pf crosses 1 at n=%.1f'%lo)
