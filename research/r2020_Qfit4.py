# -*- coding: utf-8 -*-
# r2020_Qfit4.py : fit(B) 的残差与子样本稳健性
import math
dat=[(12,1.9256,0.0625,293),(15,2.0174,0.0565,299),(18,2.0624,0.0509,199),(21,2.1162,0.0438,99),
     (24,2.1536,0.0430,59),(30,2.2273,0.0376,40),(36,2.2785,0.0385,24),
     (39,2.0987,0.0536,14),(42,2.1639,0.1122,10),(45,2.2222,0.0303,8),(48,2.3763,0.0250,6)]
def fit(rows):
    xs=[(r[0],math.log(r[0])/4.0) for r in rows]; ys=[math.log(r[1])-math.log(r[0])/4.0 for r in rows]
    w=[r[3]/(r[2]) if False else r[3] for r in rows]
    w=[1.0/((math.sqrt(r[2])/math.sqrt(r[3]))**2) for r in rows]
    S0=sum(w); Sn=sum(w[i]*xs[i][0] for i in range(len(rows))); Snn=sum(w[i]*xs[i][0]**2 for i in range(len(rows)))
    T0=sum(w[i]*ys[i] for i in range(len(rows))); Tn=sum(w[i]*ys[i]*xs[i][0] for i in range(len(rows)))
    det=S0*Snn-Sn*Sn; a=(T0*Snn-Tn*Sn)/det; d=(S0*Tn-Sn*T0)/det
    c2=sum(w[i]*(ys[i]-a-d*xs[i][0])**2 for i in range(len(rows)))
    return a,d,math.sqrt(S0/det),c2,len(rows)-2
a,d,sd,c2,dof=fit(dat); print('全 11 点: a=%.4f delta=%.5f+-%.5f chi2=%.1f/%d'%(a,d,sd,c2,dof))
for r in dat:
    pred=a+d*r[0]; obs=math.log(r[1])-math.log(r[0])/4.0; sig=math.sqrt(r[2])/math.sqrt(r[3])
    print('  n=%2d resid=%+.4f (%.1f sigma)'%(r[0],obs-pred,(obs-pred)/sig))
for name,sub in (('n<=36',[r for r in dat if r[0]<=36]),('剔 n=39/42',[r for r in dat if r[0] not in (39,42)]),
                 ('n>=15',[r for r in dat if r[0]>=15]),('仅 n=12..30',[r for r in dat if r[0]<=30])):
    a2,d2,s2,c22,dof2=fit(sub); print('%s: delta=%.5f+-%.5f chi2=%.1f/%d'%(name,d2,s2,c22,dof2))
# 半样本：奇/偶点
for name,sub in (('奇数下标',dat[0::2]),('偶数下标',dat[1::2])):
    a2,d2,s2,c22,dof2=fit(sub); print('%s: delta=%.5f+-%.5f'%(name,d2,s2))
