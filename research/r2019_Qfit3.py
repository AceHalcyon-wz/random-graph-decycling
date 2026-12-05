# -*- coding: utf-8 -*-
# r2019_Qfit3.py : 固定 gamma=1/4 的 delta 拟合 + 等率假设检验
import math
dat=[(12,1.9256,0.0625,293),(15,2.0174,0.0565,299),(18,2.0624,0.0509,199),(21,2.1162,0.0438,99),
     (24,2.1536,0.0430,59),(30,2.2273,0.0376,40),(36,2.2785,0.0385,24),
     (39,2.0987,0.0536,14),(42,2.1639,0.1122,10),(45,2.2222,0.0303,8),(48,2.3763,0.0250,6)]
rows=[(n,math.log(Q),math.sqrt(rm1)/math.sqrt(G),math.log(n)) for n,Q,rm1,G in dat]
def chisq(rows,a,c):
    return sum(((y-a-c)/s)**2 for n,y,s,ln in rows)
def best0(rows,fn):  # 单参数 a
    num=sum((y-f)/s**2 for n,y,s,ln in rows for f in [fn(n,ln)])
    den=sum(1.0/s**2 for n,y,s,ln in rows)
    a=num/den
    return a, sum(((y-a-fn(n,ln))/s)**2 for n,y,s,ln in rows), math.sqrt(1.0/den)
# (A) 等率同指数：lnQ=a+lnn/4
aA,c2A,seA=best0(rows,lambda n,ln: ln/4.0)
print('(A) lnQ=a+ln n/4      : a=%.4f+-%.4f  chi2=%.1f/10'%(aA,seA,c2A))
# (B) 同指数但率差：lnQ=a+delta n+ln n/4
xs=[(n,ln/4.0) for n,y,s,ln in rows]; ys=[y-ln/4.0 for n,y,s,ln in rows]; w=[1.0/s**2 for n,y,s,ln in rows]
S0=sum(w); Sn=sum(w[i]*xs[i][0] for i in range(len(rows))); Snn=sum(w[i]*xs[i][0]**2 for i in range(len(rows)))
T0=sum(w[i]*ys[i] for i in range(len(rows))); Tn=sum(w[i]*ys[i]*xs[i][0] for i in range(len(rows)))
det=S0*Snn-Sn*Sn; a=(T0*Snn-Tn*Sn)/det; d=(S0*Tn-Sn*T0)/det
c2B=sum(w[i]*(ys[i]-a-d*xs[i][0])**2 for i in range(len(rows)))
sea=math.sqrt(Snn/det); sed=math.sqrt(S0/det)
print('(B) delta+ln n/4      : a=%.4f delta=%.5f+-%.5f  chi2=%.1f/9  delta/sig=%.2f'%(a,d,sed,c2B,d/sed))
print('    => rate_simple-c4 = delta = %.5f ; h_simple implied = %.5f'%(d,0.17441604792151555+d))
# (C) 无对数项
xs2=[(n,1.0) for n,y,s,ln in rows]; 
S1=sum(w[i]*xs2[i][0] for i in range(len(rows))); S11=S1; T1=sum(w[i]*ys[i] for i in range(len(rows)))
det1=S0*S11-S1*S1; aa=(T1*S11- S1*S1*0)/1.0  # placeholder
d1=(S0*T1-S1*T0)/(S0*S11-S1*S1); a1=(T0*S11-T1*S1)/(S0*S11-S1*S1)
c2C=sum(w[i]*(ys[i]-a1-d1*xs2[i][0])**2 for i in range(len(rows)))
print('(C) delta only        : a=%.4f delta=%.5f  chi2=%.1f/9'%(a1,d1,c2C))
# 只看 n<=36（无重尾点）
sub=[r for r in rows if r[0]<=36]
aA2,c2A2,seA2=best0(sub,lambda n,ln: ln/4.0)
print('(A) n<=36 同率同指数  : a=%.4f+-%.4f chi2=%.1f/6'%(aA2,seA2,c2A2))
