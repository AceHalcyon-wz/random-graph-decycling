# -*- coding: utf-8 -*-
import math
def fit(xs,ys):
    n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
    b=(n*sxy-sx*sy)/(n*sxx-sx*sx); a=(sy-b*sx)/n
    rms=math.sqrt(sum((y-(a+b*x))**2 for x,y in zip(xs,ys))/n)
    return a,b,rms
n4=[12,15,18,21,24]; rp4=[1.0599,1.0543,1.0499,1.0442,1.0421]; rr4=[1.0751,1.0861,1.0966,1.1024,1.1140]
C=[(rp4[i]-1)*math.sqrt(n4[i]) for i in range(5)]
print('C series',[round(c,4) for c in C],'mean',round(sum(C)/5,4),'sd',round(math.sqrt(sum((c-sum(C)/5)**2 for c in C)/4),4))
a,b,rms=fit(n4,C); print('C vs n slope',round(b,4),'+-?','rms',round(rms,5))
n3=[12,16,20,24]; rp3=[1.0046,1.0064,1.0079,1.0089]; rr3=[1.0002,1.0005,1.0008,1.0009]
a,b,rms=fit([math.log(x) for x in n3],[math.log(rp3[i]-1) for i in range(4)])
print('d3 exponent p=',round(b,4),'rms(ln)',round(rms,5),'A',round(math.exp(a),5))
a,b,rms=fit(n3,[rp3[i]-1 for i in range(4)]); print('d3 linear slope',b,'rms',rms,'pred24',a+b*24)
a,b,rms=fit([1/math.sqrt(x) for x in n3],[rp3[i]-1 for i in range(4)]); print('d3 c-a/sqrt n: c',round(a,5),'rms',round(rms,6),'pred24',round(a+b/math.sqrt(24),5))
print('d3 (rp-1)*sqrt n',[round((rp3[i]-1)*math.sqrt(n3[i]),4) for i in range(4)])
print('d3 (rp-1)/n',[('%.2e'%((rp3[i]-1)/n3[i])) for i in range(4)])
print('d3 1/Epf',[round(1/e,5) for e in [60.191,231.364,895.761,3473.559]])
# d4 raw limit
a,b,rms=fit([1/math.sqrt(x) for x in n4],[rr4[i]-1 for i in range(5)]); print('d4 raw c+b/sqrt n: c',round(a,4),'b',round(b,4),'rms',round(rms,5))
# sqrt-n law check deviations per point
law=[1+0.2077/math.sqrt(x) for x in n4]
print('law pred',[round(v,4) for v in law],'meas',rp4,'diff',[round(rp4[i]-law[i],4) for i in range(5)])
print('phi',[round(rp4[i]/[1.675295,1.703679,1.726943,1.746381,1.762896][i],4) for i in range(5)])
