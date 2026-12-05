# -*- coding: utf-8 -*-
import sys, itertools, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
src=[l for l in open('research/r2089_six.py',encoding='utf-8').read().split('\n') if True]
# reuse functions by exec of the header (up to def point) but redefine point to dump classes
head=open('research/r2089_six.py',encoding='utf-8').read()
head=head.split('def point(')[0]
exec(head)
def point_cls(d,n,G):
    k=n*d//(2*d-2); R=n-k; M=(d-2)*k
    dense,powB=matcount_dense(k,R,d,6)
    cnt=classes_of_H(k,d)
    fac=[math.factorial(x) for x in range(max(d+5,20))]
    Mf=math.factorial(M); rows=[]
    nH=sum(cnt.values()); Z=0; W1=0.0
    for deg,c in cnt.items():
        r=[d-x for x in deg]
        code=sum(r[a]*powB[a] for a in range(k))
        nm=int(dense[code]); pr=1
        for x in r: pr*=fac[x]
        W1+=c/pr; Z+=c*nm
        mu=((d-1.0)/d)*sum(x*(x-1) for x in r)/(2.0*R)
        P=(nm*pr*(fac[d]**R)/Mf) if nm>0 else 0.0
        rows.append(dict(deg=list(deg),r=r,c=c,mu=mu,nm=nm,P=P,lnP=(math.log(P) if P>0 else None)))
    rows.sort(key=lambda x:-x['c'])
    return dict(d=d,n=n,k=k,R=R,M=M,G=G,nH=nH,Z=Z,W1=W1,EX=math.comb(n,k)*Z/G,rows=rows)
out={}
for (d,n,G) in [(9,4,1024380),(12,4,480413921130),(3,8,19355)]:
    pass
for (d,n,G) in [(4,9,1024380),(4,12,480413921130),(3,8,19355)]:
    o=point_cls(d,n,G); out['%d_%d'%(d,n)]=o
    print('=== d=%d n=%d k=%d R=%d M=%d nH=%d Z=%d W1=%.6f EX=%.10f'%(d,n,o['k'],o['R'],o['M'],o['nH'],o['Z'],o['W1'],o['EX']))
    print(' deg            count   mu      #M      P         lnP     lnP/mu')
    for row in o['rows']:
        print(' %-14s %6d %7.4f %8d %9.3e %8.4f %8.4f'%(str(row['deg']),row['c'],row['mu'],row['nm'],row['P'],row['lnP'] if row['lnP'] is not None else float('nan'),(row['lnP']/row['mu']) if (row['lnP'] is not None and row['mu']>0) else float('nan')))
    # weighted regression of lnP on mu using class counts
    sw=sx=sy=sxx=sxy=0.0
    for row in o['rows']:
        if row['lnP'] is None: continue
        c=row['c']; x=row['mu']; y=row['lnP']
        sw+=c; sx+=c*x; sy+=c*y; sxx+=c*x*x; sxy+=c*x*y
    den=sw*sxx-sx*sx
    sl=(sw*sxy-sx*sy)/den if den!=0 else float('nan')
    ic=(sy-sl*sx)/sw
    print(' weighted slope=%.4f intercept=%.4f  nclass=%d'%(sl,ic,len(o['rows'])))
json.dump(out,open('logs/r2089_classes.json','w'))