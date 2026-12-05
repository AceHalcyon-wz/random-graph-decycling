# -*- coding: utf-8 -*-
import json,math,sys
sys.stdout.reconfigure(encoding='utf-8')
recs=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1937b_cm_olap.json',encoding='utf-8'))
print('%3s %2s %3s %5s %7s %6s %7s %7s %7s %7s %7s'%('n','d','k','G','ratio','kappa','pcent','sqrtk*pc','skew','dmu','tstar'))
out=[]
for r in sorted(recs,key=lambda r:(r['d'],r['n'])):
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    Sw=sum(w.values()); muw=sum(s*w[s] for s in ss)/Sw; vw=sum((s-muw)**2*w[s] for s in ss)/Sw
    SM=sum(M.values()); muM=sum(s*M[s] for s in ss)/SM; vm=sum((s-muM)**2*M[s] for s in ss)/SM
    m3=sum((s-muM)**3*M[s] for s in ss)/SM
    kap=vm/vw; sdw=math.sqrt(vw)
    ps={s:M[s]/w[s] for s in ss if w[s]>1e-12}
    sc=min([s for s in ss if w[s]>0], key=lambda s: abs(s-muw)); pc=ps.get(sc)
    tstar=float('nan'); prev=None
    for s in sorted(ps):
        t=(s-muw)/sdw
        if prev is not None:
            (s0,p0)=prev
            if (p0-1)*(ps[s]-1)<0:
                fr=(1-p0)/(ps[s]-p0); tstar=t-(1-fr)*(t-((s0-muw)/sdw)); break
        prev=(s,ps[s])
    print('%3d %2d %3d %5d %7.4f %6.3f %7.4f %7.4f %7.3f %+8.3f %7.3f'%(n,d,k,r['G'],SM,kap,pc,math.sqrt(kap)*pc,m3/vm**1.5,muM-muw,tstar))
    out.append(dict(n=n,d=d,k=k,G=r['G'],ratio=SM,kappa=kap,pcent=pc,sqrtkpc=math.sqrt(kap)*pc,skew=m3/vm**1.5,dmu=muM-muw,tstar=tstar,sdw=sdw,EX=r['EX']))
json.dump(out,open('D:/Users/15272/Desktop/AI4MATH/logs/r1951_cm_shape.json','w'),default=float)
for d in (3,4):
    xs=[x for x in out if x['d']==d]
    m=sum(x['kappa'] for x in xs)/len(xs)
    print(' d=%d kappa mean %.3f sd %.3f ; ratio mean %.3f ; dmu mean %+.3f'%(d,m,math.sqrt(sum((x['kappa']-m)**2 for x in xs)/(len(xs)-1)),sum(x['ratio'] for x in xs)/len(xs),sum(x['dmu'] for x in xs)/len(xs)))
