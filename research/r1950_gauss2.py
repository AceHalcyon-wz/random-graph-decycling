# -*- coding: utf-8 -*-
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception: pass
    return out
recs=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
seen={}
for r in recs:
    if 'M' not in r or 'w' not in r: continue
    seen[(r['n'],r['d'])]=r
recs=sorted(seen.values(),key=lambda r:(r['d'],r['n']))
print('%3s %2s %3s %7s %6s %7s %7s %7s %7s %7s'%('n','d','k','ratio','kappa','pcent','sqrtk*pc','skew','muM-muw','tstar'))
out=[]
for r in recs:
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    Sw=sum(w.values()); muw=sum(s*w[s] for s in ss)/Sw; vw=sum((s-muw)**2*w[s] for s in ss)/Sw
    SM=sum(M.values()); muM=sum(s*M[s] for s in ss)/SM; vm=sum((s-muM)**2*M[s] for s in ss)/SM
    m3=sum((s-muM)**3*M[s] for s in ss)/SM
    kap=vm/vw; sdw=math.sqrt(vw)
    # p_s only where w>1e-9
    ps={s:M[s]/w[s] for s in ss if w[s]>1e-12}
    # center: bin nearest muw with largest w
    sc=min([s for s in ss if w[s]>0], key=lambda s: abs(s-muw))
    pc=ps.get(sc,float('nan'))
    # crossover: largest s<=mu with p_s<1 boundary: find t* = min over s of |t| where p_s crosses 1 interpolating
    tstar=float('nan')
    prev=None
    for s in sorted(ps):
        t=(s-muw)/sdw
        if prev is not None:
            (s0,p0)=prev
            if (p0-1)*(ps[s]-1)<0:
                fr=(1-p0)/(ps[s]-p0); tstar=t- (1-fr)*(t-((s0-muw)/sdw))
                break
        prev=(s,ps[s])
    print('%3d %2d %3d %7.4f %6.3f %7.4f %7.4f %7.3f %+8.3f %7.3f'%(n,d,k,SM,kap,pc,math.sqrt(kap)*pc,m3/vm**1.5,muM-muw,tstar))
    out.append(dict(n=n,d=d,k=k,ratio=SM,kappa=kap,pcent=pc,skew=m3/vm**1.5,dmu=muM-muw,tstar=tstar,sdw=sdw))
json.dump(out,open('D:/Users/15272/Desktop/AI4MATH/logs/r1950_gauss2.json','w'),default=float)
print('\n-- kappa const fit d=4:', )
for d in (4,3):
    xs=[r for r in out if r['d']==d]
    m=sum(x['kappa'] for x in xs)/len(xs)
    print('  d=%d mean kappa %.4f sd %.4f  (n=%s)'%(d,m,math.sqrt(sum((x['kappa']-m)**2 for x in xs)/(len(xs)-1)),','.join(str(x['n']) for x in xs)))
    print('   1/sqrt(kappa) =',[round(1/math.sqrt(x['kappa']),4) for x in xs])
    print('   pcent*sqrt(kappa)-1 =',[round(x['pcent']*math.sqrt(x['kappa'])-1,4) for x in xs])
