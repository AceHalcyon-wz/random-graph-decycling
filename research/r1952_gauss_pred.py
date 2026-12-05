# -*- coding: utf-8 -*-
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception: pass
    return out
simple=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
seen={}
for r in simple:
    if 'M' in r and 'w' in r: seen[(r['n'],r['d'])]=r
simple=sorted(seen.values(),key=lambda r:(r['d'],r['n']))
cm=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1937b_cm_olap.json',encoding='utf-8'))
def fit2(xs,ys):
    # y = a + c*x^2 ; weighted equally
    S0=len(xs); S2=sum(x*x for x in xs); S4=sum(x**4 for x in xs); Sy=sum(ys); S2y=sum(x*x*y for x,y in zip(xs,ys))
    det=S0*S4-S2*S2
    a=(Sy*S4-S2*S2y)/det; c=(S0*S2y-S2*Sy)/det
    return a,c
def analyze(r,tag,cut=0.0):
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    Sw=sum(w.values()); muw=sum(s*w[s] for s in ss)/Sw; vw=sum((s-muw)**2*w[s] for s in ss)/Sw
    sd=math.sqrt(vw)
    xs=[];ys=[]
    for s in ss:
        if w[s]<=1e-12 or M[s]<=0: continue
        t=(s-muw)/sd
        if abs(t)>3.6: continue
        xs.append(t); ys.append(math.log(M[s]/w[s]))
    a,c=fit2(xs,ys)
    # residual of fit
    res=[y-(a+c*x*x) for x,y in zip(xs,ys)]
    rms=math.sqrt(sum(e*e for e in res)/len(res))
    # predicted ratio
    pred=math.exp(a)*sum(w[s]*math.exp(c*((s-muw)/sd)**2) for s in ss)
    SM=sum(M.values())
    # gaussian-closed-form prediction using kurtosis-free shortcut
    kap=1.0/(1-2*c) if c<0.5 else float('nan')
    return dict(tag=tag,n=n,d=d,k=k,ratio=SM,pred=pred,rel=pred/SM-1,a=a,c=c,rms=rms,kap_gauss=kap,nbin=len(xs))
rows=[]
for r in simple: rows.append(analyze(r,'simple'))
for r in cm: rows.append(analyze(r,'CM'))
print('%7s %3s %2s %3s %7s %8s %8s %7s %6s %6s %4s'%('set','n','d','k','ratio','pred','rel%','a','c','rms','nb'))
for x in rows:
    print('%7s %3d %2d %3d %7.4f %8.4f %+7.3f %7.4f %6.3f %6.3f %4d'%(x['tag'],x['n'],x['d'],x['k'],x['ratio'],x['pred'],100*x['rel'],x['a'],x['c'],x['rms'],x['nbin']))
import statistics as st
for tag in ('simple','CM'):
    for d in (3,4):
        xs=[x for x in rows if x['tag']==tag and x['d']==d]
        if not xs: continue
        print('%s d=%d : rel%% mean %+.3f max %.3f  rms_fit mean %.4f  c mean %.4f (sd %.4f)  a mean %.4f'%(tag,d,100*st.mean([x['rel'] for x in xs]),100*max(abs(x['rel']) for x in xs),st.mean([x['rms'] for x in xs]),st.mean([x['c'] for x in xs]),st.pstdev([x['c'] for x in xs]),st.mean([x['a'] for x in xs])))
json.dump(rows,open('D:/Users/15272/Desktop/AI4MATH/logs/r1952_gauss_pred.json','w'),default=float)
