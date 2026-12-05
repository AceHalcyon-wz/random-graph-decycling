import json, glob, math, sys
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
T={}
def closed(n,d,k):
    e=d*n/2.0
    def P(j):
        r=1.0
        for i in range(j): r*=(k-i)/(n-i)
        return r
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*(d*(d-1)/2.0); disj=e*(e-1)/2.0-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1, math.sqrt(max(E2-E1*E1,0))
def collect(pat,kfun,dfun):
    out=[]
    for p in sorted(glob.glob(pat)):
        dd=json.load(open(p)); rows=dd.get('rows') if isinstance(dd,dict) else None
        if not rows or 'mu_e' not in rows[0]: continue
        n=rows[0]['n']; k=kfun(n); d=dfun(p)
        if k<=0: continue
        E1,sd=closed(n,d,k)
        mu=[r['mu_e'] for r in rows]; sm=[r['sd_e'] for r in rows]; G=len(rows)
        out.append(dict(n=n,G=G,exactE=E1,exactSD=sd,measE=sum(mu)/G,measSD=sum(sm)/G,rE=(sum(mu)/G)/E1,rSD=(sum(sm)/G)/sd))
    return out
T['VALD4']=collect('logs/r1626g_n*.json', lambda n: 2*n//3, lambda p: 4)
T['VALD3']=collect('logs/r1627b_d3_n*.json', lambda n: 3*n//4, lambda p: 3)
T['VALD567']=json.load(open('logs/r1647d_circ.json'))
nulls=[]
for p in sorted(glob.glob('logs/r1626g_n*.json')):
    dd=json.load(open(p)); rows=dd.get('rows') if isinstance(dd,dict) else None
    if not rows or 'mu_e' not in rows[0]: continue
    n=rows[0]['n']; G=len(rows)
    t3=np.array([r['T3'] for r in rows]); me=np.array([r['mu_e'] for r in rows])
    nulls.append(dict(n=n,G=G,corr=float(np.corrcoef(t3,me)[0,1]),floor=1/math.sqrt(G),sd_mu=float(me.std(ddof=1))))
T['NULLCORR']=nulls
B={3:0.24999,4:0.33333,5:0.37844,6:0.42262,7:0.46002,8:0.49190,9:0.51949,10:0.54365,11:0.56505249,12:0.58418461}
dep=[]
for d in range(3,13):
    b=B[d]; a=1-b
    ekn=(d/2.0)*a*a-a; vn=(d/2.0)*a*a*(1-a)*(1-a); c=ekn/math.sqrt(vn)
    dep.append(dict(d=d,b=b,a=a,Ekn=ekn,Vn=vn,cd=c,sdn=math.sqrt(vn)))
T['DEPTH']=dep
json.dump(T,open('logs/r1648_tok.json','w'),indent=0)
print('d4',len(T['VALD4']),['%.4f'%x['rE'] for x in T['VALD4']])
print('d4 rSD',['%.4f'%x['rSD'] for x in T['VALD4']])
print('d3',len(T['VALD3']),['%.4f'%x['rE'] for x in T['VALD3']])
print('d3 rSD',['%.4f'%x['rSD'] for x in T['VALD3']])
print('null',[(x['n'],round(x['corr'],4),round(x['floor'],3)) for x in nulls])
print('cd',['%.5f'%x['cd'] for x in dep])
