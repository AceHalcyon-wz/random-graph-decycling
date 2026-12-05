import json, glob, math, os, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def traj(pat):
    out=[]
    for p in sorted(glob.glob(pat)):
        dd=json.load(open(p)); rows=dd['rows']; tag=os.path.basename(p)[:-5]
        g={}
        for r in rows: g.setdefault(r['gi'],[]).append(r)
        for gi,tr in g.items():
            tr.sort(key=lambda r: r['st'])
            out.append(dict(tag=tag,gi=gi,n=dd['n'],steps=dd['steps'],tr=tr))
    return out

def fit(A,Y):
    A=np.asarray(A,float); Y=np.asarray(Y,float)
    if A.ndim==1: A=A.reshape(-1,1)
    A=np.column_stack([np.ones(len(Y)),A])
    c,res,rank,sv=np.linalg.lstsq(A,Y,rcond=None)
    pred=A@c; ss=float(((Y-pred)**2).sum()); tot=float(((Y-Y.mean())**2).sum())
    return c, (1-ss/tot if tot>0 else 0.0)

def run(pat):
    T=traj(pat)
    if not T: return None
    n=T[0]['n']; G=len(T)
    res={}
    for lay in ('Xpf','Xr','p'):
        b3=[];b4=[];bl=[];r2=[]; g3=[]; g3r2=[]
        for t in T:
            tr=t['tr']
            y=[];A=[];A3=[]
            for a,b in zip(tr[:-1],tr[1:]):
                if lay=='Xpf': yv=math.log(max(b['Xpf'],1))-math.log(max(a['Xpf'],1))
                elif lay=='Xr': yv=math.log(max(b['Xr'],1))-math.log(max(a['Xr'],1))
                else: yv=math.log(max(b['Xpf'],1)/max(b['Xr'],1))-math.log(max(a['Xpf'],1)/max(a['Xr'],1))
                y.append(yv); A.append([b['T3']-a['T3'], b['T4']-a['T4'], b['lamn']-a['lamn']]); A3.append([b['T3']-a['T3']])
            if len(y)<3: continue
            c,r2v=fit(A,y); b3.append(c[1]); b4.append(c[2]); bl.append(c[3]); r2.append(r2v)
            c3,r23=fit(A3,y); g3.append(c3[1]); g3r2.append(r23)
        def ms(x):
            x=np.asarray(x,float); return (float(x.mean()), float(x.std(ddof=1)/math.sqrt(len(x))))
        res[lay]=dict(b3=ms(b3),b4=ms(b4),bl=ms(bl),r2=float(np.mean(r2)),b3tot=ms(g3),r2tot=float(np.mean(g3r2)))
    # cross-section at step 0
    cs={}
    for lay in ('Xpf','Xr'):
        y=[];A=[];A3=[]
        for t in T:
            r=t['tr'][0]
            y.append(math.log(max(r[lay],1))); A.append([r['T3'],r['T4'],r['lamn']]); A3.append([r['T3']])
        c,r2v=fit(A,y); c3,r23=fit(A3,y)
        cs[lay]=dict(b3=float(c[1]),b4=float(c[2]),bl=float(c[3]),r2=r2v,b3tot=float(c3[1]),r2tot=r23)
    return dict(n=n,G=G,steps=T[0]['steps'],within=res,cross=cs)

out={}
jobs=[('d4n48','logs/r1644a_d4_n48s*.json'),('d3n32','logs/r1645b_d3_n32s*.json'),
      ('d4n51','logs/r1644a_d4_n51s*.json'),('d3n36','logs/r1645b_d3_n36s*.json')]
for key,pat in jobs:
    r=run(pat)
    print('==',key,'files',len(glob.glob(pat)))
    if r is None:
        print('   (no data)'); continue
    out[key]=r
    print('   n=%d G=%d steps=%d'%(r['n'],r['G'],r['steps']))
    for lay in ('Xpf','Xr','p'):
        w=r['within'][lay]
        print('   within %-4s dT3 %+0.4f+-%0.4f dT4 %+0.4f dlamn %+0.4f R2 %.3f | total dT3 %+0.4f R2 %.3f'%(lay,w['b3'][0],w['b3'][1],w['b4'][0],w['bl'][0],w['r2'],w['b3tot'][0],w['r2tot']))
    for lay in ('Xpf','Xr'):
        c=r['cross'][lay]; print('   cross  %-4s T3 %+0.4f R2 %.3f | total T3 %+0.4f R2 %.3f'%(lay,c['b3'],c['r2'],c['b3tot'],c['r2tot']))
json.dump(out,open('logs/r1649_totals.json','w'),indent=0)
print('saved logs/r1649_totals.json')
