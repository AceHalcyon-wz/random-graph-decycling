# -*- coding: utf-8 -*-
"""gen_r1635.py : builds the four blocks of R1635 from logs/r1639a_d4_*s*.json"""
import json, glob, math, os, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load():
    out={}
    for p in sorted(glob.glob("logs/r1639a_d4_*s*.json"))+sorted(glob.glob("logs/r1640f_d4_*s*.json")):
        d=json.load(open(p)); st=d["steps"]; tag=os.path.basename(p)[:-5]
        for r in d["rows"]: r["tag"]=tag
        out.setdefault(d["n"],{}).setdefault(st,[]).extend(d["rows"])
    return out

def ols(cols,y):
    M=np.column_stack([np.ones(len(y))]+[np.asarray(c,float) for c in cols]); y=np.asarray(y,float)
    b,*_=np.linalg.lstsq(M,y,rcond=None); res=y-M@b
    return b, float(1-res.var()/y.var())

def oneslope(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    v=np.var(x,ddof=1)
    return 0.0 if v==0 else float(np.cov(x,y,ddof=1)[0,1]/v)

DATA=load(); ROWS={}; BIN={}; XS={}
for n in sorted(DATA):
    st=max(DATA[n], key=lambda s: len(DATA[n][s]))
    rows=DATA[n][st]
    g={}
    for r in rows: g.setdefault((r["tag"],r["gi"]),[]).append(r)
    for k in g: g[k].sort(key=lambda r:r["st"])
    tot={k:[] for k in ("pf","raw","p")}; par={k:[] for k in ("pf","raw","p")}
    parcoef={"pf":[],"raw":[],"p":[]}; r2={"pf":[],"raw":[],"p":[]}; ng=0
    PD=[];PL=[]
    for k,tr in g.items():
        tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
        if len(tr)<6: continue
        T3=np.array([r["T3"] for r in tr],float); T4=np.array([r["T4"] for r in tr],float)
        ln=np.array([r["lamn"] for r in tr],float)
        lpf=np.log([r["Xpf"] for r in tr]); lraw=np.log([r["Xr"] for r in tr])
        dT3=np.diff(T3); dT4=np.diff(T4); dln=np.diff(ln)
        dpf=np.diff(lpf); draw=np.diff(lraw); dpp=dpf-draw
        ng+=1; PD.append(dT3); PL.append((dpf,draw))
        for lab,y in (("pf",dpf),("raw",draw),("p",dpp)):
            tot[lab].append(oneslope(dT3,y))
            b,ss=ols([dT3,dT4,dln],y); par[lab].append(b[1]); parcoef[lab].append(b[1:]); r2[lab].append(ss)
    def summ(a):
        A=np.array(a); return A.mean(), A.std(ddof=1)/math.sqrt(len(A)), A.std(ddof=1)
    ROWS[n]=dict(steps=st,graphs=ng,
        tot={k:summ(v) for k,v in tot.items()},
        par={k:summ(v) for k,v in par.items()},
        r2={k:float(np.mean(v)) for k,v in r2.items()},
        pc={k:(np.array(v).mean(0).tolist(), (np.array(v).std(0,ddof=1)/math.sqrt(len(v))).tolist()) for k,v in parcoef.items()})
    # step-0 cross section
    g0=[r for r in rows if r["st"]==0 and r["Xpf"]>=1 and r["Xr"]>=1]
    T3=np.array([r["T3"] for r in g0],float); T4=np.array([r["T4"] for r in g0],float)
    ln=np.array([r["lamn"] for r in g0],float)
    lpf=np.log([r["Xpf"] for r in g0]); lraw=np.log([r["Xr"] for r in g0])
    xs={}
    for lab,y in (("pf",lpf),("raw",lraw),("p",lpf-lraw)):
        b1,r1=ols([T3],y); b3,r3=ols([T3,T4,ln],y)
        xs[lab]=dict(single=b1[1],single_r2=r1,par=b3[1:].tolist(),par_r2=r3)
    exc=float(np.exp(lpf).var(ddof=1)/np.exp(lpf).mean()**2)
    XS[n]=dict(G=len(g0),T3=float(T3.mean()),vT3=float(T3.var(ddof=1)),exc=exc,xs=xs)
    # binned pooled response
    dT3=np.concatenate(PD); dpf=np.concatenate([p[0] for p in PL]); draw=np.concatenate([p[1] for p in PL])
    bb=[]
    for v in (-3,-2,-1,0,1,2,3):
        s=(dT3==v)
        if s.sum()<40: continue
        bb.append((v,int(s.sum()),float(dpf[s].mean()),float(dpf[s].std(ddof=1)/math.sqrt(s.sum())),float(draw[s].mean())))
    BIN[n]=dict(bb=bb,nd=int(len(dT3)),lin=ols([dT3],dpf)[0][1])
    print("n=%d steps=%d graphs=%d  causal tot pf %+0.4f+-%.4f raw %+0.4f+-%.4f p %+0.4f+-%.4f | xs single pf %+0.4f raw %+0.4f p %+0.4f | vT3 %.3f exc %.5f"%(
        n,st,ng,ROWS[n]["tot"]["pf"][0],ROWS[n]["tot"]["pf"][1],ROWS[n]["tot"]["raw"][0],ROWS[n]["tot"]["raw"][1],
        ROWS[n]["tot"]["p"][0],ROWS[n]["tot"]["p"][1],xs["pf"]["single"],xs["raw"]["single"],xs["p"]["single"],XS[n]["vT3"],exc))
json.dump(dict(rows={str(k):v for k,v in ROWS.items()},xs={str(k):v for k,v in XS.items()},
               bin={str(k):v for k,v in BIN.items()}), open("logs/r1635_auto.json","w"))
print("saved logs/r1635_auto.json")
