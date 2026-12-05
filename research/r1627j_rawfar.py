# r1627j_rawfar.py : bootstrap exc_raw at n=48,51 pooled from far files
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def entries(p):
    try: o=json.load(open(p))
    except Exception: return []
    if isinstance(o,list): return o
    return [o]
def pool(n,d=4):
    Ns=[]
    for p in glob.glob('logs/r1624a_far*.json'):
        for o in entries(p):
            if not isinstance(o,dict): continue
            if o.get('n')!=n or o.get('d',4)!=d: continue
            pg=o.get('pg')
            if not pg: continue
            Ns.extend(pg['N'])
    return np.array(Ns,float)
def exc(v): return v.var(ddof=1)/v.mean()**2
rng=np.random.default_rng(7)
out={}
for n in (48,51,54):
    v=pool(n)
    if len(v)<5: print('n=%d G=%d too few'%(n,len(v))); continue
    e=exc(v); bs=[]; G=len(v)
    for _ in range(4000):
        idx=rng.integers(0,G,G); bs.append(exc(v[idx]))
    bs=np.array(bs); se=bs.std(ddof=1)
    A={48:0.1124,51:0.1131,54:0.1099}.get(n,0); B={48:0.1399,51:0.1358,54:0.1320}.get(n,0)
    print('n=%d G=%d EX=%.1f exc_raw=%.5f btSE=%.5f  A=%.4f(%+.1f sd) B=%.4f(%+.1f sd)'%(
        n,G,v.mean(),e,se,A,(e-A)/se,B,(e-B)/se))
    out[n]=dict(G=G,EX=float(v.mean()),exc=float(e),se=float(se),A=A,B=B)
json.dump(out,open('logs/r1627j_rawfar.json','w'),indent=1)
