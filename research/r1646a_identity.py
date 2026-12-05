
import json, math, glob
# 1) exact first-moment identity sanity: measured mean e(A) from tail probe
out={}
for p in sorted(glob.glob('logs/r1626g_n*.json')):
    d=json.load(open(p))
    if not isinstance(d,dict) or 'rows' not in d: continue
    rows=d['rows']; n=d.get('n'); 
    mus=[r['mu_e'] for r in rows if 'mu_e' in r]
    if not mus: continue
    G=len(mus); dgr=4; k=2*n//3; m=n-k
    pred=k + (dgr*n/2.0)*m*(m-1)/(n*(n-1))
    out[p]=(n,G,round(sum(mus)/G,4),round(pred,4))
print(json.dumps(out,indent=0))
