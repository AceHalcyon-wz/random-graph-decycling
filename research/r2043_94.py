# -*- coding: utf-8 -*-
# r2043_94.py : (n=9,d=4) 简单图完全枚举，pf/raw 精确矩（流式）
import sys,time,json,itertools
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,r'D:/Users/15272/Desktop/AI4MATH/research')
from r2042_simple_exact import iter_regular,pf_ok
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2043_94.json'
n,d=9,4
k=n*d//(2*d-2)
subs=[(A,sum(1<<v for v in A)) for A in itertools.combinations(range(n),k)]
print('k',k,'subsets',len(subs),flush=True)
G=0; S1=0; S2=0; R1=0; R2=0; t0=time.time()
for adj in iter_regular(n,d):
    G+=1
    xpf=0; xraw=0
    for (A,m) in subs:
        e=0
        for v in A: e+=(adj[v]&m).bit_count()
        e//=2
        if e==k:
            xraw+=1
            if pf_ok(A,adj): xpf+=1
    S1+=xpf; S2+=xpf*xpf; R1+=xraw; R2+=xraw*xraw
    if G%200000==0:
        print('G',G,'t',round(time.time()-t0,1),'EX',S1/G,flush=True)
        json.dump(dict(n=n,d=d,k=k,G=G,EX=S1/G,EX2=S2/G,EXraw=R1/G,EXraw2=R2/G,secs=time.time()-t0),open(OUT,'w'))
EX=S1/G; EX2=S2/G; EXr=R1/G; EXr2=R2/G
res=dict(n=n,d=d,k=k,G=G,EX=EX,EX2=EX2,ratio=EX2/(EX*EX),EXraw=EXr,ratio_raw=EXr2/(EXr*EXr),secs=time.time()-t0)
print(res,flush=True); json.dump(res,open(OUT,'w'))
