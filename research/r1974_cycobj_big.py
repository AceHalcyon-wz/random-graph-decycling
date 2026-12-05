# -*- coding: utf-8 -*-
# r1974_cycobj_big.py : 平台判别的判决点 n=39,42,45,48（d=4）
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(39,4,14,41039),(42,4,10,41042),(45,4,8,41045),(48,4,6,41048)]
def comps_of(A,adj):
    rem=A; c=0; cyc=0
    while rem:
        c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]
        while st:
            x=st.pop(); w=adj[x]&rem
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; st.append(u)
    if c==1:
        rem2=A; changed=True
        while changed:
            changed=False
            w=rem2
            while w:
                l2=w&(-w); x=l2.bit_length()-1; w^=l2
                if bin(adj[x]&rem2).count('1')<=1: rem2^=1<<x; changed=True
        cyc=rem2
    return c,cyc
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    rows=[]
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        adj=[0]*n
        for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
        blocks={}
        for A in pfm:
            c,cyc=comps_of(A,adj)
            if c==1: blocks[cyc]=blocks.get(cyc,0)+1
        X1=sum(blocks.values()); S2=sum(v*v for v in blocks.values())
        rows.append(dict(X=len(pfm),X1=X1,S2=S2,K=len(blocks),mx=max(blocks.values()) if blocks else 0))
        print('  n=%d gi=%d X=%d X1=%d K=%d %.1fs'%(n,gi,len(pfm),X1,len(blocks),time.time()-t0),flush=True)
    m=len(rows)
    EX=sum(r['X'] for r in rows)/m; EX1=sum(r['X1'] for r in rows)/m
    EX1sq=sum(r['X1']*r['X1'] for r in rows)/m; ES2=sum(r['S2'] for r in rows)/m
    row=dict(n=n,d=d,k=k,G=m,EX=EX,EX1=EX1,EX1sq=EX1sq,ES2=ES2,R11=EX1sq/(EX1*EX1),
             A=ES2/(EX1*EX1),B=(EX1sq-ES2)/(EX1*EX1),frac1=EX1/EX,
             mK=sum(r['K'] for r in rows)/m,mmx=sum(r['mx'] for r in rows)/m,
             pairs=[[r['X'],r['X1'],r['S2'],r['K'],r['mx']] for r in rows],secs=time.time()-t0)
    out.append(row)
    print('N=%2d G=%2d EX=%9.2f EX1=%9.2f R11=%.5f A=%.5f B-1=%+.5f frac1=%.4f K=%.1f %.0fs'%(
        n,m,EX,EX1,row['R11'],row['A'],row['B']-1,row['frac1'],row['mK'],row['secs']),flush=True)
    json.dump(out,open('logs/r1974_cycobj_big.json','w'))
print('DONE')
