# -*- coding: utf-8 -*-
# r1983_carriers.py : 环对象分解的长度分辨版本（A_b, W_b, 跨长度协方差），检验精确恒等式
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(12,4,300,43012),(15,4,300,43015),(18,4,200,43018),(21,4,100,43021),(24,4,60,43024),
     (27,4,40,43027),(30,4,25,43030),(33,4,16,43033),(36,4,10,43036),
     (39,4,14,43039),(45,4,8,43045),(48,4,6,43048),
     (12,3,300,53012),(16,3,200,53016),(20,3,60,53020),(24,3,25,53024),(28,3,12,53028),(32,3,6,53032)]
BINS=[(3,3),(4,4),(5,5),(6,6),(7,7),(8,8),(9,9),(10,10),(11,12),(13,16),(17,99)]
def bino(L):
    for i,(a,b) in enumerate(BINS):
        if a<=L<=b: return i
    return len(BINS)-1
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
NB=len(BINS)
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-1 if False else (2*d-2)); t0=time.time()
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
        Y=[0]*NB; S2=[0]*NB; KC=[0]*NB; tot=0
        for cyc,v in blocks.items():
            L=bin(cyc).count('1'); b=bino(L); Y[b]+=v; S2[b]+=v*v; KC[b]+=1; tot+=v
        if tot!=sum(blocks.values()): raise RuntimeError('bin mismatch')
        rows.append(dict(X1=tot,K=len(blocks),Y=Y,S2=S2,KC=KC,S2t=sum(S2),mx=max(blocks.values()) if blocks else 0))
    m=len(rows)
    EX1=sum(r['X1'] for r in rows)/m
    EX1sq=sum(r['X1']*r['X1'] for r in rows)/m
    ES2=sum(r['S2t'] for r in rows)/m
    EY=[sum(r['Y'][b] for r in rows)/m for b in range(NB)]
    EY2=[sum(r['Y'][b]**2 for r in rows)/m for b in range(NB)]
    ES2b=[sum(r['S2'][b] for r in rows)/m for b in range(NB)]
    EYY=[[sum(r['Y'][b]*r['Y'][c] for r in rows)/m for c in range(NB)] for b in range(NB)]
    row=dict(n=n,d=d,k=k,G=m,EX1=EX1,EX1sq=EX1sq,ES2=ES2,R11=EX1sq/(EX1*EX1),A=ES2/(EX1*EX1),
             Y=EY,Y2=EY2,S2b=ES2b,YY=EYY,BINS=BINS,
             pairs=[[r['X1'],r['K'],r['Y'],r['S2'],r['KC'],r['mx']] for r in rows],secs=time.time()-t0)
    out.append(row)
    W=sum(EY2[b]-ES2b[b] for b in range(NB))
    CC=sum(EYY[b][c]-EY[b]*EY[c] for b in range(NB) for c in range(NB) if b!=c)
    rhs=ES2/(EX1*EX1)+(W+CC)/(EX1*EX1)
    print('n=%2d d=%d k=%2d G=%3d EX1=%9.2f R11-1=%.5f A=%.5f W/EX1^2=%+.5f Cov/EX1^2=%+.5f B-1=%+.5f chk=%.1e %5.1fs'%(
        n,d,k,m,EX1,row['R11']-1,row['A'],W/(EX1*EX1),CC/(EX1*EX1),(W+CC)/(EX1*EX1),abs(rhs-(row['R11']-1)),row['secs']),flush=True)
json.dump(out,open('logs/r1983_carriers.json','w'))
print('DONE')
