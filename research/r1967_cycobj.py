# -*- coding: utf-8 -*-
# r1967_cycobj.py : 环对象分解（R1683 素材）——X_1 = sum_c X_c, 同一环有序对质量 E[S2]
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(12,4,300,41012),(15,4,300,41015),(18,4,200,41018),(21,4,100,41021),(24,4,60,41024),
     (12,3,300,51012),(16,3,200,51016),(20,3,15,51020),(24,3,8,51024)]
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
    rng=Rng(seed); k=n*d//(2*d-1-1) if False else n*d//(2*d-2); t0=time.time()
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
            if c==1:
                blocks[cyc]=blocks.get(cyc,0)+1
        X1=sum(blocks.values()); S2=sum(v*v for v in blocks.values())
        K=len(blocks); mx=max(blocks.values()) if blocks else 0
        bylen={}
        for cyc,v in blocks.items():
            L=bin(cyc).count('1'); bylen[L]=bylen.get(L,0)+v
        T3=sum(1 for cyc in blocks if bin(cyc).count('1')==3)
        rows.append(dict(X1=X1,S2=S2,X1sq=X1*X1,K=K,mx=mx,
                         l3=bylen.get(3,0),l4=bylen.get(4,0),l5=bylen.get(5,0),T3=T3,
                         lens=sorted(bylen.items())))
    m=len(rows)
    EX1=sum(r['X1'] for r in rows)/m
    EX1sq=sum(r['X1sq'] for r in rows)/m
    ES2=sum(r['S2'] for r in rows)/m
    row=dict(n=n,d=d,k=k,G=m,EX1=EX1,EX1sq=EX1sq,ES2=ES2,R11=EX1sq/(EX1*EX1),
             A=ES2/(EX1*EX1),B=(EX1sq-ES2)/(EX1*EX1),fsame=ES2/EX1sq,
             mK=sum(r['K'] for r in rows)/m,mmx=sum(r['mx'] for r in rows)/m,
             ml3=sum(r['l3'] for r in rows)/m,ml4=sum(r['l4'] for r in rows)/m,
             ml5=sum(r['l5'] for r in rows)/m,mT3=sum(r['T3'] for r in rows)/m,
             pairs=[[r['X1'],r['S2'],r['K'],r['mx'],r['l3'],r['l4'],r['T3']] for r in rows],
             secs=time.time()-t0)
    out.append(row)
    print('n=%2d d=%d k=%2d G=%3d EX1=%8.2f R11=%.5f A=%.5f B=%.5f fsame=%.4f Kbar=%5.2f maxbar=%.1f l3=%.1f T3=%.2f %5.1fs'%(
        n,d,k,m,EX1,row['R11'],row['A'],row['B'],row['fsame'],row['mK'],row['mmx'],row['ml3'],row['mT3'],row['secs']),flush=True)
json.dump(out,open('logs/r1967_cycobj.json','w'))
print('DONE')
