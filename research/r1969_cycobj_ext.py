# -*- coding: utf-8 -*-
# r1969_cycobj_ext.py : 环对象分解延伸（n 到 36/32）+ 短环存在性通道（T3,T4,T5）
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(12,4,300,41012),(15,4,300,41015),(18,4,200,41018),(21,4,100,41021),(24,4,60,41024),
     (27,4,40,41027),(30,4,25,41030),(33,4,16,41033),(36,4,10,41036),
     (12,3,300,51012),(16,3,200,51016),(20,3,60,51020),(24,3,25,51024),(28,3,12,51028),(32,3,6,51032)]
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
def cycles_len(n,adj,L):
    # count simple cycles of length L (each once, up to rotation/reflection)
    cnt=0; seen=set()
    def walk(path,start,v):
        nonlocal cnt
        if len(path)==L:
            if adj[v]>>start&1:
                key=frozenset(path)
                if key not in seen: seen.add(key); cnt+=1
            return
        w=adj[v]
        for u in range(n):
            if w>>u&1 and u not in path and u>start:  # canonical: start is min vertex
                walk(path+[u],start,u)
    for s in range(n):
        walk([s],s,s)
    return cnt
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
        bylen={}
        for cyc,v in blocks.items():
            L=bin(cyc).count('1'); bylen[L]=bylen.get(L,0)+v
        T={}
        for L in (3,4,5):
            T[L]=cycles_len(n,adj,L) if n<=36 else 0
        rows.append(dict(X1=X1,S2=S2,K=len(blocks),mx=max(blocks.values()) if blocks else 0,
                         bl={str(L):v for L,v in bylen.items()},T=T,
                         l3=bylen.get(3,0),l4=bylen.get(4,0),l5=bylen.get(5,0),
                         K3=sum(1 for cyc in blocks if bin(cyc).count('1')==3)))
    m=len(rows)
    EX1=sum(r['X1'] for r in rows)/m
    EX1sq=sum(r['X1']*r['X1'] for r in rows)/m
    ES2=sum(r['S2'] for r in rows)/m
    row=dict(n=n,d=d,k=k,G=m,EX1=EX1,EX1sq=EX1sq,ES2=ES2,R11=EX1sq/(EX1*EX1),
             A=ES2/(EX1*EX1),B=(EX1sq-ES2)/(EX1*EX1),fsame=ES2/EX1sq,
             mK=sum(r['K'] for r in rows)/m,mmx=sum(r['mx'] for r in rows)/m,
             ml3=sum(r['l3'] for r in rows)/m,ml4=sum(r['l4'] for r in rows)/m,ml5=sum(r['l5'] for r in rows)/m,
             mT3=sum(r['T'][3] for r in rows)/m,mT4=sum(r['T'][4] for r in rows)/m,mT5=sum(r['T'][5] for r in rows)/m,
             mK3=sum(r['K3'] for r in rows)/m,
             pairs=[[r['X1'],r['S2'],r['K'],r['mx'],r['l3'],r['l4'],r['l5'],r['T'][3],r['T'][4],r['T'][5],r['K3']] for r in rows],
             secs=time.time()-t0)
    out.append(row)
    print('n=%2d d=%d k=%2d G=%3d EX1=%9.2f R11=%.5f A=%.5f B-1=%+.5f f=%.4f K=%6.2f lam=%6.2f l3=%7.1f T3=%5.2f T4=%5.2f T5=%6.2f %5.1fs'%(
        n,d,k,m,EX1,row['R11'],row['A'],row['B']-1,row['fsame'],row['mK'],EX1/row['mK'],row['ml3'],row['mT3'],row['mT4'],row['mT5'],row['secs']),flush=True)
json.dump(out,open('logs/r1969_cycobj_ext.json','w'))
print('DONE')
