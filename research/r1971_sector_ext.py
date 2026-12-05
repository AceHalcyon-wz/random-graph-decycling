# -*- coding: utf-8 -*-
# r1971_sector_ext.py : 扇区分解延伸到 n=27..36（R1683 素材）
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(27,4,40,41027),(30,4,24,41030),(33,4,16,41033),(36,4,10,41036)]
def comps_of(A,adj):
    rem=A; c=0; cyc=0
    while rem:
        c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]; comp=1<<v
        while st:
            x=st.pop(); w=adj[x]&rem
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; comp|=1<<u; st.append(u)
        if c==1: first=comp
    if c==1:
        # 剥叶求环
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
    Xs=[]; X1s=[]; agg={}; cycagg={}; tot_pairs=0
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        adj=[0]*n
        for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
        info=[]
        for A in pfm:
            c,cyc=comps_of(A,adj); info.append((A,c,cyc))
        Xs.append(len(pfm)); X1s.append(sum(1 for (_,c,_) in info if c==1))
        for i in range(len(info)):
            Ai,ci,cyci=info[i]
            for j in range(len(info)):
                Aj,cj,cycj=info[j]
                s=bin(Ai&Aj).count('1')
                key=(min(ci,2)*10+min(cj,2)) if False else (ci if ci<2 else 2, cj if cj<2 else 2)
                agg[key]=agg.get(key,0)+1
                if i==j:
                    cycagg[('D',s,s)]=cycagg.get(('D',s,s),0)+1
                else:
                    S=Ai&Aj
                    f1=1 if (ci==1 and (cyci&~S)==0) else 0
                    f2=1 if (cj==1 and (cycj&~S)==0) else 0
                    cycagg[(f1,f2,s)]=cycagg.get((f1,f2,s),0)+1
                tot_pairs+=1
    EX=sum(Xs)/len(Xs); EX2=sum(x*x for x in Xs)/len(Xs)
    ratio=EX2/(EX*EX)
    EX1=sum(X1s)/len(X1s); row=dict(n=n,d=d,k=k,G=len(Xs),EX=EX,EX1=EX1,frac1=EX1/EX,ratio=ratio,tot_pairs=tot_pairs,
             sectors={str(a)+'-'+str(b):v for (a,b),v in sorted(agg.items())},
             cyc={'%s_%d_%d'%(a,b,c):v for (a,b,c),v in sorted(cycagg.items(),key=lambda t:str(t[0]))},secs=time.time()-t0)
    out.append(row)
    print('n=%2d d=%d k=%2d G=%3d EX=%8.2f ratio=%.5f pairs=%.2e sectors=%s %4.0fs'%(
        n,d,k,len(Xs),EX,ratio,tot_pairs,{('%d,%d'%a):v for a,v in sorted(agg.items())},row['secs']),flush=True)
json.dump(out,open('logs/r1971_sector_ext.json','w'))
print('DONE')
