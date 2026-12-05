# -*- coding: utf-8 -*-
# r1963_cdist.py : PF 集的分量谱 c(A)（连通单圈 vs 多分量）、唯一环长谱、见证数 2^{c}
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(12,4,300,41012),(15,4,300,41015),(18,4,200,41018),(21,4,100,41021),(24,4,60,41024),
     (12,3,300,51012),(16,3,200,51016),(20,3,100,51020),(24,3,60,51024)]
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    adj=[0]*n
    cmap={}; cyc1={}; tot=0; W=0; Wmax=0
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        adj=[0]*n
        for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
        for A in pfm:
            rem=A; c=0; sizes=[]
            while rem:
                c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]; sz=1
                while st:
                    x=st.pop(); w=adj[x]&rem
                    while w:
                        l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; sz+=1; st.append(u)
                sizes.append(sz)
            cmap[c]=cmap.get(c,0)+1; tot+=1; W+=2**c
            if c==1: cyc1[sizes[0]]=cyc1.get(sizes[0],0)+1
    mean_c=sum(m*v for m,v in cmap.items())/max(1,tot)
    row=dict(n=n,d=d,k=k,G=G,tot=tot,cdist={str(a):b for a,b in sorted(cmap.items())},
             cyc1len={str(a):b for a,b in sorted(cyc1.items())},mean_c=mean_c,W_over_X=W/max(1,tot),
             frac1=cmap.get(1,0)/max(1,tot),secs=time.time()-t0)
    out.append(row)
    print('n=%2d d=%d k=%2d pf=%5d mean_c=%.3f frac(m=1)=%.3f W/X=%.3f  %s  %4.0fs'%(
        n,d,k,tot,mean_c,row['frac1'],row['W_over_X'],cmap,row['secs']),flush=True)
    print('   cyc length spectrum (m=1):',dict(sorted(cyc1.items())),flush=True)
json.dump(out,open('logs/r1963_cdist.json','w'))
print('DONE')
