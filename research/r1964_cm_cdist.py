# -*- coding: utf-8 -*-
# r1964_cm_cdist.py : CM(配置模型) 侧 PF 集的分量谱与环长谱（与简单侧 r1963/r1963b 对照）
import json,sys,time,random
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1937_cm_pf.py',encoding='utf-8').read().split('def job(')[0]
exec(src)
PTS=[(12,4,1200,71012),(15,4,500,71015),(18,4,200,71018),(21,4,60,71021),
     (12,3,800,72012),(16,3,300,72016),(20,3,150,72020)]
def comps_and_cyclelen(A,n,EL):
    adj=[set() for _ in range(n)]
    for u,v in EL:
        if u!=v and ((A>>u)&1) and ((A>>v)&1):
            adj[u].add(v); adj[v].add(u)
    vs=[x for x in range(n) if (A>>x)&1]
    seen=set(); cs=[]
    for x in vs:
        if x in seen: continue
        st=[x]; seen.add(x); comp=[x]
        while st:
            y=st.pop()
            for z in adj[y]:
                if z not in seen: seen.add(z); st.append(z); comp.append(z)
        cs.append(comp)
    # 剥叶求每分量环长
    lens=[]
    for comp in cs:
        rem=set(comp); changed=True
        while changed:
            changed=False
            for x in list(rem):
                if len(adj[x]&rem)<=1: rem.discard(x); changed=True
        lens.append(len(rem))
    return cs,lens
out=[]
for (n,d,G,seed) in PTS:
    k=n*d//(2*d-2); rand=random.Random(seed); t0=time.time()
    cdist={}; lens1={}; tot=0; W=0; n1=0
    for gi in range(G):
        EL=sample_cm(n,d,rand)
        X,pfm=xpf_cm(n,d,EL,k)
        for A in pfm:
            cs,ls=comps_and_cyclelen(A,n,EL)
            c=len(cs); cdist[c]=cdist.get(c,0)+1; tot+=1; W+=2**c
            if c==1: n1+=1; lens1[ls[0]]=lens1.get(ls[0],0)+1
    mean_c=sum(a*b for a,b in cdist.items())/max(1,tot)
    row=dict(n=n,d=d,k=k,G=G,tot=tot,cdist={str(a):b for a,b in sorted(cdist.items())},
             lens1={str(a):b for a,b in sorted(lens1.items())},mean_c=mean_c,
             W_over_X=W/max(1,tot),frac1=n1/max(1,tot),
             meanL=sum(a*b for a,b in lens1.items())/max(1,n1),secs=time.time()-t0)
    out.append(row)
    print('CM n=%2d d=%d k=%2d pf=%6d mean_c=%.3f frac1=%.4f W/X=%.3f meanL=%.2f forest=%.2f %s %4.0fs'%(
        n,d,k,tot,mean_c,row['frac1'],row['W_over_X'],row['meanL'],k-row['meanL'],cdist,row['secs']),flush=True)
json.dump(out,open('logs/r1964_cm_cdist.json','w'))
print('DONE')
