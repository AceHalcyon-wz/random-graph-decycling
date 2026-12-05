# -*- coding: utf-8 -*-
# r1964b_cm_cyclen.py : CM 侧 PF 集环长谱（多重图正确剥叶：自环度 2、双边计重数）
import json,sys,time,random
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1937_cm_pf.py',encoding='utf-8').read().split('def job(')[0]
exec(src)
PTS=[(12,4,1200,71012),(15,4,500,71015),(18,4,200,71018),(21,4,60,71021),
     (12,3,800,72012),(16,3,300,72016),(20,3,150,72020)]
def analyze(A,n,EL,k):
    # 多重图分量 + 每分量环长（剥去多重度<=1 的顶点）
    inc=[[] for _ in range(n)]
    vs=[x for x in range(n) if (A>>x)&1]
    for idx,(u,v) in enumerate(EL):
        if ((A>>u)&1) and ((A>>v)&1):
            inc[u].append((idx,v)); inc[v].append((idx,u))
    seen=set(); comps=[]
    for x in vs:
        if x in seen: continue
        st=[x]; seen.add(x); comp=[x]
        while st:
            y=st.pop()
            for _,z in inc[y]:
                if z not in seen: seen.add(z); st.append(z); comp.append(z)
        comps.append(comp)
    lens=[]
    for comp in comps:
        rem=set(comp); deg={x:len(inc[x]) for x in comp}
        changed=True
        while changed:
            changed=False
            for x in list(rem):
                if deg[x]<=1:
                    rem.discard(x); changed=True
                    for _,z in inc[x]:
                        if z in rem: deg[z]-=1
        lens.append(len(rem))
    return comps,lens
out=[]
for (n,d,G,seed) in PTS:
    k=n*d//(2*d-2); rand=random.Random(seed); t0=time.time()
    cdist={}; lens_all={}; n1=0; tot=0; lens1={}
    for gi in range(G):
        EL=sample_cm(n,d,rand)
        X,pfm=xpf_cm(n,d,EL,k)
        for A in pfm:
            comps,ls=analyze(A,n,EL,k)
            c=len(comps); cdist[c]=cdist.get(c,0)+1; tot+=1
            for L in ls: lens_all[L]=lens_all.get(L,0)+1
            if c==1: n1+=1; lens1[ls[0]]=lens1.get(ls[0],0)+1
    row=dict(n=n,d=d,k=k,tot=tot,cdist={str(a):b for a,b in sorted(cdist.items())},
             lens_all={str(a):b for a,b in sorted(lens_all.items())},
             lens1={str(a):b for a,b in sorted(lens1.items())},frac1=n1/max(1,tot),
             meanL1=sum(a*b for a,b in lens1.items())/max(1,n1),secs=time.time()-t0)
    out.append(row)
    print('CM n=%2d d=%d k=%2d pf=%6d frac1=%.4f meanL(m1)=%.2f %s'%(n,d,k,tot,row['frac1'],row['meanL1'],row['lens1']),flush=True)
json.dump(out,open('logs/r1964b_cm_cyclen.json','w'))
print('DONE')
