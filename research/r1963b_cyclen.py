# -*- coding: utf-8 -*-
# r1963b_cyclen.py : m=1 连通单圈集里唯一环的长度谱（剥叶法）+ 森林质量 k-ℓ
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(12,4,300,41012),(15,4,300,41015),(18,4,200,41018),(21,4,100,41021),(24,4,60,41024),
     (12,3,300,51012),(16,3,200,51016),(20,3,100,51020),(24,3,60,51024)]
def cyc_len(A,adj):
    # A 上剥去度<=1 的顶点，剩下的就是环
    deg={}; v=A; vs=[]
    while v:
        lb=v&-v; x=lb.bit_length()-1; v^=lb; vs.append(x)
        deg[x]=bin(adj[x]&A).count('1')
    rem=set(vs)
    changed=True
    while changed:
        changed=False
        for x in list(rem):
            d=sum(1 for y in (adj[x]&A and [i for i in range(0)] ) ) if False else None
        # 简单实现：迭代删除度<=1
        for x in list(rem):
            if x in rem:
                dd=sum(1 for j in range(0,0))
        # 直接实现
        for x in list(rem):
            dd=0; w=adj[x]&A
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2
                if u in rem: dd+=1
            if dd<=1: rem.discard(x); changed=True
    return len(rem)
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    lens={}; n1=0; tot=0; fro={}
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        adj=[0]*n
        for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
        for A in pfm:
            tot+=1
            # 连通性判定（BFS 用完即知）
            rem=A; c=0
            while rem:
                c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]
                while st:
                    x=st.pop(); w=adj[x]&rem
                    while w:
                        l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; st.append(u)
            if c==1:
                n1+=1; L=cyc_len(A,adj); lens[L]=lens.get(L,0)+1
    meanL=sum(a*b for a,b in lens.items())/max(1,n1)
    row=dict(n=n,d=d,k=k,tot=tot,n1=n1,frac1=n1/max(1,tot),lens={str(a):b for a,b in sorted(lens.items())},
             meanL=meanL,forest=k-meanL,secs=time.time()-t0)
    out.append(row)
    print('n=%2d d=%d k=%2d pf=%6d m1=%6d meanL=%.2f forest=%.2f  lens=%s  %4.0fs'%(
        n,d,k,tot,n1,meanL,k-meanL,dict(sorted(lens.items())),row['secs']),flush=True)
json.dump(out,open('logs/r1963b_cyclen.json','w'))
print('DONE')
