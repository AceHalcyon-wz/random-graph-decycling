# -*- coding: utf-8 -*-
# r1972_sector2.py : 大 n 扇区分解（R1683 素材），与 r1965 同口径
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(27,4,40,41027),(30,4,24,41030),(33,4,16,41033),(36,4,10,41036)]
def comps_of(A,adj):
    rem=A; c=0
    while rem:
        c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]
        while st:
            x=st.pop(); w=adj[x]&rem
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; st.append(u)
    return c
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    Xs=[];X1s=[];Xms=[];P11=[];P12=[];P22=[]
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        adj=[0]*n
        for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
        info=[(A,comps_of(A,adj)) for A in pfm]
        X=len(info); X1=sum(1 for (_,c) in info if c==1); Xm=X-X1
        p11=p12=p22=0; bc=int.bit_count
        for i in range(X):
            ci=info[i][1]
            a=info[i][0]
            for j in range(X):
                cj=info[j][1]
                s=bc(a^info[j][0])//2  # not needed
                if ci==1 and cj==1: p11+=1
                elif ci==1 or cj==1: p12+=1
                else: p22+=1
        Xs.append(X);X1s.append(X1);Xms.append(Xm);P11.append(p11);P12.append(p12);P22.append(p22)
    m=len(Xs); EX=sum(Xs)/m; EX1=sum(X1s)/m; EXm=sum(Xms)/m
    EX1sq=sum(P11)/m; EX1Xm=sum(P12)/(2*m); EXmsq=sum(P22)/m
    ratio=sum(x*x for x in Xs)/(m*EX*EX)
    ex11=(EX1sq-EX1*EX1)/(EX*EX); ex12=2*(EX1Xm-EX1*EXm)/(EX*EX); ex22=(EXmsq-EXm*EXm)/(EX*EX)
    row=dict(n=n,d=d,k=k,G=m,EX=EX,EX1=EX1,EXm=EXm,R11=EX1sq/(EX1*EX1),
             rho_x=EX1Xm/(EX1*EXm),Rmm=EXmsq/(EXm*EXm),
             ex11=ex11,ex12=ex12,ex22=ex22,ratio=ratio,chk=ex11+ex12+ex22-(ratio-1),secs=time.time()-t0)
    out.append(row)
    print('n=%2d d=%d EX=%8.2f ratio=%.5f R11=%.5f rho=%.4f Rmm=%.3f ex11=%+.5f ex12=%+.5f ex22=%+.5f chk=%+.1e %4.1fs'%(
        n,d,EX,ratio,row['R11'],row['rho_x'],row['Rmm'],ex11,ex12,ex22,row['chk'],row['secs']),flush=True)
json.dump(out,open('logs/r1972_sector2.json','w'))
print('DONE')
