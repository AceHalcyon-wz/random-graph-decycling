# -*- coding: utf-8 -*-
# r2031_ident.py : 逐对精确验证双副本块恒等式（含 |S| = s-(2k-n)）
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2031_ident.json'
res=[]
def run(n,d,G,seed,nsamp,swaps=500):
    rng=Rng(seed); k=n*d//(2*d-2); FULL=(1<<n)-1; nedges=n*d//2
    t0=time.time(); bad=[0,0,0,0,0]; ntot=0; agg={}
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        npf=len(pfm)
        if npf<2: continue
        if npf*(npf-1)<=nsamp:
            pairs=[(i,j) for i in range(npf) for j in range(npf) if i!=j]
        else:
            pairs=[]
            while len(pairs)<nsamp:
                i=rng.below(npf); j=rng.below(npf)
                if i!=j: pairs.append((i,j))
        for (i,j) in pairs:
            A=pfm[i]; A2=pfm[j]
            P=A&A2; Q=A&~A2; R=A2&~A; S=FULL&~(A|A2)
            s=P.bit_count()
            ec={}
            for (u,v) in e:
                bu=1<<u; bv=1<<v
                ru='P' if P&bu else ('Q' if Q&bu else ('R' if R&bu else 'S'))
                rv='P' if P&bv else ('Q' if Q&bv else ('R' if R&bv else 'S'))
                if ru>rv: ru,rv=rv,ru
                t=ru+rv; ec[t]=ec.get(t,0)+1
            ntot+=1
            # P-核心分量
            adjP={}
            for (u,v) in e:
                if (P>>u)&1 and (P>>v)&1:
                    adjP.setdefault(u,[]).append(v); adjP.setdefault(v,[]).append(u)
            seen=set(); comps=[]
            for v in range(n):
                if not ((P>>v)&1) or v in seen: continue
                st=[v]; seen.add(v); cv=[]
                while st:
                    x=st.pop(); cv.append(x)
                    for y in adjP.get(x,[]):
                        if y not in seen: seen.add(y); st.append(y)
                comps.append(cv)
            r=len(comps); ks=0
            for cv in comps:
                cset=set(cv)
                epp=sum(len([y for y in adjP.get(x,[]) if y in cset]) for x in cv)//2
                ks+=epp-len(cv)+1
            ePP=ec.get('PP',0); ePQ=ec.get('PQ',0); ePR=ec.get('PR',0); ePS=ec.get('PS',0); eQR=ec.get('QR',0)
            expPS=d*(s-2*k+n)
            okPS= (ePS==expPS)
            okPP= (ePP==s-r+ks)
            okPQ= (ePQ==k-s+r-ks and ePR==k-s+r-ks)
            okQR= (eQR==nedges-ePP-ePQ-ePR-ePS)
            okS= (S.bit_count()==s-2*k+n)
            if not okPS: bad[0]+=1
            if not okPP: bad[1]+=1
            if not okPQ: bad[2]+=1
            if not okQR: bad[3]+=1
            if not okS: bad[4]+=1
            a=agg.setdefault(s,[0,0,0,0,0,0,0])
            a[0]+=1; a[1]+=r; a[2]+=ks; a[3]+=ePP; a[4]+=ePS; a[5]+=eQR; a[6]+=Q.bit_count()
    print('n=%d d=%d k=%d pairs=%d bad(PS,PP,PQ,QR,S)=%s secs=%.0f'%(n,d,k,ntot,bad,time.time()-t0),flush=True)
    print('   s:cnt:r:sumK:ePP:ePS:eQR:Q')
    tab=[]
    for s in sorted(agg):
        a=agg[s]; c=a[0]
        row=[s,c]+[round(a[t]/c,3) for t in range(1,7)]
        tab.append(row); print('  ',row)
    res.append(dict(n=n,d=d,k=k,bad=bad,tab=tab))
for (n,d,G,seed,ns) in [(12,4,3,72012,20000),(15,4,3,72015,20000),(18,4,2,72018,20000),(16,3,3,62016,20000),(20,3,2,62020,20000)]:
    run(n,d,G,seed,ns)
json.dump(res,open(OUT,'w',encoding='utf-8'))
print('saved')
