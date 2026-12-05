# -*- coding: utf-8 -*-
# r2029_struct.py : 双副本四区域结构定理的数值验证（禁止边型 + P-核心局部条件）
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2029_struct.json'
res=[]
def analyse(n,d,G,seed,nsamp,swaps=500):
    rng=Rng(seed); k=n*d//(2*d-2); m=n-k
    t0=time.time(); viol={}; ntot=0; okP=0; okR=0
    sdist={}; kappad={}; pcsize={}; qdist={}; ePPd={}
    gp=0
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        if len(pfm)<2: continue
        gp+=1
        npf=len(pfm)
        if npf*(npf-1)<=nsamp:
            pairs=[(i,j) for i in range(npf) for j in range(npf) if i!=j]
        else:
            pairs=[]
            for _ in range(nsamp):
                i=rng.below(npf); j=rng.below(npf)
                if i==j: continue
                pairs.append((i,j))
        for (i,j) in pairs:
            A=pfm[i]; A2=pfm[j]
            P=A&A2; Q=A&~A2; R=A2&~A; S=((1<<n)-1)&~(A|A2)
            # 边型统计
            ec={}
            for (u,v) in e:
                bit_u=1<<u; bit_v=1<<v
                ru='P' if P&bit_u else ('Q' if Q&bit_u else ('R' if R&bit_u else 'S'))
                rv='P' if P&bit_v else ('Q' if Q&bit_v else ('R' if R&bit_v else 'S'))
                t=ru+rv if ru<=rv else rv+ru
                ec[t]=ec.get(t,0)+1
            ntot+=1
            for t in ['QQ','QS','RR','RS','SS','PS','PR','PQ','PP','QR']:
                if t not in ec and t not in viol: viol[t]=0
            for t in ['QQ','QS','RR','RS','SS']:
                viol[t]=viol.get(t,0)+ec.get(t,0)
            s=P.bit_count(); sdist[s]=sdist.get(s,0)+1
            ePP=ec.get('PP',0); ePQ=ec.get('PQ',0); ePR=ec.get('PR',0)
            ePPd[ePP]=ePPd.get(ePP,0)+1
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
            okp=True; okr=True
            for cv in comps:
                cset=set(cv); pc=len(cv)
                epp=sum(len([y for y in adjP.get(x,[]) if y in cset]) for x in cv)//2
                kap=epp-pc+1
                kappad[kap]=kappad.get(kap,0)+1
                # Q/R 附着
                qs=set(); epq=0; rs=set(); epr=0
                for (u,v) in e:
                    bu=1<<u; bv=1<<v
                    if (P&bu) and (Q&bv):
                        if u in cset: epq+=1; qs.add(v)
                    elif (P&bv) and (Q&bu):
                        if v in cset: epq+=1; qs.add(u)
                    if (P&bu) and (R&bv):
                        if u in cset: epr+=1; rs.add(v)
                    elif (P&bv) and (R&bu):
                        if v in cset: epr+=1; rs.add(u)
                if epq!=len(qs)+1-kap: okp=False
                if epr!=len(rs)+1-kap: okr=False
                if kap not in (0,1): okp=False; okr=False
            if okp: okP+=1
            if okr: okR+=1
    rec=dict(n=n,d=d,k=k,m=m,G=G,gp=gp,ntot=ntot,viol=viol,okP=okP,okR=okR,
             sdist=sdist,kappad={str(a):b for a,b in kappad.items()},ePPd={str(a):b for a,b in ePPd.items()},
             secs=round(time.time()-t0,1))
    print('n=%d d=%d k=%d pairs=%d viol=%s okP=%d/%d okR=%d/%d kappa=%s secs=%.0f'%(
        n,d,k,ntot,{t:v for t,v in viol.items() if v},okP,ntot,okR,ntot,
        {a:b for a,b in sorted(kappad.items())},rec['secs']),flush=True)
    res.append(rec)
for (n,d,G,seed,nsamp) in [(12,4,4,71012,40000),(15,4,3,71015,40000),(18,4,2,71018,40000),(16,3,4,61016,40000),(20,3,3,61020,40000)]:
    analyse(n,d,G,seed,nsamp)
json.dump(res,open(OUT,'w',encoding='utf-8'))
print('saved',OUT)
