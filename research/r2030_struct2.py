# -*- coding: utf-8 -*-
# r2030_struct2.py : 修正后的 P-核心局部条件 + 四区域边型剖面
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2030_struct2.json'
res=[]
def analyse(n,d,G,seed,nsamp,swaps=500):
    rng=Rng(seed); k=n*d//(2*d-2); m=n-k; FULL=(1<<n)-1
    t0=time.time(); ntot=0; okA=0; okA2=0; kappad={}; viol=0
    blockagg={}; sdist={}; ncomp={}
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
            for _ in range(nsamp):
                i=rng.below(npf); j=rng.below(npf)
                if i==j: continue
                pairs.append((i,j))
        for (i,j) in pairs:
            A=pfm[i]; A2=pfm[j]
            P=A&A2; Q=A&~A2; R=A2&~A; S=FULL&~(A|A2)
            ec={}
            for (u,v) in e:
                bu=1<<u; bv=1<<v
                ru='P' if P&bu else ('Q' if Q&bu else ('R' if R&bu else 'S'))
                rv='P' if P&bv else ('Q' if Q&bv else ('R' if R&bv else 'S'))
                if ru>rv: ru,rv=rv,ru
                t=ru+rv; ec[t]=ec.get(t,0)+1
            ntot+=1
            for t in ('QQ','QS','RR','RS','SS'):
                viol+=ec.get(t,0)
            s=P.bit_count(); sdist[s]=sdist.get(s,0)+1
            rec=blockagg.setdefault(s,[0,0,0,0,0,0,0])
            rec[0]+=1; rec[1]+=ec.get('PP',0); rec[2]+=ec.get('PQ',0); rec[3]+=ec.get('PR',0); rec[4]+=ec.get('PS',0); rec[5]+=ec.get('QR',0); rec[6]+=len(e)
            # H_P 的分量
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
            compid={}
            for ci,cv in enumerate(comps):
                for x in cv: compid[x]=ci
            ncomp[len(comps)]=ncomp.get(len(comps),0)+1
            # Q 顶点 → 邻接的 P 分量集合
            # 合并分量：P 分量 + Q 顶点（仅在 A 上）
            par=list(range(len(comps)))
            def find(a):
                while par[a]!=a: par[a]=par[par[a]]; a=par[a]
                return a
            def uni(a,b):
                a=find(a); b=find(b)
                if a!=b: par[b]=a
            qadj={}
            for (u,v) in e:
                bu=1<<u; bv=1<<v
                if (P&bu) and (Q&bv): pv,qq=u,v
                elif (P&bv) and (Q&bu): pv,qq=v,u
                else: continue
                qadj.setdefault(qq,set()).add(compid[pv])
            for qq,cs in qadj.items():
                cs=list(cs)
                for c in cs[1:]: uni(cs[0],c)
            # 每合并分量的统计
            grp={}
            for ci in range(len(comps)):
                grp.setdefault(find(ci),[]).append(ci)
            ok=True
            for root,cis in grp.items():
                kap=0; pcount=0
                for ci in cis:
                    cv=comps[ci]; cset=set(cv); pcount+=len(cv)
                    epp=sum(len([y for y in adjP.get(x,[]) if y in cset]) for x in cv)//2
                    kapp=epp-len(cv)+1; kappad[kapp]=kappad.get(kapp,0)+1
                    if kapp not in (0,1): ok=False
                    kap+=kapp
                qvert=[qq for qq,cs in qadj.items() if find(list(cs)[0])==root]
                epq=0
                for (u,v) in e:
                    bu=1<<u; bv=1<<v
                    if (P&bu) and (Q&bv) and find(compid[u])==root: epq+=1
                    elif (P&bv) and (Q&bu) and find(compid[v])==root: epq+=1
                if epq != len(qvert)+len(cis)-kap: ok=False
            if ok: okA+=1
            # A' 同样（R 侧）
            radj={}
            for (u,v) in e:
                bu=1<<u; bv=1<<v
                if (P&bu) and (R&bv): pv,qq=u,v
                elif (P&bv) and (R&bu): pv,qq=v,u
                else: continue
                radj.setdefault(qq,set()).add(compid[pv])
            par2=list(range(len(comps)))
            def find2(a):
                while par2[a]!=a: par2[a]=par2[par2[a]]; a=par2[a]
                return a
            def uni2(a,b):
                a=find2(a); b=find2(b)
                if a!=b: par2[b]=a
            for qq,cs in radj.items():
                cs=list(cs)
                for c in cs[1:]: uni2(cs[0],c)
            grp2={}
            for ci in range(len(comps)):
                grp2.setdefault(find2(ci),[]).append(ci)
            ok2=True
            for root,cis in grp2.items():
                kap=0
                for ci in cis:
                    cv=comps[ci]; cset=set(cv)
                    epp=sum(len([y for y in adjP.get(x,[]) if y in cset]) for x in cv)//2
                    kapp=epp-len(cv)+1
                    if kapp not in (0,1): ok2=False
                    kap+=kapp
                rvert=[qq for qq,cs in radj.items() if find2(list(cs)[0])==root]
                epr=0
                for (u,v) in e:
                    bu=1<<u; bv=1<<v
                    if (P&bu) and (R&bv) and find2(compid[u])==root: epr+=1
                    elif (P&bv) and (R&bu) and find2(compid[v])==root: epr+=1
                if epr != len(rvert)+len(cis)-kap: ok2=False
            if ok2: okA2+=1
    print('n=%d d=%d pairs=%d viol=%d okA=%d okA2=%d kappa=%s ncomp=%s secs=%.0f'%(
        n,d,ntot,viol,okA,okA2,{a:b for a,b in sorted(kappad.items())},{a:b for a,b in sorted(ncomp.items())},time.time()-t0),flush=True)
    prof=[]
    for s in sorted(blockagg):
        c,pp,pq,pr,ps,qr,tot=blockagg[s]; nn=rec_d=0
        prof.append([s,c,round(pp/c,3),round(pq/c,3),round(pr/c,3),round(ps/c,3),round(qr/c,3),round(tot/c,1)])
    print('  s:count:PP:PQ:PR:PS:QR:edges')
    for row in prof: print('  ',row)
    res.append(dict(n=n,d=d,pairs=ntot,viol=viol,okA=okA,okA2=okA2,kappad={str(a):b for a,b in kappad.items()},prof=prof))
for (n,d,G,seed,nsamp) in [(12,4,4,71012,30000),(15,4,3,71015,30000),(16,3,4,61016,30000)]:
    analyse(n,d,G,seed,nsamp)
json.dump(res,open(OUT,'w',encoding='utf-8'))
print('saved')
