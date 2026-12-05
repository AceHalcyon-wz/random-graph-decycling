
import sys, math, random, time, json
from math import factorial, comb
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m): return odddfact(m-1) if m>0 else 1
def comps_ok(edges, verts, n):
    par=list(range(n))
    for u,v in edges:
        if verts[u] and verts[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            b=v
            while par[b]!=b: par[b]=par[par[b]]; b=par[b]
            if a!=b: par[a]=b
    vc={}; ec={}
    for v in range(n):
        if verts[v]:
            a=v
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            vc[a]=vc.get(a,0)+1
    for u,v in edges:
        if verts[u] and verts[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            ec[a]=ec.get(a,0)+1
    for r,c in vc.items():
        if ec.get(r,0)!=c: return False
    return True
def is_simple(edges):
    seen=set()
    for u,v in edges:
        if u==v: return False
        k=(u,v) if u<v else (v,u)
        if k in seen: return False
        seen.add(k)
    return True
def cm_pairing(n,d,rng):
    stubs=list(range(n))*d; rng.shuffle(stubs)
    return [(stubs[i],stubs[i+1]) for i in range(0,len(stubs),2)]
def sample_single(n,d,rng):
    k=2*n//3
    A=list(range(k))*d; B=list(range(k,n))*d
    rng.shuffle(A)
    edges=list(zip(B,A[:len(B)]))
    left=A[len(B):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    smp=is_simple(edges)
    pf=comps_ok(edges,mask,n) if smp else comps_ok(edges,mask,n)
    return pf, smp
def two_counts(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
    out=[]
    for j in range(0,min(s1,s3)+1):
        Rj=s1+s2+s3-2*j
        if Rj>s0 or (s0-Rj)%2: continue
        c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        c*= factorial(s0)//factorial(s0-Rj)
        c*= dfact(s0-Rj)
        out.append((j,Rj,c))
    return out
def prep_two(n,d,m):
    rows=[]; cum=[]; a=0
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        cn=two_counts(n,d,m,t)
        Qn=sum(c for (j,Rj,c) in cn)
        bl=[list(range(0,R)),list(range(R,R+m-t)),list(range(R+m-t,R+m-t+t)),list(range(R+m-t+t,n))]
        mA=[v in bl[0] or v in bl[3] for v in range(n)]
        mAp=[v in bl[0] or v in bl[1] for v in range(n)]
        rows.append((t,bl,cn,Nt,Qn,mA,mAp)); a+=Nt*Qn; cum.append(a)
    return rows,cum,a
def sample_two(n,d,m,rng,rows,cum,tot):
    x=rng.random()*tot
    lo,hi=0,len(cum)-1
    while lo<hi:
        mid=(lo+hi)//2
        if cum[mid]<x: lo=mid+1
        else: hi=mid
    t,bl,cn,Nt,Qn,mA,mAp=rows[lo]
    st0=bl[0]*d; st1=bl[1]*d; st2=bl[2]*d; st3=bl[3]*d
    s=sum(c for (j,Rj,c) in cn); y=rng.random()*s; acc=0
    for (j,Rj,c) in cn:
        acc+=c
        if y<=acc: break
    rng.shuffle(st1); rng.shuffle(st3)
    a1=st1[:j]; a3=st3[:j]; rng.shuffle(a3)
    edges=list(zip(a1,a3))
    bad=st1[j:]+st2+st3[j:]
    rng.shuffle(bad)
    b0=st0[:]; rng.shuffle(b0)
    for i in range(len(bad)): edges.append((bad[i],b0[i]))
    left=b0[len(bad):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    smp=is_simple(edges)
    pf=comps_ok(edges,mA,n); pfp=comps_ok(edges,mAp,n)
    return pf,pfp,smp
def exacts(n,d):
    k=2*n//3; m=n-k; N=d*n; D=dfact(N)
    EX2=0
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
        Q=0
        for j in range(0,min(s1,s3)+1):
            Rj=s1+s2+s3-2*j
            if Rj>s0 or (s0-Rj)%2: continue
            c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
            c*= factorial(s0)//factorial(s0-Rj)
            c*= dfact(s0-Rj)
            Q+=c
        EX2+=Nt*Q
    EX2=EX2/D
    EX=comb(n,m)*(factorial(d*k)//factorial(d*k-d*m))*dfact(d*k-d*m)/D
    return EX,EX2,EX2/EX/EX
out=open('logs/r1757_cond.jsonl','w',encoding='utf-8')
t0=time.time()
for n in (12,15,18,21,24,27,30):
    m=n//3; d=4
    EX,EX2,rr=exacts(n,d)
    # pi
    rng=random.Random(9000+n); Gpi=1200000 if n<=21 else 600000
    pi=sum(1 for _ in range(Gpi) if is_simple(cm_pairing(n,d,rng)))/Gpi
    # single copy
    rng=random.Random(9100+n); G1=1500000 if n<=21 else 900000
    U=0;J=0;P1=0; nsim=0
    for _ in range(G1):
        pf,smp=sample_single(n,d,rng)
        U+=pf; P1+=smp; J+=(pf and smp)
    U/=G1; P1/=G1; J/=G1
    # two copy
    rows,cum,tot=prep_two(n,d,m)
    rng=random.Random(9200+n)
    G2=max(400000,int(min(6.0e6, 2.0e4/ (0.0083*math.exp(-0.115*(n-12))))))
    G2=min(G2,6000000)
    vb=0; sj=0; P2=0; pfA=0; pfB=0
    for _ in range(G2):
        pf,pfp,smp=sample_two(n,d,m,rng,rows,cum,tot)
        if pf and pfp: vb+=1
        if pf and pfp and smp: sj+=1
        if smp: P2+=1
        pfA+=pf; pfB+=pfp
    vb/=G2; sj/=G2; P2/=G2; pfA/=G2; pfB/=G2
    Rn=P1/pi
    alpha=J/P1; beta=sj/P2
    ratio_raw=rr
    ratio_cm=ratio_raw*vb/(U*U)
    ratio_simple=ratio_raw*pi*sj/(J*J)
    rec=dict(n=n,d=d,EX=EX,EX2=EX2,ratio_raw=ratio_raw,pi=pi,Gpi=Gpi,U=U,P1=P1,J=J,G1=G1,
             Vbar=vb,S_pf=sj,P2=P2,G2=G2,pfA=pfA,pfB=pfB,
             Rn=Rn,alpha=alpha,beta=beta,ratio_cm=ratio_cm,ratio_simple=ratio_simple,
             pred_law=1+0.2107/math.sqrt(n), lnUoverN=math.log(U)/n,
             se_S=sj/math.sqrt(max(vb,1)) if vb else 0)
    out.write(json.dumps(rec)+'\n'); out.flush()
    print(json.dumps({k:(round(v,6) if isinstance(v,float) else v) for k,v in rec.items()}),' t=%.0f'%(time.time()-t0)); sys.stdout.flush()
out.close()
