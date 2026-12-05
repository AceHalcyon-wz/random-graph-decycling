
import sys, math, random
from math import factorial, comb
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m):
    return odddfact(m-1) if m>0 else 1

def all_uni(edges, mask, n):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    vc={}; ec={}
    for u,v in edges:
        if mask[u] and mask[v]:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
    for v in range(n):
        if mask[v]:
            r=find(v); vc[r]=vc.get(r,0)+1
    for u,v in edges:
        if mask[u] and mask[v]:
            r=find(u); ec[r]=ec.get(r,0)+1
    for r,c in vc.items():
        if ec.get(r,0)!=c: return False
    return True

def simple_graph(edges):
    seen=set()
    for u,v in edges:
        if u==v: return False
        k=(u,v) if u<v else (v,u)
        if k in seen: return False
        seen.add(k)
    return True

def sample_single(n,d,rng):
    """condition: B independent. returns (pf, simple). A vertices 0..k-1, B k..n-1"""
    k=2*n//3; m=n-k
    A_stubs=list(range(k))*d; B_stubs=list(range(k,n))*d
    rng.shuffle(A_stubs)
    inj=A_stubs[:len(B_stubs)]
    edges=list(zip(B_stubs,inj))
    left=A_stubs[len(B_stubs):]
    rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    return all_uni(edges,mask,n), simple_graph(edges)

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

def sample_two(n,d,m,t,rng,cn):
    R=n-2*m+t
    blocks=[list(range(0,R)),
            list(range(R,R+m-t)),
            list(range(R+m-t,R+m-t+t)),
            list(range(R+m-t+t,R+m-t+t+m-t))]
    s=[d*len(b) for b in blocks]
    rng.shuffle(cn)  # not needed but cheap
    js=[(j,Rj) for (j,Rj,c) in cn]
    wts=[c for (j,Rj,c) in cn]
    tot=sum(wts); x=rng.random()*tot; acc=0
    for (j,Rj),c in zip(js,wts):
        acc+=c
        if x<=acc: break
    st1=blocks[1]*d; st2=blocks[2]*d; st3=blocks[3]*d; st0=blocks[0]*d
    rng.shuffle(st1); rng.shuffle(st3)
    a1=st1[:j]; a3=st3[:j]; rng.shuffle(a3)
    edges=list(zip(a1,a3))
    bad=st1[j:]+st2+st3[j:]
    rng.shuffle(bad)
    b0=st0[:]; rng.shuffle(b0)
    for i in range(len(bad)): edges.append((bad[i],b0[i]))
    left=b0[len(bad):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mA=[v in blocks[0] or v in blocks[3] for v in range(n)]
    mAp=[v in blocks[0] or v in blocks[1] for v in range(n)]
    return all_uni(edges,mA,n), all_uni(edges,mAp,n), simple_graph(edges), len(edges)

def marginal_ok(n,d,m,t):
    """verify |A|=k and e(A)=k identity checks: every config should have e(A)=k"""
    return None

def main():
    rng=random.Random(2024); d=4
    for n in (12,15,18):
        m=n//3; k=n-m
        G=20000 if n<=15 else 12000
        U=0; J=0
        for _ in range(G):
            pf,smp=sample_single(n,d,rng)
            U+=pf; J+= (pf and smp)
        U/=G; J/=G
        print('single n=%d G=%d  U_n=%.4f+-%.4f  J_n=P(simple&pf|noBB)=%.5f'%(n,G,U,math.sqrt(U*(1-U)/G),J))
    # two-copy: t-distribution and V(t)
    for n in (12,15,18):
        m=n//3; k=n-m
        print('--- n=%d ---'%n)
        rows=[]
        for t in range(0,m+1):
            R=n-2*m+t
            if R<0: continue
            Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
            cn=two_counts(n,d,m,t)
            Qn=sum(c for (j,Rj,c) in cn)
            rows.append((t,Nt,Qn,cn))
        tot=sum(Nt*Qn for t,Nt,Qn,cn in rows)
        print('  sanity: sum_t N_t Q_t = %.6e (ratio_raw*EX^2 uses same)'%tot)
        G=8000
        acc=0; acc2=0; acc3=0; accS=0
        for _ in range(G):
            x=rng.random()*tot; a=0
            for (t,Nt,Qn,cn) in rows:
                a+=Nt*Qn
                if x<=a: break
            pf,pfp,smp,ne=sample_two(n,d,m,t,rng,cn)
            acc+= (pf and pfp); acc2+=pf; acc3+=pfp; accS+= (pf and pfp and smp)
        print('  two-copy G=%d: Vbar=%.4f  pfA=%.4f  pfAp=%.4f  E_w[S_pf]=%.5f'%(G,acc/G,acc2/G,acc3/G,accS/G))
main()
