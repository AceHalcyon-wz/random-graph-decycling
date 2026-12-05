import math, itertools, collections
lg=math.lgamma
def lnC(a,b): return lg(a+1)-lg(b+1)-lg(a-b+1)
def lcount(blocks,edges,d):
    v=0.0
    for n in blocks: v+=lg(d*n+1)
    for (i,j),e in edges.items():
        if i==j: v-= e*math.log(2.0)+lg(e+1)
        else: v-=lg(e+1)
    return v
# ---- brute force over all matchings: d=2, n=6, m=2
d=2; n=6; m=2
stubs=[]
for v in range(n):
    for k in range(d): stubs.append(v)
S=len(stubs)
matchings=[]
def rec(rem,pairs):
    if not rem: matchings.append(list(pairs)); return
    a=rem[0]
    for idx in range(1,len(rem)):
        b=rem[idx]
        rec(rem[1:idx]+rem[idx+1:],pairs+[(a,b)])
rec(list(range(S)),[])
print('num matchings',len(matchings),'expected',math.prod(range(S-1,0,-2)))
sets=list(itertools.combinations(range(n),m))
X=[]
for mt in matchings:
    cnt=0
    for B in sets:
        Bs=set(B)
        if all(not(stubs[a] in Bs and stubs[b] in Bs) for a,b in mt): cnt+=1
    X.append(cnt)
N=len(X)
EX=sum(X)/N; EX2=sum(x*x for x in X)/N
print('EX=%.6f EX2=%.6f ratio=%.6f'%(EX,EX2,EX2/EX**2))
# ---- profile formula prediction
def ln_total(d,n):
    return lg(d*n+1)-(d*n/2)*math.log(2.0)-lg(d*n//2+1)
def ln_single(m,n,d):
    e22=(d*(n-m)-d*m)//2
    return lcount([m,n-m],{(0,1):d*m,(1,1):e22},d)
def joint_terms(s,m,n,d):
    n1=s;n2=m-s;n3=m-s;n4=n-2*m+s
    N1,N2,N3,N4=d*n1,d*n2,d*n3,d*n4
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2)); xhi=min(N1,N3)
    out=[]
    for x in range(xlo,xhi+1):
        e44=(N4-N1-N2-N3+2*x)//2
        if e44<0: continue
        out.append((x,lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,2):e44},d)))
    return out
tot=ln_total(d,n); lns=ln_single(m,n,d)
print('ln_total=%.4f ln_single=%.4f  p=%.6f'%(tot,lns,math.exp(lns-tot)))
pred_EX2=0.0
pred_EX=lnC(n,m)+lns-tot
print('pred EX=%.6f'%math.exp(pred_EX))
for s in range(0,m+1):
    lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
    terms=joint_terms(s,m,n,d)
    print('s=%d  terms:'%s, [(x,round(v,3)) for x,v in terms])
    for x,v in terms:
        pred_EX2+=math.exp(lnN+v-tot)
print('pred EX2=%.6f ratio=%.6f'%(pred_EX2,pred_EX2/math.exp(pred_EX)**2))
