import math, itertools
lg=math.lgamma
def lcount(blocks,edges,d):
    v=0.0
    for n in blocks: v+=lg(d*n+1)
    for (i,j),e in edges.items():
        if i==j: v-= e*math.log(2.0)+lg(e+1)
        else: v-=lg(e+1)
    return v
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
def indep(mt,B):
    Bs=set(B)
    return all(not(stubs[a] in Bs and stubs[b] in Bs) for a,b in mt)
# per pair exact counts
from collections import Counter
pairs_ct=Counter()
for mt in matchings:
    ind=[B for B in itertools.combinations(range(n),m) if indep(mt,B)]
    for B in ind:
        for Bp in ind:
            pairs_ct[(B,Bp)]+=1
print('diag P: ',pairs_ct[((0,1),(0,1))]/len(matchings))
# pick pair B={0,1}, B'={0,2} (s=1)
for (B,Bp) in [((0,1),(0,1)),((0,1),(0,2)),((0,1),(2,3))]:
    ex=pairs_ct[(B,Bp)]
    s=len(set(B)&set(Bp))
    n1=s; n2=m-s; n3=m-s; n4=n-2*m+s
    N1,N2,N3,N4=d*n1,d*n2,d*n3,d*n4
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2)); xhi=min(N1,N3)
    tot=0.0
    for x in range(xlo,xhi+1):
        e44=(N4-N1-N2-N3+2*x)//2
        if e44<0: continue
        tot+=math.exp(lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,2):e44},d))
    print('B=%s Bp=%s s=%d exact=%d formula=%.2f'%(B,Bp,s,ex,tot))
# also total EX2 check
EX2=sum(sum(1 for _ in []) for _ in [])
tot_pairs=sum(pairs_ct.values())
print('sum pairs count =',tot_pairs, ' EX2=',tot_pairs/len(matchings))
