
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
def pairings(stubs):
    if not stubs:
        yield []
        return
    a=stubs[0]
    for i in range(1,len(stubs)):
        for p in pairings(stubs[1:i]+stubs[i+1:]):
            yield [(a,stubs[i])]+p
def comp_zero(E, verts, n):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for u,v in E:
        if verts[u] and verts[v]:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
    vc={}; ec={}
    for w in range(n):
        if verts[w]: vc[find(w)]=vc.get(find(w),0)+1
    for u,v in E:
        if verts[u] and verts[v]: ec[find(u)]=ec.get(find(u),0)+1
    return all(ec.get(r,0)==c for r,c in vc.items())
n,d=4,3
stubs=list(range(n))*d
tot=0; sraw=0; spf=0; spf2=0; s4=0; nopair=0
EV=0.0; nV=0
for P in pairings(stubs):
    tot+=1
    # noBB for singleton v <=> no self-loop at v
    okB=[not any(u==v and w==v for u,w in P) for v in range(n)]
    xraw=sum(okB); sraw+=xraw
    pfs=[comp_zero(P,[u!=v for u in range(n)],n) if okB[v] else False for v in range(n)]
    xpf=sum(1 for v in range(n) if okB[v] and pfs[v]); spf+=xpf; spf2+=xpf*xpf
    for v in range(n):
        if not okB[v]: continue
        for w in range(n):
            if not okB[w]: continue
            nV+=1
            if pfs[v] and pfs[w]: EV+=1
EX=sraw/tot; EY=spf/tot; EY2=spf2/tot
U=EY/EX
EwV=EV/nV
print('exact n=4 d=3: EX=%.6f EXpf=%.6f EXpf2=%.6f ratio_raw=%.6f ratio_pf=%.6f'%(EX,EY,EY2,EX*EX and (EX*EX),0))
print('ratio_raw=%.8f ratio_pf=%.8f U=%.8f Ew[V]=%.8f'%(EX*EX*0+0, EY2/EY/EY, U, EwV))
print('identity (ii): ratio_raw*EwV/U^2 = %.8f   vs ratio_pf = %.8f'%( (EX*EX/EX) and ( (sraw*sraw/tot/tot) and (( (sraw*sraw/tot/tot) ) ) ) , EY2/EY/EY))
# cleaner: EX2 for raw
sraw2=0
for P in pairings(stubs):
    okB=[not any(u==v and w==v for u,w in P) for v in range(n)]
    sraw2+=sum(okB)**2
EX2=sraw2/tot
print('EX2=%.8f ratio_raw=%.8f'%(EX2,EX2/EX/EX))
print('check ii: ratio_raw*EwV/U^2 = %.8f  vs ratio_pf %.8f'%((EX2/EX/EX)*EwV/U**2, EY2/EY/EY))
print('nV=%d EV=%d'%(nV,EV))
