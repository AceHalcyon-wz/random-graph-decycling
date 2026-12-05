
# -*- coding: utf-8 -*-
# r1580b_core.py : (a) explicit d=3 smoothing identity; (b) residual core class (nonterminal min deg>=4): S_both?
import itertools, random
TOP=(0,0,0); TT1=(0,0,1); TT2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
SGN={(BOT,TOP):1,(PA,TT1):-1,(PA,TT2):-1,(TT1,TT2):-1}
def labels(n,edges,mask):
    par=list(range(n))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; out=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        out[v]=mp[r]
    return out
def tp(l):
    a,b,c=l[0],l[1],l[2]
    if a==b==c: return TOP
    if a==b: return TT1
    if a==c: return TT2
    if b==c: return PA
    return BOT
def Spoly(n,edges):
    m=len(edges); full=(1<<m)-1; u=v=0
    for mask in range(1<<m):
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,full^mask)
        if lb is None: continue
        s=SGN.get((tp(la),tp(lb)),0)
        if s==0: continue
        cA=len(set(la)); cB=len(set(lb))
        if (cA,cB)==(3,1): u+=s
        elif (cA,cB)==(2,2): v+=s
    return (u,v)
def norm(E): return [tuple(sorted(e)) for e in E]
print('=== (a) d=3 smoothing identity: S_both(G) =?= sum over 3 pairs S_both((G-z)+x_i x_j) ===')
rng=random.Random(777)
tests=0; fails=0
for _ in range(40):
    n=rng.choice([5,6,7]); z=n-1
    nb=rng.sample(range(z),3)
    base=[(i,j) for i in range(z) for j in range(i+1,z)]
    need=2*n-4-3
    if need<0 or need>len(base): continue
    E=norm([tuple(sorted(e)) for e in rng.sample(base,need)+[(z,x) for x in nb]])
    tot=Spoly(n,E)
    acc=[0,0]
    for (x1,x2) in itertools.combinations(nb,2):
        Gz=[e for e in E if z not in e]+[tuple(sorted((x1,x2)))]
        s=Spoly(n-1,norm(Gz))
        acc[0]+=s[0]; acc[1]+=s[1]
    tests+=1
    if tuple(acc)!=tot:
        fails+=1
        if fails<=3: print('  FAIL n=%d nb=%s tot=%s acc=%s'%(n,nb,tot,tuple(acc)))
print('  d=3 smoothing identity: tests',tests,'fails',fails)

print()
print('=== (b) residual class: level-4, all nonterminal degrees >=4 ===')
def build_residual(n):
    # terminals 0,1,2; nonterminals 3..n-1 require degree>=4; m=2n-4
    for _ in range(6000):
        E=set()
        ok=True
        allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        Es=rng.sample(allE,2*n-4)
        E=[tuple(sorted(e)) for e in Es]
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if all(deg[v]>=4 for v in range(3,n)) and all(deg[t]>=1 for t in range(3)):
            return E
    return None
cnt=0; zeroS=0; shapes=0; nz=[]
for trial in range(60):
    n=rng.choice([8,9,10])
    E=build_residual(n)
    if E is None: continue
    cnt+=1
    uv=Spoly(n,E)
    if uv==(0,0): zeroS+=1
    elif uv[0]+uv[1]==0: shapes+=1
    else: nz.append((n,E,uv))
print(' residual graphs found',cnt,'S_both==0:',zeroS,'shape nonzero:',shapes,'neither:',len(nz))
for t in nz[:3]: print('  ',t[0],t[2],t[1])
if cnt>0 and zeroS>0:
    pass
print()
print('=== (c) level-4 graphs with a terminal of degree 1 (random) ===')
cnt=0; z2=0; sh=0; other=[]
for trial in range(80):
    n=rng.choice([6,7,8])
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    E=[tuple(sorted(e)) for e in rng.sample(allE,2*n-4)]
    deg=[0]*n
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    if min(deg[0],deg[1],deg[2])!=1: continue
    cnt+=1
    uv=Spoly(n,E)
    if uv==(0,0): z2+=1
    elif uv[0]+uv[1]==0: sh+=1
    else: other.append((n,E,uv))
print(' with terminal leaf:',cnt,'S==0:',z2,'shape:',sh,'neither:',len(other))
for t in other[:3]: print('  ',t[0],t[2])
