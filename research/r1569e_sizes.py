import random

def comp_info(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        par[ru]=rv
    return [find(v) for v in range(n)]

def typ(lab, T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def sizes(n, edges, T):
    m=len(edges); full=(1<<m)-1
    cnt={}
    for mask in range(1<<m):
        A=comp_info(n,edges,mask)
        if A is None: continue
        B=comp_info(n,edges,full^mask)
        if B is None: continue
        k=(typ(A,T),typ(B,T)); cnt[k]=cnt.get(k,0)+1
    return cnt

def randD4(n, m, T, seed):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allE)
    return sorted(allE[:m])

print('n m | S,I | Nsum | Zsum | delta | S==Zsum')
res=[]
for (n,m,T) in [(5,6,(0,1,2)),(6,8,(0,1,2)),(7,10,(0,1,2)),(8,12,(0,1,2))]:
    for s in range(4):
        E=randD4(n,m,T,s*101+n)
        cnt=sizes(n,E,T)
        S=cnt.get(('S','I'),0)
        N=[cnt.get(('P','T1'),0),cnt.get(('P','T2'),0),cnt.get(('T1','T2'),0)]
        Z=[cnt.get(('T1','T1'),0),cnt.get(('T2','T2'),0),cnt.get(('P','P'),0)]
        res.append((S,sum(N),sum(Z)))
        print(n,m,'|',S,'|',sum(N),'|',sum(Z),'|',S-sum(N),'|',S==sum(Z),N,Z)
print('ALL S==Nsum:', all(a==b for a,b,c in res))
print('ALL S==Zsum:', all(a==c for a,b,c in res))