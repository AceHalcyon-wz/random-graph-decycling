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

ORD={('T1','T2'),('P','T1'),('P','T2')}
SWAP_FROM={('T2','T1'),('T1','P'),('T2','P')}

def analyze2(n, edges, T):
    m=len(edges); full=(1<<m)-1
    src=[]; ordt=[]
    info={}
    for mask in range(1<<m):
        A=comp_info(n,edges,mask)
        if A is None: continue
        B=comp_info(n,edges,full^mask)
        if B is None: continue
        ta=typ(A,T); tb=typ(B,T)
        info[mask]=(ta,tb)
        if (ta,tb)==('S','I'): src.append(mask)
        if (ta,tb) in ORD: ordt.append(mask)
    # edges with normalization
    adj={}
    for s in src:
        lst=[]
        for i in range(m):
            nm=s^(1<<i)
            if nm not in info: continue
            ty=info[nm]
            if ty in ORD: lst.append(nm)
            elif ty in SWAP_FROM:
                # normalized target = swapped coloring = full^nm
                lst.append(full^nm)
        adj[s]=lst
    return src,ordt,adj,info

def cube():
    E=[(i,i^d) for i in range(8) for d in (1,2,4) if i< (i^d)]
    return (8,sorted(E))

def randD4(n,m,T,seed):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allE)
    return sorted(allE[:m])

def stats(name,n,E,T):
    src,ordt,adj,info=analyze2(n,E,T)
    multis=[len(adj[s]) for s in src]
    uniq=[len(set(adj[s])) for s in src]
    # right degrees (multiset) - count edges
    from collections import Counter
    indeg=Counter()
    for s in src:
        for t in adj[s]: indeg[t]+=1
    rd=sorted(indeg.values())
    print(name,'|S|',len(src),'|ORD|',len(ordt),'multideg',{d:multis.count(d) for d in sorted(set(multis))},'uniqdeg',{d:uniq.count(d) for d in sorted(set(uniq))})
    print('   right degrees (mult):',{d:rd.count(d) for d in sorted(set(rd))},'all even?',all(x%2==0 for x in multis) and all(x%2==0 for x in indeg.values()),'#edges',sum(multis))
    return src,ordt,adj

n,E=cube()
stats('Q3 T=(0,3,5)',n,E,(0,3,5))
for (n2,m2,T2,s) in [(5,6,(0,1,2),11),(6,8,(0,1,2),22),(7,10,(0,1,2),33),(8,12,(0,3,5),44)]:
    E2=randD4(n2,m2,T2,s)
    stats('rand n=%d m=%d s=%d'%(n2,m2,s),n2,E2,T2)