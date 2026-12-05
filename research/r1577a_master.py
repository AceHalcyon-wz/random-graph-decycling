
# -*- coding: utf-8 -*-
# r1577a_master.py : verify the 8-term master identity for Delta (m=2n-4, 3 terminals)
import itertools, random, json, sys

def dsu_labels(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    m=len(edges)
    for i in range(m):
        if mask>>i & 1:
            u,v=edges[i]; ru,rv=find(u),find(v)
            if ru==rv: return None   # cycle
            par[ru]=rv
    lab=[0]*n; nxt=0; mp={}
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab

def is_forest(n, edges, mask):
    return dsu_labels(n,edges,mask) is not None

# terminal partitions of 3 terminals (0=g,1=a,2=b), encoded as 3-tuple canonical
PARTS3 = [(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]   # I, T1={g,a}, T2={g,b}, P={a,b}, S
NAMES = {(0,0,0):'I',(0,0,1):'T1',(0,1,0):'T2',(0,1,1):'P',(0,1,2):'S'}
def tpart(lab):
    a=lab[0]; b=lab[1]; c=lab[2]
    if a==b==c: return (0,0,0)
    if a==b and a!=c: return (0,0,1)
    if a==c and a!=b: return (0,1,0)
    if b==c and a!=b: return (0,1,1)
    return (0,1,2)

def leq(rho, tau):
    # rho <= tau : rho is coarser-or-equal (merging more) => tau refines rho
    for i in range(3):
        for j in range(3):
            if rho[i]==rho[j] and tau[i]!=tau[j]: return False
    return True

SGN = {((0,1,2),(0,0,0)):1, ((0,1,1),(0,0,1)):-1, ((0,1,1),(0,1,0)):-1, ((0,0,1),(0,1,0)):-1}

def analyse(n, edges, terms=(0,1,2)):
    m=len(edges)
    D={}; delta=0; both=0
    for mask in range(1<<m):
        mask2=(1<<m)-1-mask
        labA=dsu_labels(n,edges,mask)
        if labA is None: continue
        labB=dsu_labels(n,edges,mask2)
        if labB is None: continue
        both+=1
        tA=tpart(labA); tB=tpart(labB)
        delta+=SGN.get((tA,tB),0)
        for rho in PARTS3:
            if not leq(rho,tA): continue
            for sig in PARTS3:
                if not leq(sig,tB): continue
                D[(rho,sig)]=D.get((rho,sig),0)+1
    return D, delta, both

def master(D):
    I=(0,0,0); T1=(0,0,1); T2=(0,1,0); P=(0,1,1); S=(0,1,2)
    g=lambda a,b: D.get((a,b),0)
    return (g(S,I)+g(I,S)+g(T1,I)+g(T2,I)+g(P,I)
            - g(T1,T2)-g(T1,P)-g(T2,P)
            - 2*g(I,I))

# ---- random graphs: n=5,m=6 ; n=6,m=8 ; n=7,m=10 ----
random.seed(20261101)
out={'cases':[], 'fails':0, 'checks':0}
def rand_graph(n,m,rng):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(400):
        E=sorted(rng.sample(allE,m))
        yield E

def conn(n,edges):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for u,v in edges:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len({find(i) for i in range(n)})==1

for n,m in [(5,6),(6,8),(7,10)]:
    rng=random.Random(1000+n)
    cnt=0
    for E in rand_graph(n,m,rng):
        if cnt>=25: break
        D,delta,both=analyse(n,E)
        mv=master(D)
        out['checks']+=1
        ok=(2*delta==mv)
        if not ok:
            out['fails']+=1
            out['cases'].append({'n':n,'E':E,'delta':delta,'master':mv})
        cnt+=1
    print('n=%d m=%d done, checks so far=%d fails=%d'%(n,m,out['checks'],out['fails']))

# exhaustive n=5 all m=6 graphs
n=5; m=6
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
ex={'graphs':0,'fails':0,'nonzero_delta':0}
for E in itertools.combinations(allE,m):
    D,delta,both=analyse(n,list(E))
    mv=master(D)
    ex['graphs']+=1
    if 2*delta!=mv: ex['fails']+=1
    if delta!=0: ex['nonzero_delta']+=1
print('exhaustive n=5 m=6:',ex)
out['exhaustive']=ex
io=open('research/r1577a_master.json','w')
json.dump(out,io); io.close()
print('FAILS',out['fails'],'CHECKS',out['checks'])
