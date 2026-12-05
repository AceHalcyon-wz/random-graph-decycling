
# -*- coding: utf-8 -*-
# r1577c_master2.py : corrected 8-term master identity:
#   Delta = D(T,I) + D(T,T1) + D(T,T2) + D(T,P) - D(T1,T2) - D(T1,P) - D(T2,P) - D(T,I)
# where T=top(all joined), I=perp(all separate), D(rho,sig)=#{A: A and Abar both forests, rho<=tau(A), sig<=tau(Abar)}
import itertools, random, json

def dsu_labels(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab

P3=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
TOP=(0,0,0); T1=(0,0,1); T2=(0,1,0); PAIR=(0,1,1); BOT=(0,1,2)
NAME={TOP:'I',T1:'T1',T2:'T2',PAIR:'P',BOT:'S'}
def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return TOP
    if a==b: return T1
    if a==c: return T2
    if b==c: return PAIR
    return BOT
def refines(p,q):   # p finer or equal q  <=>  p[i]==p[j] => q[i]==q[j]
    for i in range(3):
        for j in range(3):
            if p[i]==p[j] and q[i]!=q[j]: return False
    return True
SGN={(BOT,TOP):1,(PAIR,T1):-1,(PAIR,T2):-1,(T1,T2):-1}

def analyse(n,edges):
    m=len(edges); D={}; delta=0; both=0
    for mask in range(1<<m):
        la=dsu_labels(n,edges,mask)
        if la is None: continue
        lb=dsu_labels(n,edges,(1<<m)-1-mask)
        if lb is None: continue
        both+=1
        ta=tpart(la); tb=tpart(lb)
        delta+=SGN.get((ta,tb),0)
        for rho in P3:
            if not refines(rho,ta): continue
            for sig in P3:
                if not refines(sig,tb): continue
                D[(rho,sig)]=D.get((rho,sig),0)+1
    g=lambda a,b: D.get((a,b),0)
    return delta, both, g

def master(g):
    pos=g(TOP,BOT)+g(TOP,T1)+g(TOP,T2)+g(TOP,PAIR)
    neg=g(T1,T2)+g(T1,PAIR)+g(T2,PAIR)+g(TOP,TOP)
    return pos-neg, pos, neg

# exhaustive n=5 m=6
n=5; m=6
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
ex={'graphs':0,'fails':0,'nonzero_delta':0,'nontrivial':0}
examples=[]
for E in itertools.combinations(allE,m):
    delta,both,g=analyse(n,list(E))
    mv,pos,neg=master(g)
    ex['graphs']+=1
    if delta!=mv:
        ex['fails']+=1
        if len(examples)<5: examples.append({'E':E,'delta':delta,'master':mv})
    if delta!=0: ex['nonzero_delta']+=1
    if mv!=0: ex['nontrivial']+=1
print('exhaustive n=5 m=6:',ex)
print('examples',examples[:3])

# random n=6 m=8 and n=7 m=10
random.seed(20261101)
res={'n6':{'graphs':0,'fails':0},'n7':{'graphs':0,'fails':0}}
for n,m in [(6,8),(7,10)]:
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(30):
        E=sorted(random.sample(allE,m))
        delta,both,g=analyse(n,E)
        mv,pos,neg=master(g)
        key='n6' if n==6 else 'n7'
        res[key]['graphs']+=1
        if delta!=mv: res[key]['fails']+=1
print(res)
out={'exhaustive':ex,'res':res,'example_fails':examples}
io=open('research/r1577c_master2.json','w'); json.dump(out,io); io.close()
