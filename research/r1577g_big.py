
# -*- coding: utf-8 -*-
# r1577g_big.py : robust test of  S(x,y) = c x^2 y (x-y)  at m=2n-4  (n up to 10, weird graphs)
import itertools, random, json

def labels(n,edges,mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab

TOP=(0,0,0); T1=(0,0,1); T2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return TOP
    if a==b: return T1
    if a==c: return T2
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1):-1,(PA,T2):-1,(T1,T2):-1}

def Sdict(n,edges):
    m=len(edges); S={}
    for mask in range(1<<m):
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,(1<<m)-1-mask)
        if lb is None: continue
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        S[key]=S.get(key,0)+s
    return S

def check(n,edges):
    S=Sdict(n,edges)
    nz={k:v for k,v in S.items() if v!=0}
    c=S.get((3,1),0)
    ok = (nz=={(3,1):c,(2,2):-c}) if c!=0 else (nz=={})
    return ok, nz, c

random.seed(4242)
report=[]
for n in [5,6,7,8,9]:
    m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    trials = {'n5':60,'n6':30,'n7':15,'n8':8,'n9':4}.get('n%d'%n,4)
    okc=0; bad=[]
    for t in range(trials):
        E=sorted(random.sample(allE,m))
        ok,nz,c=check(n,E)
        if ok: okc+=1
        else: bad.append((E,nz))
    report.append((n,m,okc,trials,bad[:2]))
    print('n=%d m=%d : S == c x^2y(x-y) : %d/%d'%(n,m,okc,trials))
    for E,nz in bad[:2]: print('    BAD',E,nz)

print()
print('=== weird cases: terminal-terminal edges / multigraphs / disconnected ===')
cases=[
 (5,[(0,1),(0,2),(1,2),(0,3),(1,3),(2,4)]),        # all terminal pairs adjacent
 (5,[(0,1),(0,2),(1,2),(0,3),(0,4),(1,3)]),
 (6,[(0,1),(0,2),(1,2),(0,3),(1,4),(2,5),(3,4),(4,5)]),
]
for n,E in cases:
    ok,nz,c=check(n,E)
    print('n=%d E=%s -> ok=%s nz=%s c=%d'%(n,E,ok,nz,c))

# multigraph: parallel edges allowed; represent edges as pairs possibly repeated
def check_multi(n,edges):
    S=Sdict(n,edges)
    nz={k:v for k,v in S.items() if v!=0}
    c=S.get((3,1),0)
    ok = (nz=={(3,1):c,(2,2):-c}) if c!=0 else (nz=={})
    return ok,nz,c
multi=[
 (5,[(0,3),(0,3),(0,4),(1,3),(1,4),(2,4)]),
 (5,[(0,3),(0,3),(0,4),(1,3),(1,4),(2,4)]),
 (6,[(0,3),(0,4),(1,3),(1,4),(2,5),(2,5),(3,4),(4,5)]),
]
for n,E in multi:
    ok,nz,c=check_multi(n,E)
    print('multi n=%d E=%s -> ok=%s nz=%s c=%d'%(n,E,ok,nz,c))
