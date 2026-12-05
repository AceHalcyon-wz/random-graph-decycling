# -*- coding: utf-8 -*-
import io, json, os, sys, itertools, random, importlib.util
BASE = os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec = importlib.util.spec_from_file_location('rr', os.path.join(BASE,'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
def trim(p): return rr.trim(p)
def isNN(p): return all(c>=0 for c in trim(p))
def shift(p,k): return [0]*k+list(p)
def psub(a,b): return rr.psub(a,b)
def NXR(n,E,t=T4): return rr.N_X_R(n,E,t)
def contract(n,E,e): return rr.contract(n,E,e,T4)
def remove(n,E,e): return rr.remove(n,E,e)
def usable(e): return e[0]>3 or e[1]>3

def compM(P,P1,P2):
    num=trim(psub(psub(P,P1),shift(P2,2)))
    if num and num[0]!=0: return (False,None)
    return (True, trim(num[1:] if len(num)>1 else [0]))

def relabel(E, mp):
    out=sorted(tuple(sorted((mp[a],mp[b]))) for a,b in E)
    out=[e for e in out if e[0]!=e[1]]
    return out

def R_of(n,E,terms=T4): return trim(NXR(n,E,terms)[2])

res={}
# ---------- (A) R-sign hunt on structured hardcore families ----------
hunt=[]
def test_graph(name,n,E,placements=None,kmax=10**9):
    bad=[]; cnt=0; worst=None
    subs = placements if placements else [tuple(range(4))]
    for pos in subs:
        if len(pos)!=4 or len(set(pos))!=4: continue
        # relabel so that terminals are 0..3 in the given order
        nts=list(pos)
        mp={}
        for new,old in enumerate(nts): mp[old]=new
        nxt=4
        for v in range(n):
            if v not in mp: mp[v]=nxt; nxt+=1
        E2=relabel(E,mp)
        if len(E2)>18: continue
        try:
            N,X,R=NXR(n,E2)
        except Exception as ex:
            continue
        cnt+=1
        R=trim(R)
        if not isNN(R):
            bad.append([list(pos),R])
    return {'name':name,'n':n,'m':len(E),'cases':cnt,'neg':len(bad),'ex':bad[:5]}

# K4-glued structures
K4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
two=K4+[(2,4),(2,5),(3,4),(3,5),(4,5)]   # K4 on {0,1,2,3} and {2,3,4,5} sharing edge 2-3
hunt.append(test_graph('K4+K4(edge)',6,sorted(set(two)),[p for p in itertools.combinations(range(6),4)]))
three=two+[(4,6),(4,7),(5,6),(5,7),(6,7)]
hunt.append(test_graph('K4chain3',8,three,[ (0,1,2,3),(0,1,6,7),(0,2,4,6),(0,4,5,7),(2,3,6,7),(1,3,5,7),(0,1,4,5),(4,5,6,7),(0,1,5,6),(2,3,4,7)]))
# ladders
def ladder(k):
    E=[]
    for i in range(k):
        E.append((2*i,2*i+1))
    for i in range(k-1):
        E.append((2*i,2*i+2)); E.append((2*i+1,2*i+3))
    return sorted(tuple(sorted(e)) for e in E)
for k in [4,5,6]:
    E=ladder(k); n=2*k
    if n<=12:
        pls=[(0,1,2,3),(0,1,n-1,n-2),(0,2,n-2,n-1),(0,1,2,n-1),(0,2,3,2*k-1),(0,1,2*k-2,2*k-1)]
        hunt.append(test_graph('ladder%d'%k,n,E,pls))
# wheels
def wheel(k):
    E=[]
    for i in range(1,k+1): E.append((0,i)); E.append((i, i%k+1 if i<k else 1))
    return sorted(set(tuple(sorted(e)) for e in E))
for k in [5,6,7]:
    E=wheel(k); n=k+1
    if n<=10:
        pls=[(0,1,2,3),(1,2,3,4),(0,2,4,6),(1,3,5,7) if k>=7 else (1,3,5,0)]
        hunt.append(test_graph('wheel%d'%k,n,E,pls))
# K33, K5, K_{2,m}, theta
K33=[(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)]
hunt.append(test_graph('K33',6,K33,[p for p in itertools.combinations(range(6),4)]))
K5=list(itertools.combinations(range(5),2))
hunt.append(test_graph('K5',5,K5,[p for p in itertools.combinations(range(5),4)]))
def theta(a,b,c):
    # vertices 0,1 endpoints; three paths of lengths a,b,c
    E=[]; nxt=2
    for L in (a,b,c):
        prev=0
        for i in range(L-1):
            E.append((prev,nxt)); prev=nxt; nxt+=1
        E.append((prev,1))
    return nxt, sorted(tuple(sorted(e)) for e in E)
for (a,b,c) in [(2,2,2),(2,2,3),(2,3,4),(3,3,3),(2,4,5)]:
    n,E=theta(a,b,c)
    if n<=10:
        hunt.append(test_graph('theta%d%d%d'%(a,b,c),n,E,[(0,1,2,3),(0,1,2,n-1),(0,1,n-2,n-1),(0,2,3,n-1)]))
print('=== (A) R-sign hunt ===')
for h in hunt:
    print(h['name'],'n=%d m=%d cases=%d neg=%d'%(h['n'],h['m'],h['cases'],h['neg']))
    if h['neg']: print('   NEG EX:',h['ex'][:2])
res['hunt']=hunt
json.dump(res, io.open(os.path.join(BASE,'r1551c_hunt.json'),'w',encoding='utf-8'), ensure_ascii=False)
print('saved hunt')
