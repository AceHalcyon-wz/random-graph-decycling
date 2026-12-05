# -*- coding: utf-8 -*-
import os, random, importlib.util, json, itertools
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
def cc(p,k):
    p=rr.trim(p); return p[k] if k<len(p) else 0
def detI(M):
    m=len(M)
    if m==0: return 1
    A=[[int(x) for x in r] for r in M]; sign=1; prev=1
    for i in range(m-1):
        if A[i][i]==0:
            piv=None
            for r2 in range(i+1,m):
                if A[r2][i]!=0: piv=r2; break
            if piv is None: return 0
            A[i],A[piv]=A[piv],A[i]; sign=-sign
        for r2 in range(i+1,m):
            for c2 in range(i+1,m):
                A[r2][c2]=(A[r2][c2]*A[i][i]-A[r2][i]*A[i][c2])//prev
            A[r2][i]=0
        prev=A[i][i]
    return sign*A[m-1][m-1]
def inc(n,E):
    # oriented incidence A: n x m, column e=(a,b): a:+1, b:-1
    m=len(E); A=[[0]*m for _ in range(n)]
    for j,(a,b) in enumerate(E): A[a][j]=1; A[b][j]=-1
    return A
def sos_test(n,E):
    A=inc(n,E); m=len(E)
    I=[i for i in range(n) if i not in (0,1)]; J=[i for i in range(n) if i not in (2,3)]
    L=[[sum(A[i][k]*A[j][k] for k in range(m)) for j in range(n)] for i in range(n)]
    tau=detI([[L[i][j] for j in range(n-1)] for i in range(n-1)])
    p=detI([[L[i][j] for j in I] for i in I]); q=detI([[L[i][j] for j in J] for i in J])
    x=detI([[L[i][j] for j in J] for i in I])
    # SOS over (n-2)-subsets S,T
    subs=list(itertools.combinations(range(m),n-2))
    def dm(K,S):
        return detI([[A[i][k] for k in S] for i in K])
    tot=0
    for a in range(len(subs)):
        for b in range(a+1,len(subs)):
            ci=dm(I,subs[a]); cj=dm(J,subs[a]); di=dm(I,subs[b]); dj=dm(J,subs[b])
            tot+=(ci*dj-di*cj)**2
    return dict(p=p,q=q,x=x,tau=tau,sos=tot,surp=p*q-x*x,eq=(tot==p*q-x*x))
random.seed(7)
out={'checks':0,'sos_fail':0,'rows':[]}
tests=[[(0,1),(1,2),(2,3),(3,4),(4,5)],[(0,1),(1,2),(2,3),(3,4),(4,0)],
       [(0,1),(0,2),(0,3),(1,2),(2,3),(3,4),(4,0)],
       [(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)]]
for n in [6,7]:
    pr=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(6):
        E=sorted(random.sample(pr,random.randint(n,min(len(pr),n+3))))
        tests.append(E)
for E in tests:
    n=max(max(e) for e in E)+1
    if n!=max(max(e) for e in E)+1: continue
    if len(E)>13: continue
    s=sos_test(n,E); out['checks']+=1
    if not s['eq']: out['sos_fail']+=1
    out['rows'].append(dict(n=n,E=E,**s))
print('SOS checks',out['checks'],'fail',out['sos_fail'])
for r in out['rows'][:6]: print(r['n'],r['E'],'p,q,x,tau',r['p'],r['q'],r['x'],r['tau'],'surp',r['surp'],'sos',r['sos'])
json.dump(out,open(os.path.join(BASE,'r1551j_sos.json'),'w'),indent=1)

